"""Проверка фрагментов реестра по исходным молекулам SDF (шаг B2).

Для каждого фрагмента реестра (заместитель / модуль / линкер / alt_core)
ищем его в каждой молекуле SDF, из которой он был получен
(substructure search; дамми-атомы запроса = «любой атом»).

Если фрагмент НЕ найден в соответствующей структуре — он был записан
неверно, и запускается ПРАВКА фрагмента:

  1. источник — молекула, из которой фрагмент был получен (entry['mols'],
     плюс пер-молекулярные фрагменты хребта из markush.json);
  2. молекула растащивается на фрагменты «по классике RDKit» —
     BRICS-декомпозиция + Murcko-каркас + фрагменты spine/aligned
     (без «сложной схожести» — только структурные разрезы);
  3. прикидывается, какая часть структуры отвечает за сломанный фрагмент:
     простое пересечение мультимножеств атомов (C/N/O/S/...) — чем больше
     совпадающих атомов и дамми, тем вероятнее «это тот самый» кусок;
  4. делается SMILES (дамми нормализуются в [*:n]);
  5. имя/синонимы берутся там же, где и для таблиц словаря —
     PubChem PUG REST (IUPAC, синонимы) и NCI Cactus (IUPAC каппы).

Правка пишется в registry.json: ключ/SMILES обновляются, ID остаётся
стабильным (динамические ссылки Word и токены {{ID:field}} не ломаются),
поле repair документирует, что и откуда починено.

Выход: out/fragment_verification.json — полный отчёт для дашборда.
"""

from __future__ import annotations

import datetime
import json
import re
from collections import Counter

from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem import BRICS
from rdkit.Chem.Scaffolds import MurckoScaffold

from .synonyms import NameCache, name_fragment

RDLogger.DisableLog("rdApp.*")

FRAGMENT_KINDS = ("substituent", "module", "linker", "alt_core")


# --------------------------------------------------------------------- запросы

def make_wildcard_query(smiles: str):
    """SMILES фрагмента с дамми -> запрос, где дамди = «любой атом».

    Обычный '*' в RDKit матчит только дамми-атомы мишени, поэтому
    AdjustQueryProperties(makeDummiesQueries=True) обязателен.
    """
    q = Chem.MolFromSmiles(smiles)
    if q is None:
        return None
    p = Chem.AdjustQueryParameters()
    p.makeDummiesQueries = True
    try:
        return Chem.AdjustQueryProperties(q, p)
    except Exception:
        return None


def load_sdf_mols(sdf_path: str) -> dict:
    """SDF -> {метка: Mol}. Метки 'Mol 01'.. как в markush.json.

    Соли/противоионы отсоединяются так же, как в шаге A (read_sdf), —
    чтобы проверка шла по тем же молекулам, из которых построен Маркуш.
    """
    from .sdf_io import strip_salts

    mols = {}
    supp = Chem.SDMolSupplier(sdf_path)
    for i, m in enumerate(supp):
        if m is None:
            continue
        m, _ = strip_salts(m)
        mols[f"Mol {i + 1:02d}"] = m
    return mols


# --------------------------------------------------------------------- метрики

_AROMATIC_MAP = {"c": "C", "n": "N", "o": "O", "p": "P", "s": "S"}


def _fallback_elements(smiles: str) -> Counter:
    """Грубый подсчёт атомов по строке — для СЛОМАННЫХ (невалидных) SMILES."""
    s = re.sub(r"\[\d+\*\]", "", smiles)      # BRICS-дамди [8*]
    s = re.sub(r"\[\*?:?\d*\]", "", s)        # [*], [*:8]
    s = s.replace("*", "")
    c = Counter()
    for mm in re.findall(r"\[([A-Z][a-z]?)[^\]]*\]", s):
        c[mm] += 1
    s = re.sub(r"\[[^\]]*\]", "", s)
    for mm in re.findall(r"Cl|Br|B|C|N|O|P|S|F|I", s):
        c[mm] += 1
    for ch in s:
        if ch in _AROMATIC_MAP:
            c[_AROMATIC_MAP[ch]] += 1
    return c


def element_multiset(mol_or_smiles) -> Counter:
    """Мультимножество тяжёлых атомов (без дамди) — для простого сравнения.

    Валидный SMILES -> точный подсчёт; сломанный (невалидный) -> грубый по строке.
    """
    if isinstance(mol_or_smiles, str):
        m = Chem.MolFromSmiles(mol_or_smiles)
        if m is None:
            return _fallback_elements(mol_or_smiles)
    else:
        m = mol_or_smiles
    return Counter(a.GetSymbol() for a in m.GetAtoms() if a.GetAtomicNum() > 1)


def n_dummies(smiles: str) -> int:
    m = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
    if m is not None:
        return sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 0)
    if not isinstance(smiles, str):
        return 0
    return len(re.findall(r"\*", smiles))


def overlap_score(candidate_smiles: str, broken_smiles: str) -> int:
    """Насколько кусок декомпозиции «отвечает» за сломанный фрагмент.

    Просто считаем общие атомы (пересечение мультимножеств) + совпадение
    числа точек присоединения. Никаких фингерпринтов и «сложной схожести».
    """
    cand = element_multiset(candidate_smiles)
    broke = element_multiset(broken_smiles)
    common = sum((cand & broke).values())
    dummy_bonus = 3 if n_dummies(candidate_smiles) == n_dummies(broken_smiles) else 0
    return common * 2 + dummy_bonus


# --------------------------------------------------------------------- декомпозиция «по классике»

def decompose_classic(mol, markush_mols: list | None = None, mol_label: str = "") -> list[str]:
    """Растащить молекулу на фрагменты классическими методами RDKit.

    1. BRICS.BRICSDecompose — ретросинтетические разрезы, куски с дамди [n*];
    2. Murcko-каркас (+ универсальный каркас);
    3. пер-молекулярные фрагменты хребта из markush.json (spine/aligned) —
       это те самые «правильные» куски, которыми молекула была собрана.
    """
    pieces: list[str] = []

    # 1. BRICS
    try:
        brics = BRICS.BRICSDecompose(mol, keepNonLeafNodes=False, minFragmentSize=1)
        pieces.extend(brics)
    except Exception:
        pass

    # 2. Murcko
    try:
        core = MurckoScaffold.GetScaffoldForMol(mol)
        if core.GetNumAtoms() > 0:
            pieces.append(Chem.MolToSmiles(core))
        generic = MurckoScaffold.MakeScaffoldGeneric(core)
        if generic.GetNumAtoms() > 0:
            pieces.append(Chem.MolToSmiles(generic))
    except Exception:
        pass

    # 3. spine/aligned из markush.json
    for rec in markush_mols or []:
        if mol_label and rec.get("label") != mol_label:
            continue
        pieces.extend(rec.get("spine", []))
        pieces.extend(rec.get("aligned", []))

    # уникальные, валидные, с дамди или без
    out, seen = [], set()
    for smi in pieces:
        if not smi or smi in seen:
            continue
        seen.add(smi)
        if Chem.MolFromSmiles(smi) is not None:
            out.append(smi)
    return out


def normalize_to_mapped_dummies(smiles: str, start: int = 1) -> str:
    """Все виды дамди (*, [n*], [*:n], [*:nH]) -> единый вид [*:k]."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return smiles
    k = start
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0:
            try:
                a.ClearProp("molAtomMapNumber")
            except Exception:
                pass
            a.SetProp("molAtomMapNumber", str(k))
            k += 1
    return Chem.MolToSmiles(m)


def canon_plain(smiles: str) -> str:
    """Канонический вид с обычными '*' (ключ реестра)."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return smiles
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0:
            try:
                a.ClearProp("molAtomMapNumber")
            except Exception:
                pass
            a.SetIsotope(0)
    return Chem.MolToSmiles(m)


# --------------------------------------------------------------------- проверка

def verify_entry(entry: dict, mols: dict) -> dict:
    """Проверить один фрагмент по всем его молекулам (key + smiles формы)."""
    per_mol = []
    q_key = make_wildcard_query(entry.get("key", ""))
    q_smi = make_wildcard_query(entry.get("smiles", ""))
    for mn in entry.get("mols", []):
        m = mols.get(mn)
        if m is None:
            per_mol.append({"mol": mn, "found": False, "reason": "нет в SDF"})
            continue
        found = bool(q_key and m.HasSubstructMatch(q_key)) or bool(
            q_smi and m.HasSubstructMatch(q_smi)
        )
        per_mol.append({"mol": mn, "found": found})
    matched = sum(1 for r in per_mol if r["found"])
    return {
        "id": entry["id"],
        "kind": entry.get("kind", ""),
        "name": entry.get("name_en", ""),
        "key": entry.get("key", ""),
        "smiles": entry.get("smiles", ""),
        "label": entry.get("label", ""),
        "png": entry.get("png", ""),
        "n_mols": len(per_mol),
        "matched": matched,
        "status": "ok" if per_mol and matched == len(per_mol) else "broken",
        "matches": per_mol,
    }


# --------------------------------------------------------------------- правка

def repair_fragment(entry: dict, report: dict, mols: dict, markush: dict,
                    cache: NameCache | None = None, online: bool = True) -> dict | None:
    """Починить сломанный фрагмент: источник -> классическая декомпозиция ->
    самый «ответственный» кусок -> SMILES -> PubChem/Cactus имя."""
    # 1. молекулы-источники: сначала те, где фрагмент не нашёлся
    missed = [r["mol"] for r in report["matches"] if not r["found"]]
    sources = missed or [r["mol"] for r in report["matches"]]
    mk_mols = markush.get("molecules", [])
    broken_key = report["key"] or entry.get("key", "")

    attempts = []
    for src in sources:
        m = mols.get(src)
        if m is None:
            continue
        # 2. классическая декомпозиция источника
        pieces = decompose_classic(m, mk_mols, src)
        # 3. прикинуть, какой кусок отвечает за сломанный фрагмент
        scored = sorted(
            ((overlap_score(p, broken_key), p) for p in pieces),
            key=lambda t: -t[0],
        )
        for score, piece in scored:
            if score <= 0:
                continue
            # 4. кандидата проверяем на самой молекуле
            q = make_wildcard_query(piece)
            if q is None or not m.HasSubstructMatch(q):
                continue
            fixed_mapped = normalize_to_mapped_dummies(piece)
            fixed_plain = canon_plain(piece)
            if fixed_plain == canon_plain(broken_key):
                continue  # это и есть сломанный вариант — не подходит
            # 5. имя/синонимы — PubChem / Cactus (как для таблиц словаря)
            info = name_fragment(fixed_mapped, entry.get("kind", "module"), cache, online=online)
            attempts.append({
                "source_mol": src,
                "method": "BRICS/Murcko/spine decomposition",
                "score": score,
                "candidate": piece,
                "fixed_key": fixed_plain,
                "fixed_smiles": fixed_mapped,
                "name": info,
            })
            # берём первого кандидата, который реально чинит поиск
            qf = make_wildcard_query(fixed_plain)
            if qf is not None and m.HasSubstructMatch(qf):
                return attempts[-1]
    return attempts[0] if attempts else None


def apply_repair(entry: dict, repair: dict, reg) -> dict:
    """Внести правку в запись реестра (ID стабилен, ключ/SMILES/имена обновлены)."""
    reg.by_key.pop(entry.get("key", ""), None)
    entry["key"] = repair["fixed_key"]
    entry["smiles"] = repair["fixed_smiles"]
    reg.by_key[entry["key"]] = entry
    info = repair.get("name") or {}
    # manual-поля не трогаем (ручные правки важнее автоправки)
    manual = entry.get("manual", {})
    for field, val in (
        ("name_en", info.get("name_en", "")),
        ("synonyms", info.get("synonyms", [])),
        ("iupac", info.get("iupac", "")),
        ("formula_text", info.get("formula_text", "")),
        ("molecular_formula", info.get("molecular_formula", "")),
    ):
        if val and field not in manual:
            entry[field] = val
    if info.get("name_source"):
        entry["name_source"] = info["name_source"]
    if entry.get("name_en") and entry.get("formula_text"):
        entry["definition"] = f"{entry['name_en']} ({entry['formula_text']})"
    entry["repaired"] = True
    entry["repair"] = {
        "source_mol": repair["source_mol"],
        "method": repair["method"],
        "broken_key": repair.get("broken_key", ""),
        "fixed_key": repair["fixed_key"],
        "fixed_smiles": repair["fixed_smiles"],
        "name_source": info.get("name_source", ""),
        "date": datetime.date.today().isoformat(),
    }
    return entry


# --------------------------------------------------------------------- самопроверка (selftest)

def _corruption_candidates(key: str) -> list:
    """Детерминированные «поломки» фрагмента для selftest: заменяем атом
    кольца — получается валидный, но ЧУЖОЙ фрагмент (типичная ошибка записи)."""
    outs = []
    if "n" in key:
        outs.append(key.replace("n", "c", 1))
    if re.search(r"(?<!\[)c", key):
        outs.append(re.sub(r"(?<!\[)c", "n", key, count=1))
    outs.append(key.replace("cc", "ccc", 1) if "cc" in key else key + "C")
    return outs


def selftest(mols: dict, markush: dict, cache: NameCache | None = None,
             online: bool = True) -> dict:
    """Доказательство, что контур правки работает: ломаем хороший фрагмент,
    проверка его ловит, правка восстанавливает (в памяти, реестр не трогаем)."""
    victim = None
    for rec in sorted(markush.get("fragments", []),
                      key=lambda r: -len(r.get("key", ""))):
        if rec["kind"] == "module" and rec.get("mols"):
            m = mols.get(rec["mols"][0])
            if m is None:
                continue
            q = make_wildcard_query(rec["key"])
            if q is not None and m.HasSubstructMatch(q):
                victim = rec
                break
    if victim is None:
        return {"ok": False, "error": "не нашёлся модуль для теста"}

    good_key = victim["key"]
    mol_name = victim["mols"][0]
    m = mols[mol_name]

    # «сломать»: первый вариант, который отличается; предпочитаем валидный,
    # но не матчащий молекулу-источник; иначе берём невалидный (плохая запись)
    broken_key, corruption = None, ""
    for cand in _corruption_candidates(good_key):
        if canon_plain(cand) == canon_plain(good_key):
            continue
        broken_key = cand
        q = make_wildcard_query(cand)
        if q is None:
            corruption = "невалидный SMILES (плохая запись)"
            break
        if not m.HasSubstructMatch(q):
            corruption = "валидный SMILES, чужая структура"
            break
    if broken_key is None:
        return {"ok": False, "error": "не удалось сконструировать поломку"}

    fake_entry = {
        "id": "SELFTEST",
        "kind": victim["kind"],
        "key": broken_key,
        "smiles": broken_key,
        "mols": [mol_name],
        "name_en": "",
        "label": "",
        "png": "",
        "manual": {},
    }
    rep = verify_entry(fake_entry, mols)
    caught = rep["status"] == "broken"
    repair = repair_fragment(fake_entry, rep, mols, markush, cache, online=online) if caught else None
    fixed_ok = False
    fixed_key = ""
    if repair:
        fixed_key = repair["fixed_key"]
        q = make_wildcard_query(fixed_key)
        fixed_ok = bool(q is not None and m.HasSubstructMatch(q))

    return {
        "ok": caught and fixed_ok,
        "victim_module": good_key,
        "corruption_kind": corruption,
        "corrupted_to": broken_key,
        "source_mol": mol_name,
        "caught_by_verification": caught,
        "repaired_to": fixed_key,
        "repair_matches_source_mol": fixed_ok,
        "repair_details": repair,
    }


# --------------------------------------------------------------------- главный проход

def verify_registry(reg, mols: dict, markush: dict, cache: NameCache | None = None,
                    online: bool = True, draw_struct=None) -> dict:
    """Проверить все фрагменты; сломанные починить; вернуть отчёт."""
    reports, repairs = [], []
    for e in reg.entries:
        if e.get("kind") not in FRAGMENT_KINDS:
            continue
        rep = verify_entry(e, mols)
        if rep["status"] == "ok":
            e["verified"] = True
            e["verification"] = {"checked": rep["n_mols"], "matched": rep["matched"]}
            reports.append(rep)
            continue
        # --- правка ---
        rep["repair_attempt"] = True
        repair = repair_fragment(e, rep, mols, markush, cache, online=online)
        if repair:
            repair["broken_key"] = rep["key"]
            apply_repair(e, repair, reg)
            rep2 = verify_entry(e, mols)
            rep2["status"] = "repaired" if rep2["status"] == "ok" else "repair_failed"
            rep2["repair"] = {
                "source_mol": repair["source_mol"],
                "method": repair["method"],
                "broken_key": repair["broken_key"],
                "fixed_key": repair["fixed_key"],
                "fixed_smiles": repair["fixed_smiles"],
                "name_source": (repair.get("name") or {}).get("name_source", ""),
                "name_en": (repair.get("name") or {}).get("name_en", ""),
                "synonyms": (repair.get("name") or {}).get("synonyms", [])[:6],
                "iupac": (repair.get("name") or {}).get("iupac", ""),
            }
            if draw_struct is not None:
                draw_struct(e)
            repairs.append({"id": e["id"], **rep2["repair"]})
            reports.append(rep2)
        else:
            rep["status"] = "failed"
            e["verified"] = False
            reports.append(rep)

    n = lambda s: sum(1 for r in reports if r["status"] == s)
    return {
        "generated": datetime.datetime.now().isoformat(timespec="seconds"),
        "sdf_verified": True,
        "summary": {
            "total": len(reports),
            "ok": n("ok"),
            "repaired": n("repaired"),
            "failed": n("failed") + n("repair_failed") + n("broken"),
        },
        "fragments": reports,
        "repairs": repairs,
    }
