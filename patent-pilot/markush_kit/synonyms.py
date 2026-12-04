"""Генерация имён/синонимов для фрагментов (шаг B).

Цепочка именования (без платных лицензий):
  1. встроенный словарь обычных заместителей/модулей (офлайн, точно);
  2. PubChem PUG REST — для целых молекул (IUPAC, формула, синонимы);
  3. NCI Cactus — IUPAC-имя «каппированной» версии фрагмента (дамми -> H);
  4. фолбэк: текстовая формула (-C3H7) как имя.

Все сетевые результаты кэшируются в out/name_cache.json (офлайн-перезапуски быстрые).
Ручные правки в registry.json имеют приоритет над всем (см. registry.Manual).
"""

from __future__ import annotations

import json
import os
import re
import urllib.parse
import urllib.request

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

from rdkit.Chem import rdMolDescriptors

# --------------------------------------------------------------------- встроенный словарь

# ключ = КАНОНИЧЕСКИЙ SMILES фрагмента с дамми (дамми как '*', без map-номеров)
# (канонические формы получены диагностики _canon_key на реальных данных)
BASE_FRAGMENTS = {
    # заместители (pendant, 1 дамми)
    "*C": ("methyl", "-CH3", ["Me", "methyl group"], "methyl"),
    "*CC": ("ethyl", "-CH2CH3", ["Et", "ethyl group"], "ethyl"),
    "*CCC": ("n-propyl", "-CH2CH2CH3", ["Pr"], "propan-1-yl"),
    "*C(C)C": ("isopropyl", "-CH(CH3)2", ["iPr", "i-Pr", "propan-2-yl", "1-methylethyl"], "propan-2-yl"),
    "*C(C)(C)C": ("tert-butyl", "-C(CH3)3", ["tBu", "t-Bu"], "tert-butyl"),
    "*OC": ("methoxy", "-OCH3", ["MeO", "methoxy group"], "methoxy"),
    "*OCC": ("ethoxy", "-OCH2CH3", ["EtO"], "ethoxy"),
    "*C(F)(F)F": ("trifluoromethyl", "-CF3", ["CF3", "trifluoromethyl group"], "trifluoromethyl"),
    "*C(F)F": ("difluoromethyl", "-CHF2", ["CHF2", "difluoromethyl group"], "difluoromethyl"),
    "*C([2H])([2H])[2H]": ("trideuteromethyl", "-CD3", ["CD3", "methyl-d3"], "(trideuteromethyl)methyl"),
    "*[2H]": ("deuterium", "-D", ["D", "deuterio"], "deuterium"),
    "*C#C": ("ethynyl", "-C≡CH", ["CCH", "ethynyl group"], "ethynyl"),
    "*C=C": ("vinyl", "-CH=CH2", ["vinyl group"], "ethenyl"),
    "*CF": ("fluoromethyl", "-CH2F", ["CH2F", "fluoromethyl group"], "fluoromethyl"),
    "*C(F)(F)Cl": ("chlorodifluoromethyl", "-CF2Cl", ["CF2Cl"], "chlorodifluoromethyl"),
    "*[Cl]": ("chloro", "-Cl", ["Cl"], "chloro"),
    "*[F]": ("fluoro", "-F", ["F"], "fluoro"),
    "*[Br]": ("bromo", "-Br", ["Br"], "bromo"),
    "*C#N": ("cyano", "-CN", ["nitrile"], "cyano"),
    "*O": ("hydroxy", "-OH", ["OH", "hydroxyl"], "hydroxy"),
    "*N": ("amino", "-NH2", ["NH2"], "amino"),
    "*c1ccccc1": ("phenyl", "-C6H5", ["Ph", "phenyl group"], "phenyl"),
    # линкеры (2 дамми)
    "*C*": ("methylene linker", "-CH2-", ["CH2 linker", "methlene"], "methylene"),
    # модули — середина Маркуша и константы
    "*c1ccc(*)cc1": ("1,4-phenylene", "-C6H4-", ["benzene-1,4-diyl", "para-phenylene"], "benzene-1,4-diyl"),
    "*c1ccc(*)nc1": ("pyridine-2,5-diyl", "-C5H3N-", ["2,5-pyridinediyl"], "pyridine-2,5-diyl"),
    "*c1cccnc1*": ("pyridine-2,3-diyl", "-C5H3N-", ["2,3-pyridinediyl"], "pyridine-2,3-diyl"),
    "*c1cncnc1*": ("pyrimidine-5,6-diyl", "-C4H2N2-", ["5,6-pyrimidinediyl"], "pyrimidine-5,6-diyl"),
    "*c1cnc(*)nc1": ("pyrimidine-2,5-diyl", "-C4H2N2-", ["2,5-pyrimidinediyl"], "pyrimidine-2,5-diyl"),
    "*c1cnc(*)cn1": ("pyrazine-2,5-diyl", "-C4H2N2-", ["2,5-pyrazinediyl"], "pyrazine-2,5-diyl"),
    "*c1ccc(*)nn1": ("pyridazine-3,6-diyl", "-C4H2N2-", ["3,6-pyridazinediyl"], "pyridazine-3,6-diyl"),
    "*c1ncnc(*)c1*": ("pyrimidine-4,5,6-triyl", "-C4HN2-", ["pyrimidinetriyl"], "pyrimidine-4,5,6-triyl"),
    "*c1ccc(*)c(*)c1": ("benzene-1,2,4-triyl", "-C6H3-", ["benzenetriyl"], "benzene-1,2,4-triyl"),
    "*c1nn(*)c2c1CN(*)CC2": ("4,5,6,7-tetrahydropyrazolo[4,3-c]pyridine core", "-C5H7N3-",
                            ["tetrahydropyrazolopyridine core", "pyrazolo[4,3-c]pyridine module"],
                            "4,5,6,7-tetrahydro-1H-pyrazolo[4,3-c]pyridinyl"),
    "*c1n[nH]c2c1CN(*)CC2": ("4,5,6,7-tetrahydropyrazolo[4,3-c]pyridine core", "-C5H8N3-",
                             ["tetrahydropyrazolopyridine core (unsubstituted)"],
                             "4,5,6,7-tetrahydro-2H-pyrazolo[4,3-c]pyridinyl"),
    "*C12C3C4C1C1C2C3C41*": ("cubane-1,4-diyl", "-C8H6-", ["cubanediyl", "cubane cage", "phenyl isostere (cubane)"], "cubane-1,4-diyl"),
    "*C1CC1": ("cyclopropyl", "", ["cyclopropyl group"], "cyclopropyl"),
    # левые кольца
    "*c1cc(*)n(*)n1": ("pyrazole ring", "", ["1H-pyrazol-1-yl module", "pyrazole module"], "1H-pyrazole"),
    "*c1cn(*)c(*)n1": ("imidazole ring", "", ["1H-imidazol-1-yl module", "imidazole module"], "1H-imidazole"),
}


def _canon_key(smiles_with_dummy: str) -> str:
    m = Chem.MolFromSmiles(smiles_with_dummy)
    if m is None:
        return smiles_with_dummy
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0:
            try:
                a.ClearProp("molAtomMapNumber")
            except Exception:
                pass
            a.SetIsotope(0)
    return Chem.MolToSmiles(m)


def build_base_index() -> dict:
    """Канонизируем ключи встроенного словаря."""
    idx = {}
    for smi, val in BASE_FRAGMENTS.items():
        idx[_canon_key(smi)] = val
    return idx


# --------------------------------------------------------------------- каппирование и формулы

def cap_fragment(smiles_with_dummy: str) -> tuple[str, int]:
    """Заменяет дамми на H (ReplaceAtom): возвращает (smiles каппы, число дамми).

    Важно: замена именно на атом H, а не удаление дамми — иначе ароматические
    N-типа пиррола теряют H и каппа становится химически неверной.
    """
    m = Chem.MolFromSmiles(smiles_with_dummy)
    if m is None:
        return "", 0
    rw = Chem.RWMol(m)
    dummy_idx = [a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0]
    for di in dummy_idx:
        rw.ReplaceAtom(di, Chem.Atom(1))  # H на месте дамми
    capped = rw.GetMol()
    try:
        Chem.SanitizeMol(capped)
        capped = Chem.RemoveHs(capped)
    except Exception:
        capped.UpdatePropertyCache(strict=False)
    return Chem.MolToSmiles(capped), len(dummy_idx)


def fragment_formula_text(smiles_with_dummy: str) -> str:
    """Текст заместителя вида -CH3 / -C2H5 по молекулярной формуле каппы.

    Для 1 дамми: формула каппы минус один H, с префиксом '-'.
    Для 2 дамми (линкер): формула минус два H, обёрнутая дефисами: -CH2-.
    """
    capped, n = cap_fragment(smiles_with_dummy)
    if not capped:
        return ""
    m = Chem.MolFromSmiles(capped)
    if m is None:
        return ""
    formula = rdMolDescriptors.CalcMolFormula(m)
    # убрать заряды/изотопы из формулы вида "C2H6"
    formula = re.sub(r"[+-]\d*$", "", formula)
    atoms = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    counts = {el: int(n or 1) for el, n in atoms if el}
    counts["H"] = counts.get("H", 0) - n
    parts = []
    for el in ["C", "H", "N", "O", "F", "S", "P", "Cl", "Br"]:
        if el in counts and counts[el] > 0:
            parts.append(f"{el}{counts[el] if counts[el] > 1 else ''}")
    body = "".join(parts)
    if n == 1:
        return f"-{body}"
    if n == 2:
        return f"-{body}-"
    return body


# --------------------------------------------------------------------- онлайн-сервисы (бесплатные)

class NameCache:
    def __init__(self, path: str):
        self.path = path
        self.data = {}
        if os.path.exists(path):
            try:
                with open(path, encoding="utf-8") as f:
                    self.data = json.load(f)
            except Exception:
                self.data = {}

    def get(self, key):
        return self.data.get(key)

    def put(self, key, value):
        self.data[key] = value
        os.makedirs(os.path.dirname(self.path) or ".", exist_ok=True)
        with open(self.path, "w", encoding="utf-8") as f:
            json.dump(self.data, f, ensure_ascii=False, indent=1)


def _http_get(url: str, timeout: float = 8.0) -> str | None:
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "markush_kit/0.1 (patent pilot)"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read().decode("utf-8", errors="replace")
    except Exception:
        return None


def pubchem_lookup(smiles: str, cache: NameCache) -> dict:
    """PubChem: IUPAC-имя, формула, синонимы целой молекулы (по SMILES)."""
    ck = f"pc:{smiles}"
    if cache.get(ck) is not None:
        return cache.get(ck)
    out = {"iupac": "", "formula": "", "synonyms": [], "cid": None, "ok": False}
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/"
        + urllib.parse.quote(smiles, safe="")
        + "/property/IUPACName,MolecularFormula/JSON"
    )
    txt = _http_get(url)
    if txt:
        try:
            props = json.loads(txt)["PropertyTable"]["Properties"][0]
            out.update({"iupac": props.get("IUPACName", ""), "formula": props.get("MolecularFormula", ""),
                        "cid": props.get("CID"), "ok": True})
            if props.get("CID"):
                syn_txt = _http_get(
                    f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{props['CID']}/synonyms/JSON"
                )
                if syn_txt:
                    syns = json.loads(syn_txt)["InformationList"]["Information"][0].get("Synonym", [])[:12]
                    out["synonyms"] = [s for s in syns if not re.match(r"^\d+$|^[A-Z]{2,}\d.*", s)][:8]
        except Exception:
            pass
    cache.put(ck, out)
    return out


def cactus_iupac(smiles: str, cache: NameCache) -> str:
    """NCI Cactus: IUPAC-имя по SMILES (бесплатный веб-сервис)."""
    ck = f"ca:{smiles}"
    if cache.get(ck) is not None:
        return cache.get(ck) or ""
    url = "https://cactus.nci.nih.gov/chemical/structure/" + urllib.parse.quote(smiles, safe="") + "/iupac_name"
    txt = _http_get(url, timeout=10)
    name = ""
    if txt and len(txt) < 300 and "Error" not in txt[:40]:
        name = txt.strip().splitlines()[0]
    cache.put(ck, name)
    return name


# --------------------------------------------------------------------- главная функция именования



def _formula_fallback_name(res: dict, smiles_with_dummy: str, kind: str) -> dict:
    """Честный фолбэк: имя по формуле, чтобы токены {{ID:name}} не были пустыми.

    Пример: линкер -C4H4N2O- -> «linker fragment (-C4H4N2O-)».
    Онлайн-источники могут уточнить имя при следующем прогоне (кэш).
    """
    if res.get("name_en"):
        return res
    f = res.get("formula_text") or fragment_formula_text(smiles_with_dummy)
    if not f:
        return res
    label = {"linker": "linker fragment", "module": "ring module",
             "pendant": "substituent", "alt_core": "core fragment"}.get(kind, "fragment")
    res["name_en"] = f"{label} ({f})"
    return res

def name_fragment(smiles_with_dummy: str, kind: str, cache: NameCache | None = None,
                  online: bool = True) -> dict:
    """Имя/синонимы/формула для одного фрагмента.

    Возвращает dict: name_en, formula_text, synonyms, iupac, name_source, molecular_formula.
    """
    base = build_base_index()
    key = _canon_key(smiles_with_dummy)
    res = {"name_en": "", "formula_text": fragment_formula_text(smiles_with_dummy),
           "synonyms": [], "iupac": "", "name_source": "formula", "molecular_formula": ""}

    if key in base:
        name, formula, syns, iupac = base[key]
        res.update({"name_en": name, "synonyms": list(syns), "iupac": iupac, "name_source": "builtin"})
        if formula:
            res["formula_text"] = formula
        capped, _ = cap_fragment(smiles_with_dummy)
        m = Chem.MolFromSmiles(capped) if capped else None
        if m is not None:
            res["molecular_formula"] = rdMolDescriptors.CalcMolFormula(m)
        return res

    if not online or cache is None:
        res = _formula_fallback_name(res, smiles_with_dummy, kind)
        return res

    capped, n_d = cap_fragment(smiles_with_dummy)
    if capped:
        m = Chem.MolFromSmiles(capped)
        if m is not None:
            res["molecular_formula"] = rdMolDescriptors.CalcMolFormula(m)
        # целые молекулы -> PubChem; каппы фрагментов -> Cactus
        if n_d == 0:
            pc = pubchem_lookup(key, cache)
            if pc.get("ok"):
                res.update({"iupac": pc["iupac"], "synonyms": pc["synonyms"],
                            "name_source": "pubchem"})
                if pc["formula"]:
                    res["molecular_formula"] = pc["formula"]
                if pc["iupac"]:
                    res["name_en"] = pc["iupac"]
            else:
                name = cactus_iupac(key, cache)
                if name:
                    res.update({"iupac": name, "name_en": name, "name_source": "cactus"})
        else:
            name = cactus_iupac(capped, cache)
            if name:
                res.update({"iupac": name, "name_source": "cactus"})
                if n_d == 1 and name.endswith("ane"):
                    # простые алкилы: ethane -> ethyl
                    res["name_en"] = name[:-3] + "yl"
                    res["synonyms"] = [name[:-3] + "yl group"]
                elif n_d >= 1 and kind in ("module", "alt_core"):
                    # модуль: имя каппы-родителя (1H-pyrazole, imidazo[...]-pyrimidine...)
                    res["name_en"] = name
            # Cactus не справился (пусто) и это конденсированное ядро -> PubChem по каппе
            if not res["name_en"] and kind in ("module", "alt_core"):
                try:
                    pc = pubchem_lookup(capped, cache)
                    if pc.get("ok") and pc.get("iupac"):
                        res.update({"iupac": pc["iupac"], "name_en": pc["iupac"],
                                    "name_source": "pubchem"})
                        if pc.get("synonyms"):
                            res["synonyms"] = pc["synonyms"][:5]
                except Exception:
                    pass
    if not res["name_en"]:
        # фолбэк: показываем формулу как имя (пользователь заменит вручную)
        res["name_en"] = res["formula_text"].strip("-") if res["formula_text"] else ""
        res["name_source"] = "formula" if res["name_en"] else "none"
    return res
