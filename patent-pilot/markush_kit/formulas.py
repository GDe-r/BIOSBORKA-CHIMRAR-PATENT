"""Иерархия формул для секции SUMMARY — ПРОФИЛИРУЕМАЯ.

Логика «сколько формул, каких уровней и как представлено ядро» отличается у разных
патентов. Поэтому иерархия задаётся **профилем** (декларативный конфиг), а не зашита
в код. Встроенные профили:

  * ``patent-module`` (по умолчанию) — как в WO 2023/083285: в Formula (I) переменный
    модуль середины остаётся УСЛОВНОЙ ФИГУРОЙ (кружок с буквой B, подпись (R^B)n) —
    «структура — модуль — структура»; вторая редакция (I); subgenus (Ia),(Ib),...
    рисуют модуль явно; (II') — отдельный genus с другим ядром (Y-переменные,
    широкий список, провизо); ядра, не совместимые на уровне схемы, получают свои
    формулы (IIb), (IIb-1), ...; узкие (IIa), (IIa-1);
  * ``subgenus-chain`` — то же, но слот в genus рисуется дамби B# (без кружка);
  * ``patent-rvar`` — переменный блок середины рисуется —C(R8)(R9)— (патентный
    приём «смыкания»), альтернативы покрываются wherein-определениями.

Каждая формула = свой шаблон (Chem.Mol с метками X#/Y# и дамми B#/R#),
PNG в патентном стиле (ч/б, кружки-модули, подпись Formula (…)) +
MOL/CDXML (опционально для ChemDraw).

Свой профиль: JSON-файл (см. README «Своя иерархия») или dict в config["profile"]:
любой набор шагов из доступных, свои буквы subgenus, свои широкие списки.

Текст (интро/wherein) здесь НЕ собирается — summary_gen делает это по
структурированным полям (role, fixed, narrowed, y_vars, provisos, module_block).
"""

from __future__ import annotations

import copy
import json
import os
import re

from rdkit import Chem

from .markush import (
    _pick_representative,
    align_to_rep,
    build_core_template,
    build_markush,
)

DEFAULTS = {
    # вторая редакция (I): сужать первую переменную (R, затем B) с > narrow_top_n значений
    "second_edition": True,
    "narrow_top_n": 2,
    # широкий список для Y-переменных отдельного genus (fallback; per-Y — ниже)
    "y_wide_list": "N, NR4, CR4, C(R4)2, S(=O)2, C(=O), C(=S), O, or S",
    # per-Y широкие списки: позиция в кольце / экзоциклическая (=Y)
    "y_ring_wide_list": "N, NR4, O, S, or CR4",
    "y_exocyclic_wide_list": "O or S",
    # как печатать значения Y из данных (N в кольце (в данных это nH) -> NR4)
    "y_text_map": {"O": "O", "N": "NR4", "S": "S", "C": "CR4"},
    # определение вложенной переменной R4
    "nested_r_definition": "each R4 is independently hydrogen or unsubstituted C1-6 alkyl",
    # --- патентный стиль module-circle: определение модуля B ---
    "rb_wide_list": (
        "halo, -CN, -NO2, optionally substituted C1-6 alkyl, optionally substituted "
        "C2-6 alkenyl, optionally substituted C2-6 alkynyl, optionally substituted "
        "C1-6 heteroalkyl, -OR11, -SR11, -N(R12)2, -C(O)R12, -C(O)OR12, -OC(O)R12, "
        "-OC(O)N(R12)2, -C(O)N(R12)2, -N(R12)C(O)R12, -N(R12)C(O)OR12, "
        "-N(R12)C(O)N(R12)2, -N(R12)S(O)2R12, -S(O)R12, -S(O)2R12, "
        "-S(O)2N(R12)2, optionally substituted C3-8 cycloalkyl, optionally "
        "substituted C2-9 heterocycloalkyl, optionally substituted phenyl, or "
        "optionally substituted heteroaryl"
    ),
    "n_definition": "n is 0, 1, 2, 3, or 4",
    # --- X-переменные: «X1 is N or CR2» + широкий список ---
    "x_sub_wide_list": (
        "hydrogen, halo, -CN, -OR11, -SR11, -N(R12)2, optionally substituted C1-6 "
        "alkyl, optionally substituted C1-6 heteroalkyl, optionally substituted "
        "C2-6 alkenyl, and optionally substituted C2-6 alkynyl"
    ),
    "r11_definition": (
        "R11 is hydrogen, optionally substituted C1-6 alkyl, optionally substituted "
        "C2-6 alkenyl, optionally substituted C2-6 alkynyl, optionally substituted "
        "C1-6 heteroalkyl, optionally substituted C3-8 cycloalkyl, optionally "
        "substituted C2-7 heterocycloalkyl, optionally substituted phenyl, or "
        "optionally substituted heteroaryl"
    ),
    "r12_definition": (
        "each R12 is independently selected from hydrogen, -CN, C1-6 alkyl, C1-6 "
        "aminoalkyl, C1-6 hydroxyalkyl, C1-6 haloalkyl, C1-6 heteroalkyl, C3-6 "
        "carbocycle, or a 3- to 6-membered heterocycle"
    ),
    "salt_genus": "or a pharmaceutically acceptable salt or solvate thereof",
    "salt_second": "or a pharmaceutically acceptable salt thereof",
    "salt_narrow": "or a pharmaceutically acceptable salt thereof",
    # профиль иерархии: имя встроенного, путь к JSON или dict
    "profile": "patent-module",
}

# --------------------------------------------------------------------- профили

PROFILE_SUBGENUS_CHAIN = {
    "id": "subgenus-chain",
    "description": "(I) с дамби-слотом B1; subgenus (Ia),(Ib),... рисуют модуль",
    "steps": ["genus", "second_edition", "subgenus_slots", "separate_genus", "narrow_y", "narrower_br"],
    "slot_style": "module",       # genus: слот -> дамби B#
    "subgenus_letters": "abcdefgh",
}

PROFILE_PATENT_MODULE = {
    "id": "patent-module",
    "description": (
        "как в WO 2023/083285: в Formula (I) модуль B — условная фигура (кружок с "
        "буквой, (R^B)n): структура-модуль-структура; (II') — другой genus с "
        "Y-переменными и провизо; несовместимые ядра — свои формулы (IIb), (IIb-1)"
    ),
    "steps": ["genus", "second_edition", "subgenus_slots", "separate_genus",
              "alt_cores", "narrow_y", "narrower_br"],
    "slot_style": "module-circle",  # genus: слот -> кружок с буквой (условная фигура)
    "subgenus_letters": "abcdefgh",
    "module_letters": "BCDEFGH",    # буквы кружков: первый слот -> B, дальше C, ...
}

PROFILE_PATENT_RVAR = {
    "id": "patent-rvar",
    "description": "переменный блок -> —C(R8)(R9)— + провизо смыкания",
    "steps": ["genus", "second_edition", "subgenus_slots", "separate_genus", "narrow_y", "narrower_br"],
    "slot_style": "rvar",         # genus: слот -> C(R8)(R9)
    "subgenus_letters": "abcdefgh",
    # метки R-переменных патентного блока (если заняты — берутся следующие свободные)
    "rvar_labels": ["R8", "R9"],
    # формулировки — дословно из патента-образца (редактируются в профиле)
    "rvar_standard_list": (
        "hydrogen, halo, -CN, optionally substituted C1-6 alkyl, "
        "optionally substituted C1-6 heteroalkyl, optionally substituted C2-6 alkenyl, "
        "and optionally substituted C2-6 alkynyl"
    ),
    "rvar_oxo": True,  # "or R8 and R9 taken together form an oxo"
    "rvar_ring_closure": "an optionally substituted 3-6 membered cycloalkyl or heterocycloalkyl",
    "rvar_aryl_note": (
        "the atom bearing {r1} and {r2} is alternatively part of an optionally "
        "substituted aryl or heteroaryl ring"
    ),
    # повтор линкера: "(CH2)p" — если рядом с блоком есть одноатомный -CH2- линкер
    "linker_repeat_label": "p",
    "linker_repeat_text": "p is 0 or 1",
}

PROFILES = {
    "subgenus-chain": PROFILE_SUBGENUS_CHAIN,
    "patent-module": PROFILE_PATENT_MODULE,
    "patent-rvar": PROFILE_PATENT_RVAR,
}

STEP_LABELS = {  # человекочитаемые имена шагов для отчётов
    "genus": "широкий genus",
    "second_edition": "вторая редакция (I)",
    "subgenus_slots": "subgenus по значениям слотов",
    "separate_genus": "отдельный genus (альтернативные ядра)",
    "alt_cores": "формулы несовместимых ядер (IIb), (IIb-1), ...",
    "narrow_y": "узкий embodiment (Y зафиксированы)",
    "narrower_br": "fallback-позиция (B/R зафиксированы)",
}


def load_profile(profile) -> dict:
    """profile: имя встроенного | путь к JSON | dict. Возвращает слитый профиль."""
    base = dict(PROFILE_SUBGENUS_CHAIN)
    if profile is None:
        return base
    if isinstance(profile, str):
        if profile in PROFILES:
            custom = dict(PROFILES[profile])
        elif os.path.exists(profile):
            with open(profile, encoding="utf-8") as f:
                custom = json.load(f)
        else:
            raise ValueError(f"профиль не найден: {profile} (встроенные: {list(PROFILES)})")
    elif isinstance(profile, dict):
        custom = dict(profile)
    else:
        raise ValueError("profile должен быть строкой (имя/путь) или dict")
    base.update(custom)
    return base


# --------------------------------------------------------------------- утилиты

def _var_sort_key(label: str):
    m = re.match(r"([A-Z]+)(\d+)", label)
    return (m.group(1), int(m.group(2))) if m else (label, 0)


def _values_by_count(d: dict) -> list:
    return sorted(d, key=lambda k: (-len(d[k]), k))


def _slot_values_sorted(sd: dict) -> list:
    return sorted(sd["values"], key=lambda v: (-len(v["mols"]), v["key"]))


def _free_r_labels(taken: set, wanted: list[str], total_r: int) -> list[str]:
    """Пары свободных меток R: сначала желаемые (R8/R9), затем следующие свободные."""
    out = []
    for w in wanted:
        if w not in taken:
            out.append(w)
            taken.add(w)
    n = total_r + 1
    while len(out) < len(wanted):
        cand = f"R{n}"
        if cand not in taken:
            out.append(cand)
            taken.add(cand)
        n += 1
    return out


def _classify_slot_value(v: dict) -> str:
    """Значение слота: 'aryl' (ароматическое кольцо) | 'closure' (насыщенная клетка/кольцо)."""
    m = Chem.MolFromSmiles(v["smiles"])
    if m is None:
        m = Chem.MolFromSmiles(v["smiles"], sanitize=False)
    if m is None:
        return "closure"
    try:
        if any(a.GetIsAromatic() for a in m.GetAtoms()):
            return "aryl"
    except Exception:
        pass
    return "closure"


def _classify_module_class(smiles: str) -> str:
    """Класс значения модуля-B для строки «B is ...» (как в патенте).

    Данные → класс: фенилен -> phenyl; пиридин -> 6-membered heteroaryl;
    кубан (насыщенная клетка) -> a phenyl isostere.
    """
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        m = Chem.MolFromSmiles(smiles, sanitize=False)
    if m is None:
        return "optionally substituted aryl or heteroaryl"
    try:
        Chem.FastFindRings(m)
        rings = m.GetRingInfo().AtomRings()
    except Exception:
        rings = []
    try:
        aromatic = any(a.GetIsAromatic() for a in m.GetAtoms())
    except Exception:
        aromatic = False
    if aromatic and len(rings) == 1 and len(rings[0]) == 6:
        hetero = {a.GetSymbol() for a in m.GetAtoms() if a.GetAtomicNum() not in (0, 6)}
        return "phenyl" if not hetero else "6-membered heteroaryl"
    if aromatic:
        return "optionally substituted aryl or heteroaryl"
    return "a phenyl isostere"


def _module_block(lb: str, sd: dict, prof: dict, letter: str) -> dict:
    """Патентный блок определения модуля B («B is ...; each RB ...; n is ...»)."""
    vals = _slot_values_sorted(sd)
    classes: list[tuple[str, list[str]]] = []
    for v in vals:
        cls = _classify_module_class(v["smiles"])
        if cls not in [c for c, _ in classes]:
            classes.append((cls, []))
        next(t for t in classes if t[0] == cls)[1].append(v["key"])
    # «a phenyl isostere» и прочие классы с артиклем — в конец перечисления
    classes.sort(key=lambda c: (c[0].startswith(("a ", "an ")), c[0]))
    return {
        "slot": lb,
        "letter": letter,
        "classes": classes,
        "value_keys": [v["key"] for v in vals],
        "rb_wide_list": prof.get("rb_wide_list", ""),
        "n_definition": prof.get("n_definition", ""),
    }


def _port_rep_atom(rep_atom: int, fam_main, fam_sub) -> int | None:
    """rep_atom индексирует представителя fam_main; перевести в индексы fam_sub."""
    if fam_main.rep_exact == fam_sub.rep_exact:
        return rep_atom
    mt = align_to_rep(fam_sub.rep_mol, fam_main.rep_mol)  # mt[sub_idx] = main_idx
    if mt is None:
        return None
    inv = {b: a for a, b in enumerate(mt) if b is not None}
    return inv.get(rep_atom)


def _port_x_var(xv: dict, main_cm: list, sub_cm: list) -> dict | None:
    col, gk = xv["column"], xv.get("family_gen")
    if gk is None or col >= len(sub_cm):
        return None
    fam_main = main_cm[col]["families"].get(gk)
    fam_sub = sub_cm[col]["families"].get(gk)
    if fam_main is None or fam_sub is None:
        return None
    ra = _port_rep_atom(xv["rep_atom"], fam_main, fam_sub)
    if ra is None:
        return None
    out = dict(xv)
    out["rep_atom"] = ra
    return out


def _port_r_var(rv: dict, main_cm: list, sub_cm: list) -> dict | None:
    col = rv["column"]
    if col >= len(sub_cm):
        return None
    gk = main_cm[col]["majority_gen"]
    fam_main = main_cm[col]["families"].get(gk)
    fam_sub = sub_cm[col]["families"].get(gk)
    if fam_main is None or fam_sub is None:
        return None
    ra = _port_rep_atom(rv["rep_atom"], fam_main, fam_sub)
    if ra is None:
        return None
    out = dict(rv)
    out["rep_atom"] = ra
    return out


def _rep_value_of_y(sub_mk: dict, yv: dict) -> str | None:
    anchor = sub_mk["anchor_column"]
    for fa in sub_mk["_col_meta"][anchor]["families"].values():
        if any(x["rep_atom"] == yv["rep_atom"] for x in fa.x_vars):
            return fa.rep_mol.GetAtomWithIdx(yv["rep_atom"]).GetSymbol()
    return None


def _correlation_provisos(y_vars: list, y_text) -> list:
    out = []
    for i in range(len(y_vars)):
        for j in range(i + 1, len(y_vars)):
            a, b = y_vars[i], y_vars[j]
            pa = {sym: frozenset(m) for sym, m in a["values"].items()}
            pb = {sym: frozenset(m) for sym, m in b["values"].items()}
            if len(pa) == 2 and {frozenset(v) for v in pa.values()} == {frozenset(v) for v in pb.values()}:
                clauses = []
                for sym_a, mols_a in pa.items():
                    sym_b = next(s for s, mm in pb.items() if frozenset(mm) == mols_a)
                    clauses.append(f"when {a['label']} is {y_text(sym_a)}, {b['label']} is {y_text(sym_b)}")
                out.append("provided that " + "; and ".join(clauses) + ".")
    return out


def _has_ch2_linker_near_slot(mk: dict, slot_col: int) -> bool:
    """Есть ли одноатомный -CH2- линкер (для патентного "(CH2)p, p is 0 or 1")."""
    for f in mk["fragments"]:
        if f["kind"] != "linker":
            continue
        m = Chem.MolFromSmiles(f["smiles"])
        if m is None:
            continue
        heavy = [a for a in m.GetAtoms() if a.GetAtomicNum() > 0]
        if len(heavy) == 1 and heavy[0].GetAtomicNum() == 6 and len(heavy[0].GetNeighbors()) == 2:
            return True
    return False


def _y_wide_list(tpl: dict, yv: dict, cfg: dict) -> str:
    """Широкий список для Y-переменной: позиция в кольце или экзоциклическая (=Y)."""
    try:
        mol = tpl["mol"]
        Chem.FastFindRings(mol)
        for idx, lb in tpl["x_atom_map"].items():
            if lb == yv["label"]:
                if mol.GetAtomWithIdx(int(idx)).IsInRing():
                    return cfg.get("y_ring_wide_list", "")
                return cfg.get("y_exocyclic_wide_list", "")
    except Exception:
        pass
    return cfg.get("y_wide_list", "")


# --------------------------------------------------------------------- сборка цепочки

def build_formula_chain(mk: dict, decomps: list, mols: list, config: dict | None = None) -> dict:
    """mk — результат build_markush (с приватными _col_meta/_spines)."""
    cfg = {**DEFAULTS, **(config or {})}
    prof = load_profile(cfg.get("profile"))
    col_meta, spines = mk["_col_meta"], mk["_spines"]
    anchor = mk["anchor_column"]

    x_labels = sorted(mk["variables"]["X"], key=_var_sort_key)
    b_slots = {lb: sd for lb, sd in mk["variables"]["B"].items() if sd}
    r_vars = {lb: rv for lb, rv in mk["variables"]["R"].items() if rv}
    all_labels = [m["label"] for m in mk["molecules"]]
    steps = prof["steps"]
    letters = prof.get("subgenus_letters", "abcdefgh")

    def y_text(sym):
        return cfg["y_text_map"].get(sym, sym)

    # --- патентный блок C(R8)(R9) (только профиль patent-rvar) ---
    rvar_blocks = {}  # slot_label -> block dict
    if prof.get("slot_style") == "rvar" and b_slots:
        taken = set(r_vars) | set(x_labels)
        n_r = 0
        for lb in r_vars:
            m = re.match(r"R(\d+)", lb)
            if m:
                n_r = max(n_r, int(m.group(1)))
        for i, lb in enumerate(sorted(b_slots, key=_var_sort_key)):
            wanted = prof.get("rvar_labels", ["R8", "R9"])
            pair = _free_r_labels(set(taken), wanted, n_r)
            closure_keys, aryl_keys = [], []
            for v in _slot_values_sorted(b_slots[lb]):
                (aryl_keys if _classify_slot_value(v) == "aryl" else closure_keys).append(v["key"])
            rvar_blocks[lb] = {
                "slot": lb,
                "labels": pair,
                "standard_list": prof.get("rvar_standard_list", ""),
                "oxo": bool(prof.get("rvar_oxo", True)),
                "ring_closure": prof.get("rvar_ring_closure", ""),
                "aryl_note": prof.get("rvar_aryl_note", "").format(r1=pair[0], r2=pair[1]),
                "closure_examples": closure_keys,
                "aryl_examples": aryl_keys,
                "linker_repeat": prof.get("linker_repeat_text", "") if _has_ch2_linker_near_slot(mk, b_slots[lb]["column"]) else "",
            }
            taken |= set(pair)

    # --- патентный стиль module-circle: буквы кружков + блок «B is ...» ---
    module_letters = {}
    module_block = None
    if b_slots:
        circle_letters = list(prof.get("module_letters", "BCDEFGH"))
        for i, lb in enumerate(sorted(b_slots, key=_var_sort_key)):
            if i < len(circle_letters):
                module_letters[lb] = circle_letters[i]
        lb0 = sorted(b_slots, key=_var_sort_key)[0]
        module_block = _module_block(
            lb0, b_slots[lb0], prof, module_letters.get(lb0, "B"))

    # --- метки R-заместителей X-переменных: «X1 is N or CR2» (свободные номера) ---
    n_r = 0
    for lb in r_vars:
        m = re.match(r"R(\d+)", lb)
        if m:
            n_r = max(n_r, int(m.group(1)))
    taken_r = set(r_vars) | {"R11", "R12"}
    x_sub = dict(zip(
        x_labels,
        _free_r_labels(set(taken_r),
                       [f"R{i}" for i in range(1, len(x_labels) + 1)], n_r)))

    formulas = []
    order = [0]

    def add(**kw):
        order[0] += 1
        kw["order"] = order[0]
        formulas.append(kw)

    def vars_subset(x=(), r=(), b=()):
        v = {"B": {}, "Rb": {}, "X": {}, "R": {}}
        for l in x:
            v["X"][l] = copy.deepcopy(mk["variables"]["X"][l])
        for l in r:
            v["R"][l] = copy.deepcopy(r_vars[l])
        for l in b:
            v["B"][l] = copy.deepcopy(b_slots[l])
        return v

    # ================================================ 1. Formula (I) — широкий genus
    if "genus" in steps:
        rvars_genus = []
        genus_rvar = None
        if rvar_blocks:
            lb0 = sorted(rvar_blocks)[0]
            genus_rvar = rvar_blocks[lb0]
            rvars_genus = list(genus_rvar["labels"])
            # слот остаётся в variables (его атомы удаляются), но рисуется
            # не дамби B#, а —C(R8)(R9)— (патентный стиль)
            tpl = build_core_template(
                spines[mk["representative"]["label"]], col_meta,
                vars_subset(x=x_labels, r=list(r_vars), b=[lb0]),
                anchor, rvar_slots={lb0: genus_rvar["labels"]},
            )
        else:
            # module / module-circle: слот остаётся дамби B# (кружок рисует drawing)
            tpl = mk["template"]
        add(
            id="F-I", num="I", label="Formula (I)", role="genus", parent=None,
            template=tpl,
            variables=x_labels + list(b_slots) + list(r_vars) + rvars_genus,
            fixed={}, narrowed={}, y_vars=[], provisos=[], ring_alts=[],
            rvar_block=genus_rvar,
            modules=dict(module_letters) if prof.get("slot_style") == "module-circle" else None,
            module_block=module_block, x_sub=dict(x_sub),
            mols=all_labels, salt=cfg["salt_genus"], rep=mk["representative"]["label"],
        )

    # ================================================ 2. Formula (I), вторая редакция
    if "second_edition" in steps and cfg["second_edition"]:
        narrowed_var, narrowed_keys = None, []
        for pool, kind in ((r_vars, "R"), (b_slots, "B")):
            for lb in sorted(pool, key=_var_sort_key):
                if kind == "R":
                    keys = _values_by_count(pool[lb]["values"])
                else:
                    keys = [v["key"] for v in _slot_values_sorted(pool[lb])]
                if len(keys) > cfg["narrow_top_n"]:
                    narrowed_var, narrowed_keys = lb, keys[: cfg["narrow_top_n"]]
                    break
            if narrowed_var:
                break
        if narrowed_var:
            if rvar_blocks:
                lb0 = sorted(rvar_blocks)[0]
                tpl2 = build_core_template(
                    spines[mk["representative"]["label"]], col_meta,
                    vars_subset(x=x_labels, r=list(r_vars), b=[lb0]),
                    anchor, rvar_slots={lb0: rvar_blocks[lb0]["labels"]},
                )
            else:
                tpl2 = mk["template"]
            add(
                id="F-I-2", num="I-2", label="Formula (I) (second aspect)", role="second_edition", parent="F-I",
                template=tpl2,
                variables=x_labels + list(b_slots) + list(r_vars),
                fixed={}, narrowed={narrowed_var: narrowed_keys}, y_vars=[], provisos=[], ring_alts=[],
                rvar_block=rvar_blocks.get(sorted(rvar_blocks)[0]) if rvar_blocks else None,
                modules=dict(module_letters) if prof.get("slot_style") == "module-circle" else None,
                module_block=module_block, x_sub=dict(x_sub),
                mols=all_labels, salt=cfg["salt_second"], rep=mk["representative"]["label"],
            )

    # ================================================ 3. Formula (Ia), (Ib), ... — subgenus
    if "subgenus_slots" in steps:
        letter_i = 0
        for lb in sorted(b_slots, key=_var_sort_key):
            for v in _slot_values_sorted(b_slots[lb]):
                if letter_i >= len(letters):
                    break
                num = f"I{letters[letter_i]}"
                rep_label = _pick_representative(col_meta, v["mols"])
                t = build_core_template(
                    spines[rep_label], col_meta,
                    vars_subset(x=x_labels, r=list(r_vars)),  # слот lb не берём -> модуль нарисован
                    anchor,
                )
                if not t["x_atom_map"] and not t["dummy_map"]:
                    continue
                add(
                    id=f"F-{num}", num=num, label=f"Formula ({num})", role="subgenus", parent="F-I",
                    template=t,
                    variables=[l for l in x_labels] + [l for l in r_vars] + [l for l in b_slots if l != lb],
                    fixed={lb: v["key"]}, fixed_kind={lb: _classify_slot_value(v)},
                    narrowed={}, y_vars=[], provisos=[], ring_alts=[],
                    rvar_block=None, slot_rvar=rvar_blocks.get(lb),
                    modules=None, module_block=module_block, x_sub=dict(x_sub),
                    mols=v["mols"], salt=cfg["salt_narrow"], rep=rep_label,
                )
                letter_i += 1

    # ================================================ 4-7. Цепочка (II') -> (IIb) -> (IIa) -> (IIa-1)
    alt_labels = sorted({m for a in col_meta[anchor].get("alt_core_modules", []) for m in a["mols"]})
    if alt_labels and "separate_genus" in steps:
        sub_decomps = [d for d in decomps if d.label in alt_labels]
        sub_mols = [r for r in mols if r["label"] in alt_labels]
        sub = build_markush(sub_decomps, sub_mols)
        sub_cm, sub_sp = sub["_col_meta"], sub["_spines"]
        sub_rep = sub["representative"]["label"]

        y_vars = []
        for i, lb in enumerate(sorted(sub["variables"]["X"], key=_var_sort_key), 1):
            xv = sub["variables"]["X"][lb]
            y_vars.append({
                "label": f"Y{i}", "column": xv["column"], "rep_atom": xv["rep_atom"],
                "values": {k: sorted(v) for k, v in xv["values"].items()},
                "data_values_text": " or ".join(y_text(s) for s in sorted(xv["values"])),
            })

        ported = []
        for lb in x_labels:
            xv = mk["variables"]["X"][lb]
            if xv["column"] == anchor:
                continue
            px = _port_x_var(xv, col_meta, sub_cm)
            if px is not None:
                ported.append((lb, px))

        # B-слоты подмножества: в патентном стиле ОСТАЮТСЯ слотами (кружок на схеме),
        # значения фильтруются по подмножеству; R-переменные — с фильтром значений
        sub_b = {}
        for lb, sd in b_slots.items():
            vals = [v for v in sd["values"] if set(v["mols"]) & set(alt_labels)]
            if vals:
                sub_b[lb] = {**copy.deepcopy(sd), "values": vals}
        sub_r = {}
        for lb, rv in r_vars.items():
            pr = _port_r_var(rv, col_meta, sub_cm) or copy.deepcopy(rv)
            pr["values"] = {k: sorted(set(v) & set(alt_labels))
                            for k, v in pr["values"].items() if set(v) & set(alt_labels)}
            if pr["values"]:
                sub_r[lb] = pr

        def build_sub_vars(with_y=True, with_b=True, with_r=True):
            v = {"B": {}, "Rb": {}, "X": {}, "R": {}}
            for lb, px in ported:
                v["X"][lb] = copy.deepcopy(px)
            if with_y:
                for yv in y_vars:
                    v["X"][yv["label"]] = {"rep_atom": yv["rep_atom"], "values": yv["values"],
                                           "column": yv["column"], "label": yv["label"]}
            if with_b:
                v["B"] = copy.deepcopy(sub_b)
            if with_r:
                v["R"] = copy.deepcopy(sub_r)
            return v

        ring_alts = [a for c in sub_cm for a in c.get("alt_core_modules", [])]
        alt_core_mols = {m for a in ring_alts for m in a["mols"]}
        ii_mols = [m for m in alt_labels if m not in alt_core_mols] or list(alt_labels)

        # Вырожденная ветка: подмножество не дало ни одной переменной — формула
        # (II') была бы единичным соединением (не genus). Ветку пропускаем:
        # молекулы остаются покрытыми Formula (I) как embodiments.
        degenerate = not (y_vars or ported or sub_b or sub_r)
        if degenerate:
            print(f"[A] ! Ветка (II\u2032)/(IIa)/(IIa-1) пропущена: альтернативное "
                  f"подмножество ({', '.join(sorted(alt_labels))}) не образует genus — "
                  "0 переменных (формула была бы единичным соединением). "
                  "Молекулы остаются покрытыми Formula (I).")

        # --- Formula (II')
        if not degenerate:
            tII = build_core_template(sub_sp[sub_rep], sub_cm, build_sub_vars(), sub["anchor_column"])
            for yv in y_vars:
                yv["wide_list"] = _y_wide_list(tII, yv, cfg)
            provisos = _correlation_provisos(y_vars, y_text)
            add(
                id="F-II", num="II", label="Formula (II\u2032)", role="separate_genus", parent=None,
                template=tII,
                variables=[lb for lb, _ in ported] + list(sub_b) + list(sub_r) + [y["label"] for y in y_vars],
                fixed={}, narrowed={}, y_vars=y_vars, provisos=provisos, ring_alts=ring_alts,
                rvar_block=None,
                modules=dict(module_letters) if prof.get("slot_style") == "module-circle" else None,
                module_block=module_block, x_sub=dict(x_sub),
                mols=ii_mols, salt=cfg["salt_narrow"], rep=sub_rep,
            )

        # --- Formula (IIa): Y зафиксированы значениями представителя
        if "narrow_y" in steps and not degenerate:
            y_fixed = {}
            ii_a_mols = set(ii_mols)
            for yv in y_vars:
                sym = _rep_value_of_y(sub, yv)
                if sym:
                    y_fixed[yv["label"]] = y_text(sym)
                    ii_a_mols &= set(yv["values"].get(sym, []))
            ii_a_mols = sorted(ii_a_mols) or list(ii_mols)
            tIIa = build_core_template(sub_sp[sub_rep], sub_cm,
                                       build_sub_vars(with_y=False), sub["anchor_column"])
            add(
                id="F-IIa", num="IIa", label="Formula (IIa)", role="narrow", parent="F-II",
                template=tIIa,
                variables=[lb for lb, _ in ported] + list(sub_b) + list(sub_r),
                fixed=dict(y_fixed), narrowed={}, y_vars=[], provisos=[], ring_alts=[],
                rvar_block=None,
                modules=dict(module_letters) if prof.get("slot_style") == "module-circle" else None,
                module_block=module_block, x_sub=dict(x_sub),
                mols=ii_a_mols, salt=cfg["salt_narrow"], rep=sub_rep,
            )

            # --- Formula (IIa-1): + B/R зафиксированы значениями подмножества
            if "narrower_br" in steps:
                fixed2 = dict(y_fixed)
                for lb in sorted(b_slots, key=_var_sort_key):
                    vals = [v for v in _slot_values_sorted(b_slots[lb])
                            if set(v["mols"]) & set(ii_a_mols)]
                    if vals:
                        fixed2[lb] = vals[0]["key"]
                for lb in sorted(r_vars, key=_var_sort_key):
                    keys = [k for k in _values_by_count(r_vars[lb]["values"])
                            if set(r_vars[lb]["values"][k]) & set(ii_a_mols)]
                    if keys:
                        fixed2[lb] = keys[0]
                tII1 = build_core_template(sub_sp[sub_rep], sub_cm,
                                           build_sub_vars(with_y=False, with_b=False, with_r=False),
                                           sub["anchor_column"])
                add(
                    id="F-IIa-1", num="IIa-1", label="Formula (IIa-1)", role="narrower", parent="F-IIa",
                    template=tII1,
                    variables=[lb for lb, _ in ported],
                    fixed=fixed2, narrowed={}, y_vars=[], provisos=[], ring_alts=[],
                    rvar_block=None, modules=None, module_block=module_block, x_sub=dict(x_sub),
                    mols=ii_a_mols, salt=cfg["salt_narrow"], rep=sub_rep,
                )

        # --- Formula (IIb), (IIb-1), ... — ядра, не совместимые со схемой (II')
        if "alt_cores" in steps and not degenerate:
            ii_letters = "bcdefg"
            # X-метки вне якорной колонки (ядро выписано явно — X на ядре не нужны)
            x_non_anchor = [lb for lb in x_labels
                            if mk["variables"]["X"][lb]["column"] != anchor]
            for k, a in enumerate(ring_alts):
                if k >= len(ii_letters):
                    break
                num = f"II{ii_letters[k]}"
                rep_label = a["mols"][0] if a.get("mols") else None
                if rep_label is None or rep_label not in spines:
                    continue
                # (IIb): ядро выписано явно, модуль B — кружок, R/X — переменные
                t_b = build_core_template(
                    spines[rep_label], col_meta,
                    vars_subset(x=x_non_anchor, r=list(r_vars), b=list(b_slots)),
                    anchor,
                )
                if not t_b["x_atom_map"] and not t_b["dummy_map"]:
                    continue
                add(
                    id=f"F-{num}", num=num, label=f"Formula ({num})", role="alt_narrow", parent="F-II",
                    template=t_b,
                    variables=x_non_anchor + list(b_slots) + list(r_vars),
                    fixed={}, narrowed={}, y_vars=[], provisos=[], ring_alts=[],
                    rvar_block=None, alt_core=a["key"],
                    modules=dict(module_letters) if prof.get("slot_style") == "module-circle" else None,
                    module_block=module_block, x_sub=dict(x_sub),
                    mols=list(a["mols"]), salt=cfg["salt_narrow"], rep=rep_label,
                )
                # (IIb-1): + B/R зафиксированы (нарисованы) — конкретное воплощение
                fixed_b1 = {}
                for lb in sorted(b_slots, key=_var_sort_key):
                    vals = [v for v in _slot_values_sorted(b_slots[lb]) if rep_label in v["mols"]]
                    if vals:
                        fixed_b1[lb] = vals[0]["key"]
                for lb in sorted(r_vars, key=_var_sort_key):
                    keys = [kk for kk in _values_by_count(r_vars[lb]["values"])
                            if rep_label in r_vars[lb]["values"][kk]]
                    if keys:
                        fixed_b1[lb] = keys[0]
                t_b1 = build_core_template(
                    spines[rep_label], col_meta,
                    vars_subset(x=x_non_anchor),  # B и R нарисованы
                    anchor,
                )
                add(
                    id=f"F-{num}-1", num=f"{num}-1", label=f"Formula ({num}-1)",
                    role="alt_narrower", parent=f"F-{num}",
                    template=t_b1,
                    variables=x_non_anchor,
                    fixed=fixed_b1, narrowed={}, y_vars=[], provisos=[], ring_alts=[],
                    rvar_block=None, alt_core=a["key"], modules=None,
                    module_block=module_block, x_sub=dict(x_sub),
                    mols=list(a["mols"]), salt=cfg["salt_narrow"], rep=rep_label,
                )

    return {
        "formulas": formulas,
        "config": cfg,
        "profile": prof,
        "module_letters": module_letters,
    }


# --------------------------------------------------------------------- сериализация

def _tpl_public(t: dict) -> dict:
    return {
        "smiles": t["smiles"],
        "molblock": Chem.MolToMolBlock(t["mol"]),
        "x_atom_map": {str(k): v for k, v in t["x_atom_map"].items()},
        "dummy_map": {str(k): v for k, v in t["dummy_map"].items()},
        "slot_columns": {str(k): v for k, v in t.get("slot_columns", {}).items()},
    }


def to_json_dict(chain: dict, image_dir="figs/formulas") -> dict:
    out = []
    for f in chain["formulas"]:
        g = {k: v for k, v in f.items() if k != "template"}
        g["image"] = f"{image_dir}/{f['id']}.png"
        g["template"] = _tpl_public(f["template"])
        out.append(g)
    return {
        "formulas": out,
        "config": chain["config"],
        "profile": {k: v for k, v in chain.get("profile", {}).items()},
        "module_letters": chain.get("module_letters", {}),
    }


def save_chain(chain: dict, path: str):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(to_json_dict(chain), fh, ensure_ascii=False, indent=2)
    return path
