"""Генератор секции SUMMARY (шаг C).

Структура — как в патентах на соединения (по образцу WO 2023/083285):

  [0001] вводный абзац  — потребность из Background + преимущества, без конкретики;
  [0002] Formula (I)    — широкий genus: схема + wherein-определения всех переменных;
  [0004] Formula (I) 2-я редакция — independent aspect: одна переменная сужена,
         соль без сольвата, остальные определения те же;
  [0006] Formula (Ia), (Ib), ... — subgenus/embodiments: по схеме с зафиксированным
         модулем B; новые определения не вводятся — наследуются из (I);
  [00xx] Formula (II') — отдельный genus с другим ядром: Y-переменные, широкий
         список, провизо, альтернативные кольцевые модули;
  [00xx] Formula (IIa), (IIa-1) — узкие embodiments (fallback-позиции);
  далее — embodiments по переменным, фармацевтическая композиция, методы лечения;
  Annex A — словарь фрагментов (инструмент черновика, источник закладок docx).

Принцип «точно, без ошибок»: химические термины НИКОГДА не пишутся словами напрямую —
только плейсхолдерами {{id:field}} из реестра. LLM (если включена) только шлифует
прозу и обязана сохранить все плейсхолдеры дословно (валидатор это проверяет).

Формат плейсхолдеров: {{ID:field}}, field in {name, formula_text, iupac, definition,
values_text, wide_list, image, smiles, label}.
"""

from __future__ import annotations

import re
from collections import defaultdict

from rdkit import Chem

from . import bio_aspects

TOKEN_RE = re.compile(r"\{\{([A-Z]+-\d+|[A-Z]+\|[\w]+|CORE-\d+):(\w+)\}\}")

DEFAULT_CONFIG = {
    "title": "SUMMARY",
    # Универсальные значения по умолчанию: мишень/направленность НЕ
    # зашиты. Они приходят из записки биолога (bio.target, bio.diseases),
    # из свойств SDF (sdf_focus: «antiviral compounds» -> вирусные
    # инфекции) или задаются руками в summary_config.json.
    "target": "",          # мишень, напр. "ubiquitin specific protease 1 (USP1)"
    "disease_focus": "",    # главное заболевание, напр. "breast cancer"
    "bio": {},              # факты записки биолога (заполняет шаг C: --notes)
    "disease_list": [],     # локализации заболевания (из записки/конфига)
}


# --------------------------------------------------------------------- фразы-помощники

def _tok(eid: str, field: str = "name") -> str:
    return "{{" + eid + ":" + field + "}}"


def _key_phrase(reg, key: str, with_formula: bool = True) -> str:
    """Ключ фрагмента -> 'имя (формула)' токенами реестра."""
    e = reg.get(key)
    if not e:
        return key
    if with_formula and e.get("formula_text"):
        return f"{_tok(e['id'])} ({_tok(e['id'], 'formula_text')})"
    return _tok(e["id"])


def _values_phrase(reg, keys: list[str]) -> str:
    """'A (-a), B (-b), or C (-c)' — имена+формулы значений переменной."""
    names = [_key_phrase(reg, k) for k in keys if reg.get(k)]
    if not names:
        return ""
    if len(names) == 1:
        return names[0]
    if len(names) == 2:
        return f"{names[0]} or {names[1]}"
    return ", ".join(names[:-1]) + ", or " + names[-1]


def _and_join(parts: list[str]) -> str:
    """['a','b','c'] -> 'a, b, and c'; ['a','b'] -> 'a and b'."""
    if not parts:
        return ""
    if len(parts) == 1:
        return parts[0]
    if len(parts) == 2:
        return f"{parts[0]} and {parts[1]}"
    return ", ".join(parts[:-1]) + ", and " + parts[-1]


def _formula_token(reg, num: str, image_path: str | None) -> str:
    """Токен картинки формулы: {{FRM-000N:image}} либо markdown-путь."""
    e = reg.get(f"FORMULA|{num}")
    if e and e.get("png"):
        return _tok(e["id"], "image")
    return f"![structure]({image_path})" if image_path else ""


# --------------------------------------------------------------------- wherein-блоки

def _x_data_line(reg, label: str) -> str | None:
    e = reg.get(f"XVAR|{label}")
    if e and e.get("values_text"):
        return f"{label} is {e['values_text']};"
    return None


def _x_sub_line(subs: list[str], cfg_chain: dict) -> str | None:
    wide = (cfg_chain or {}).get("x_sub_wide_list", "")
    if not subs or not wide:
        return None
    if len(subs) == 1:
        joined = subs[0]
    elif len(subs) == 2:
        joined = f"{subs[0]} and {subs[1]}"
    else:
        joined = ", ".join(subs[:-1]) + f", and {subs[-1]}"
    return f"each of {joined} is independently selected from {wide};"


def _alkyl_class(reg, keys: list[str]) -> str | None:
    """Все значения — простые алкильные цепочки ≤ C6 -> класс для genus-формулировки."""
    for k in keys:
        e = reg.get(k)
        s = (e or {}).get("smiles", "")
        if not s:
            return None
        m = Chem.MolFromSmiles(s)
        if m is None:
            return None
        carbons = 0
        for a in m.GetAtoms():
            if a.GetAtomicNum() == 6:
                carbons += 1
            elif a.GetAtomicNum() != 0:
                return None
        if carbons > 6:
            return None
        try:
            Chem.FastFindRings(m)
            if m.GetRingInfo().NumRings() > 0:
                return None
        except Exception:
            return None
        for b in m.GetBonds():
            if b.GetBondType() != Chem.BondType.SINGLE:
                return None
    return "optionally substituted C1-6 alkyl"


def _r_lines(mk: dict, reg, f: dict) -> list[str]:
    """R-переменные: «R1 is <класс> (e.g., <значения-токены>, as exemplified herein)»."""
    lines = []
    mols_f = set(f.get("mols", []))
    for label in f.get("variables", []):
        rv = (mk["variables"].get("R") or {}).get(label)
        if not rv:
            continue
        keys = sorted(
            (k for k in rv["values"] if set(rv["values"][k]) & mols_f),
            key=lambda k: (-len(set(rv["values"][k]) & mols_f), k),
        )
        if not keys:
            keys = _sorted_keys(rv["values"])
        phrase = _values_phrase(reg, keys)
        if not phrase:
            continue
        e = reg.get(f"RVAR|{label}")
        lbl = _tok(e["id"], "label") if e else label
        cls = _alkyl_class(reg, keys)
        if cls:
            lines.append(f"{lbl} is {cls} (e.g., {phrase}, as exemplified herein);")
        else:
            lines.append(f"{lbl} is selected from {phrase};")
    return lines


def _sorted_keys(values: dict) -> list:
    return sorted(values, key=lambda k: (-len(values[k]), k))


def _or_join(parts: list[str]) -> str:
    """['a','b','c'] -> 'a, b, or c'; ['a','b'] -> 'a or b'."""
    if not parts:
        return ""
    if len(parts) == 1:
        return parts[0]
    if len(parts) == 2:
        return f"{parts[0]} or {parts[1]}"
    return ", ".join(parts[:-1]) + ", or " + parts[-1]


def _b_module_lines(reg, mb: dict | None) -> list[str]:
    """Патентный блок модуля B: «B is phenyl, …; each RB …; n is …»."""
    if not mb:
        return []
    letter = mb.get("letter", "B")
    classes = [c for c, _ in mb.get("classes", [])]
    # примеры — в том же порядке, что и классы
    ex_keys = [k for _, ks in mb.get("classes", []) for k in ks]
    ex = _values_phrase(reg, ex_keys)
    ex_tok = f" (e.g., {ex}, as exemplified herein)" if ex else ""
    lines = [f"{letter} is {_or_join(classes)}{ex_tok};"]
    if mb.get("rb_wide_list"):
        lines.append(f"each R{letter} is independently selected from {mb['rb_wide_list']};")
    if mb.get("n_definition"):
        lines.append(f"{mb['n_definition']};")
    return lines


def _nested_r_lines(cfg_chain: dict) -> list[str]:
    """Вложенные определения R11/R12 — дословно из патента-образца."""
    out = []
    for key in ("r11_definition", "r12_definition"):
        t = (cfg_chain or {}).get(key, "")
        if t:
            out.append(f"{t};")
    return out


def _wherein_genus(mk: dict, reg, f: dict, cfg_chain: dict | None = None) -> list[str]:
    """Полный wherein-блок Formula (I): X-переменные, R-переменные, модуль B,
    вложенные R11/R12 — или (rvar-профиль) блок R8/R9 с провизо смыкания."""
    rvar = f.get("rvar_block")
    lines = []
    if rvar:
        # --- старый rvar-профиль: X как в данных, слот скрыт, блок R8/R9 ---
        rvar_slots_hidden = {rvar["slot"]}
        for label in f.get("variables", []):
            if label.startswith("X"):
                dl = _x_data_line(reg, label)
                if dl:
                    lines.append(dl)
        for label in f.get("variables", []):
            if label in rvar_slots_hidden:
                continue
            sd = (mk["variables"].get("B") or {}).get(label)
            if not sd:
                continue
            keys = [v["key"] for v in sd["values"]]
            phrase = _values_phrase(reg, keys)
            if phrase:
                lines.append(f"{label} is {phrase};")
        lines += _rvar_lines(reg, rvar)
        for label in f.get("variables", []):
            e = reg.get(f"RVAR|{label}")
            if not e or label in (rvar["labels"] if rvar else []):
                continue
            keys = e.get("values", [])
            phrase = _values_phrase(reg, keys)
            if phrase:
                lines.append(f"{_tok(e['id'], 'label')} is selected from {phrase};")
        return lines

    # --- патентный module-стиль ---
    x_sub = f.get("x_sub") or {}
    subs = []
    for label in f.get("variables", []):
        if not label.startswith("X"):
            continue
        r = x_sub.get(label)
        if r:
            lines.append(f"{label} is N or C{r};")
            subs.append(r)
        else:
            dl = _x_data_line(reg, label)
            if dl:
                lines.append(dl)
    xl = _x_sub_line(subs, cfg_chain or {})
    if xl:
        lines.append(xl)
    lines += _r_lines(mk, reg, f)
    lines += _b_module_lines(reg, f.get("module_block"))
    if not f.get("module_block"):
        # слоты B/Rb без патентного блока модуля — перечисляем значения из данных
        mols_f = set(f.get("mols", []))
        for kind in ("B", "Rb"):
            for label, sd in (mk["variables"].get(kind) or {}).items():
                if not sd:
                    continue
                keys = [v["key"] for v in sd["values"] if set(v["mols"]) & mols_f]
                if not keys:
                    keys = [v["key"] for v in sd["values"]]
                phrase = _values_phrase(reg, keys)
                if phrase:
                    lines.append(f"{label} is selected from {phrase};")
    # вложенные R11/R12 — только если в формуле есть X-переменные
    # (R11/R12 определяют заместители на X-позициях кольца)
    if any(l.startswith("X") for l in f.get("variables", [])):
        lines += _nested_r_lines(cfg_chain or {})
    return lines


def _rvar_lines(reg, rvar: dict) -> list[str]:
    """Патентный блок (как в WO 2023/083285): each of R8 and R9 ...; or taken together ..."""
    r1, r2 = rvar["labels"]
    e1, e2 = reg.get(f"RVAR|{r1}"), reg.get(f"RVAR|{r2}")
    t1 = _tok(e1["id"], "label") if e1 else r1
    t2 = _tok(e2["id"], "label") if e2 else r2
    std = _tok(e1["id"], "definition") if e1 and e1.get("definition") else rvar.get("standard_list", "")
    lines = [f"each of {t1} and {t2} is independently selected from {std};"]
    if rvar.get("oxo"):
        lines.append(f"or {t1} and {t2} taken together form an oxo;")
    closure = rvar.get("ring_closure", "")
    if closure:
        ex = _values_phrase(reg, rvar.get("closure_examples", []))
        ex_tok = f" (e.g., {ex}, as exemplified herein)" if ex else ""
        lines.append(f"or {t1} and {t2} taken together with the carbon to which they are attached "
                     f"form {closure}{ex_tok};")
    note = rvar.get("aryl_note", "")
    if note:
        ex = _values_phrase(reg, rvar.get("aryl_examples", []))
        ex_tok = f" (e.g., {ex}, as exemplified herein)" if ex else ""
        lines.append(f"{note}{ex_tok};")
    if rvar.get("linker_repeat"):
        lines.append(f"{rvar['linker_repeat']};")
    return lines


def _wherein_separate_genus(mk: dict, reg, f: dict, cfg_chain: dict) -> list[str]:
    """Wherein Formula (II'): полный блок как в патенте — X (N or CR), R, модуль B,
    Y-переменные (широкий список + данные), вложенные R4/R11/R12, провизо."""
    lines = _wherein_genus(mk, reg, f, cfg_chain)
    for yv in f.get("y_vars", []):
        e = reg.get(f"YVAR|{yv['label']}")
        wide = yv.get("wide_list") or (e.get("wide_list") if e else "") or (cfg_chain or {}).get("y_wide_list", "")
        data = yv.get("data_values_text", "") or (e.get("values_text") if e else "")
        if wide and data and wide.strip().rstrip(".") != data.strip().rstrip("."):
            lines.append(f"{yv['label']} is selected from {wide}; "
                         f"in certain embodiments, {yv['label']} is {data};")
        elif wide:
            lines.append(f"{yv['label']} is selected from {wide};")
        elif data:
            lines.append(f"{yv['label']} is {data};")
    nested = (cfg_chain or {}).get("nested_r_definition")
    if nested and f.get("y_vars"):
        lines.append(f"{nested};")
    # провизо — последними (логические условия допустимости комбинаций)
    lines += [p for p in f.get("provisos", [])]
    return lines


# --------------------------------------------------------------------- сборка текста

def build_summary(mk: dict, reg, config: dict | None = None, formulas: dict | None = None) -> dict:
    """mk — markush.json; formulas — formulas.json (цепочка). Возвращает {'md','tokens'}."""
    cfg = {**DEFAULT_CONFIG, **(config or {})}
    chain = (formulas or {}).get("formulas", [])
    cfg_chain = (formulas or {}).get("config", {}) or {}
    mod_letters = (formulas or {}).get("module_letters", {}) or {}
    lines = []
    para = [0]

    def P(text=""):
        para[0] += 1
        lines.append(f"[{para[0]:04d}] {text}" if text else "")

    def blank():
        lines.append("")

    def add_formula_figure(f):
        # подпись «Formula (…)» уже впечатана в PNG патентного стиля
        lines.append(_formula_token(reg, f["num"], f.get("image")))
        lines.append("")

    def lbl_of(var: str) -> str:
        """Метка переменной в тексте: слот B1 -> буква кружка B."""
        return mod_letters.get(var, var)

    by_id = {fr["id"]: fr for fr in chain}

    # ================================================== вводный абзац
    bio = cfg.get("bio") or {}
    focus = cfg.get("sdf_focus") or {}
    # мишень: из записки биолога (bio.target) или из конфига; может быть ""
    # (записка без распознаваемой мишени) — тогда мишень в тексте не называем
    target = (bio.get("target") or cfg.get("target") or "").strip()
    if bio.get("has_bio_data") and target:
        intro = (f"The present disclosure addresses the unmet need for compounds and methods that modulate "
                 f"{target}. Provided herein are compounds, pharmaceutical compositions, and methods of "
                 "treatment that meet this need and provide additional advantages, as will become apparent "
                 "from the following summary and the detailed description.")
    elif bio.get("has_bio_data"):
        # факты записки есть, но мишень не распознана — пишем через заболевания
        dis = list(bio.get("diseases") or [])
        if not dis and focus.get("plural"):
            dis = [focus["plural"]]
        if dis:
            intro = (f"The present disclosure addresses the unmet need for compounds and methods for the "
                     f"treatment of {' and '.join(dis)}. Provided herein are compounds, pharmaceutical "
                     "compositions, and methods of treatment that meet this need and provide additional "
                     "advantages, as will become apparent from the following summary and the detailed "
                     "description.")
        else:
            intro = ("The present disclosure provides compounds, pharmaceutical compositions, and methods "
                     "of treatment, as will become apparent from the following summary and the detailed "
                     "description.")
    elif focus.get("plural"):
        # без записки биолога: направленность из свойств SDF — мишень не выдумываем
        cls = focus.get("compound_class") or "compounds"
        intro = (f"The present disclosure addresses the unmet need for compounds and methods for the "
                 f"treatment of {focus['plural']}. Provided herein are {cls}, pharmaceutical "
                 "compositions, and methods of treatment that meet this need and provide additional "
                 "advantages, as will become apparent from the following summary and the detailed "
                 "description.")
    else:
        intro = ("The present disclosure provides compounds, pharmaceutical compositions, and methods "
                 "of treatment, as will become apparent from the following summary and the detailed "
                 "description.")
    # био-факты из записки биолога: чем и на чём проверяли соединения
    if bio.get("has_bio_data"):
        parts = []
        a = bio.get("assays") or {}
        if a.get("enzymatic"):
            cx = bio.get("target_complex") or target or "the target"
            if bio.get("target_complex"):
                enzym = f"inhibition of the enzymatic activity of the {cx} complex"
            else:
                enzym = f"inhibition of the enzymatic activity of {cx}"
            # название субстрата — как в записке (универсально), не выдумываем
            if a.get("substrate_name"):
                enzym += f" using the {a['substrate_name']} substrate"
                if a.get("fluorescence_readout"):
                    enzym += " with kinetic fluorescence readout"
            elif a.get("ubiquitin_substrate") and a.get("fluorescence_readout"):
                enzym += " with a fluorescence readout"
            parts.append(enzym)
        if bio.get("cell_lines"):
            cl0 = bio["cell_lines"][0]
            feats = (bio.get("cell_line_facts") or {}).get(cl0, {})
            dis = feats.get("disease", "")
            marker = "BRCA1-mutant " if "BRCA1 mutant" in feats.get("features", []) else ""
            cell_part = f"antiproliferative activity in {marker}{dis} cells"
            if len(bio["cell_lines"]) == 1:
                cell_part += f" ({cl0})"
            parts.append(cell_part)
        if parts:
            intro += (f" The compounds provided herein were evaluated for "
                      f"{' and '.join(parts)}, as described in the Detailed Description.")
    P(intro)
    blank()

    # ================================================== цепочка формул
    for f in chain:
        role = f.get("role")

        # ---------- Formula (I): широкий genus
        if role == "genus":
            P(f"In one aspect, provided herein is a compound having the structure of Formula (I), {f['salt']}:")
            blank()
            add_formula_figure(f)
            P("wherein,")
            for vl in _wherein_genus(mk, reg, f, cfg_chain):
                lines.append("         " + vl)
            blank()

        # ---------- Formula (I), вторая редакция
        elif role == "second_edition":
            narrowed = f.get("narrowed") or {}
            diff = []
            for var, keys in narrowed.items():
                phrase = _values_phrase(reg, keys)
                if phrase:
                    diff.append(f"{var} is selected from {phrase}")
            P(f"In another aspect, provided herein is a compound of Formula (I), {f['salt']}, wherein "
              + "; ".join(diff) + "; the remaining variables are as defined above for Formula (I):")
            blank()
            add_formula_figure(f)
            blank()

        # ---------- Formula (Ia), (Ib), ...: subgenus (модуль нарисован)
        elif role == "subgenus":
            fixed = f.get("fixed") or {}
            rv = f.get("slot_rvar") or {}
            diff = []
            for var, key in fixed.items():
                kind = (f.get("fixed_kind") or {}).get(var)
                if rv and kind == "closure":
                    diff.append(f"{rv['labels'][0]} and {rv['labels'][1]} taken together with the carbon "
                                f"atom to which they are attached form {_key_phrase(reg, key)}")
                elif rv and kind == "aryl":
                    diff.append(f"the atom bearing {rv['labels'][0]} and {rv['labels'][1]} is part of "
                                f"{_key_phrase(reg, key)} (i.e., {rv['labels'][0]} and {rv['labels'][1]} "
                                "complete said aryl or heteroaryl ring)")
                else:
                    # патентный module-стиль: «wherein B is <модуль>»
                    diff.append(f"{lbl_of(var)} is {_key_phrase(reg, key)}")
            P(f"In some embodiments, provided herein is a compound of Formula (I), wherein "
              + "; ".join(diff) + f", having the structure of {f['label']}:")
            blank()
            add_formula_figure(f)
            P(f"wherein the remaining variables are as defined for Formula (I).")
            blank()

        # ---------- Formula (II'): отдельный genus
        elif role == "separate_genus":
            P(f"In another aspect, provided herein is a compound having the structure of {f['label']}, {f['salt']}:")
            blank()
            add_formula_figure(f)
            P("wherein,")
            for vl in _wherein_separate_genus(mk, reg, f, cfg_chain):
                lines.append("         " + vl)
            blank()

        # ---------- Formula (IIa): узкий embodiment
        elif role == "narrow":
            parent = by_id.get(f.get("parent"), {})
            diff = [f"{var} is {val}" for var, val in (f.get("fixed") or {}).items() if val]
            head = ("wherein " + " and ".join(diff)) if diff else "having the structure"
            P(f"In some embodiments, the compound of {parent.get('label', 'Formula (II\u2032)')} is a compound "
              f"of {f['label']}, {head}:")
            blank()
            add_formula_figure(f)
            rest = _and_join([lbl_of(v) for v in f.get("variables", [])])
            if rest:
                P(f"wherein {rest} are as defined for {parent.get('label', 'Formula (II\u2032)')}.")
            else:
                P(f"wherein the variables are as defined for {parent.get('label', 'Formula (II\u2032)')}.")
            blank()

        # ---------- Formula (IIa-1): ещё уже
        elif role == "narrower":
            parent = by_id.get(f.get("parent"), {})
            grand = by_id.get(parent.get("parent"), {})
            inherited = set((parent.get("fixed") or {}).keys())
            diff = []
            for var, val in (f.get("fixed") or {}).items():
                if var in inherited:
                    continue  # уже зафиксировано в родителе — не повторяем
                if reg.get(val):
                    diff.append(f"{lbl_of(var)} is {_key_phrase(reg, val)}")
                elif val:
                    diff.append(f"{lbl_of(var)} is {val}")
            head = ("wherein " + " and ".join(diff)) if diff else "having the structure"
            P(f"In some embodiments, the compound of {parent.get('label', 'Formula (IIa)')} is a compound "
              f"of {f['label']}, {head}:")
            blank()
            add_formula_figure(f)
            rest = _and_join([lbl_of(v) for v in f.get("variables", [])])
            if rest:
                P(f"wherein {rest} are as defined for {grand.get('label', 'Formula (II\u2032)')}.")
            else:
                P(f"wherein the variables are as defined for {grand.get('label', 'Formula (II\u2032)')}.")
            blank()

        # ---------- Formula (IIb): ядро, не совместимое со схемой (II')
        elif role == "alt_narrow":
            P(f"In some embodiments, provided herein is a compound having the structure of {f['label']}, "
              f"{f['salt']}:")
            blank()
            add_formula_figure(f)
            rest = _and_join([lbl_of(v) for v in f.get("variables", [])])
            if rest:
                P(f"wherein {rest} are as defined for Formula (I).")
            else:
                P("wherein the variables are as defined for Formula (I).")
            blank()

        # ---------- Formula (IIb-1): конкретное воплощение ядра (IIb)
        elif role == "alt_narrower":
            parent = by_id.get(f.get("parent"), {})
            diff = []
            for var, val in (f.get("fixed") or {}).items():
                if reg.get(val):
                    diff.append(f"{lbl_of(var)} is {_key_phrase(reg, val)}")
                elif val:
                    diff.append(f"{lbl_of(var)} is {val}")
            head = ("wherein " + " and ".join(diff) + ":") if diff else ":"
            P(f"In some embodiments, the compound of {parent.get('label', 'Formula (IIb)')} is a compound "
              f"of {f['label']}, " + head)
            blank()
            add_formula_figure(f)
            rest = _and_join([lbl_of(v) for v in f.get("variables", [])])
            if rest:
                P(f"wherein {rest} are as defined for Formula (I).")
            else:
                P("wherein the variables are as defined for Formula (I).")
            blank()

        # ---------- кастомная роль из профиля (другая иерархия — generic-рендер)
        else:
            parent = by_id.get(f.get("parent"), {})
            if parent:
                P(f"In some embodiments, the compound of {parent['label']} is a compound of {f['label']}:")
            else:
                P("In another aspect, provided herein is a compound having the structure of "
                  f"{f['label']}, or a pharmaceutically acceptable salt or solvate thereof:")
            blank()
            add_formula_figure(f)
            wl = _wherein_genus(mk, reg, f) + [p for p in f.get("provisos", [])]
            if wl:
                P("wherein,")
                for vl in wl:
                    lines.append("         " + vl)
            else:
                rest = _and_join(f.get("variables", []))
                if rest:
                    P(f"wherein {rest} are as defined above.")
            blank()

    # ================================================== embodiments по переменным
    for e in reg.entries:
        if e["kind"] == "atom_value" and e.get("label", "").startswith("X"):
            P(f"In some embodiments, {e['label']} is {_tok(e['id'], 'values_text')}.")
    for kind in ("B", "Rb"):
        for label, sd in (mk["variables"].get(kind) or {}).items():
            if not sd:
                continue
            for v in sd["values"]:
                e = reg.get(v["key"])
                if e:
                    P(f"In some embodiments, {lbl_of(label)} is {_key_phrase(reg, v['key'])}.")
    for e in reg.entries:
        if e["kind"] == "atom_value" and (e.get("label") or "").startswith("R") and e.get("values"):
            for k in e["values"]:
                ve = reg.get(k)
                if ve:
                    P(f"In some embodiments, {e['label']} is {_key_phrase(reg, k)}.")
    for fr in chain:
        for yv in fr.get("y_vars", []):
            e = reg.get(f"YVAR|{yv['label']}")
            if e:
                P(f"In certain embodiments, {yv['label']} is {_tok(e['id'], 'values_text')}.")
    last_num = chain[-1]["num"] if chain else "IIa-1"
    if len(chain) > 1:
        P(f"In some embodiments, the compound of any one of Formulae (I) through ({last_num}) is selected from "
          "the compounds exemplified in the Detailed Description, or a pharmaceutically acceptable salt thereof.")
    else:
        P("In some embodiments, the compound of Formula (I) is selected from "
          "the compounds exemplified in the Detailed Description, or a pharmaceutically acceptable salt thereof.")
    blank()

    # ================================================== композиция и методы
    # Блок [0024]-[0031] патента-образца WO 2023/083285: композиция, модуляция,
    # ингибирование, репарация ДНК, лечение, рак + embodiments. Факты — из
    # записки биолога (список ракков — из клеточных линий записки, не из образца).
    # При --llm этот блок дополнительно ПИШЕТСЯ моделью (summary_gen.llm_write_aspects);
    # здесь — детерминированный черновик, который всегда валиден.
    aspect_paras = bio_aspects.deterministic_aspects(bio, cfg)
    for p in aspect_paras[:-1]:
        P(p)
        blank()
    P(aspect_paras[-1])

    # ================================================== Annex A: словарь фрагментов
    blank()
    lines.append("Annex A. Fragment Dictionary")
    lines.append("")
    lines.append("| ID | Variable | Term | Formula | Structure |")
    lines.append("|---|---|---|---|---|")
    for e in reg.entries:
        if e["kind"] in ("substituent", "module", "linker", "alt_core"):
            struct = f"![]({e['png']})" if e.get("png") else ""
            lines.append(
                f"| {e['id']} | {e.get('label', '')} | {_tok(e['id'])} | "
                f"{_tok(e['id'], 'formula_text')} | {struct} |"
            )
    blank()
    lines.append("Annex B. Formulae")
    lines.append("")
    lines.append("| ID | Formula | Role | Variables | Molecules |")
    lines.append("|---|---|---|---|---|")
    for fr in chain:
        e = reg.get(f"FORMULA|{fr['num']}")
        if not e:
            continue
        lines.append(
            f"| {e['id']} | {_tok(e['id'])} | {fr.get('role', '')} | "
            f"{', '.join(fr.get('variables', []))} | {len(fr.get('mols', []))} |"
        )

    md = "\n".join(lines)
    return {"md": md, "tokens": collect_tokens(md)}


# --------------------------------------------------------------------- токены и валидация

def collect_tokens(md: str) -> dict:
    """{token: count} по тексту."""
    out = defaultdict(int)
    for m in TOKEN_RE.finditer(md):
        out[m.group(0)] += 1
    return dict(out)


def resolve_tokens(md: str, reg) -> tuple[str, list[str]]:
    """Подставить значения; возвращает (текст, список нерешённых токенов)."""
    unresolved = []

    def repl(m):
        tok = m.group(0)
        val = reg.resolve(tok[2:-2])
        if val is None:
            unresolved.append(tok)
            return tok
        if m.group(2) == "image":
            return f"![structure]({val})"
        return val

    return TOKEN_RE.sub(repl, md), unresolved


def validate_summary(md: str, reg, required_ids: list[str] | None = None) -> dict:
    """Проверки: все токены существуют; формулы упомянуты; нет «голой химии»."""
    problems = []
    tokens = collect_tokens(md)
    ids = {t.split(":")[0][2:] for t in tokens}
    for t in tokens:
        eid, field = t[2:-2].split(":", 1)
        e = reg.get_by_id(eid)
        if e is None:
            problems.append(f"неизвестный токен {t}")
        elif field != "image":
            from .registry import TOKEN_FIELD_MAP

            real_field = TOKEN_FIELD_MAP.get(field, field)
            if e.get(real_field) in (None, ""):
                problems.append(f"пустое поле {t}")
    # каждая формула цепочки должна быть вставлена картинкой
    for e in reg.entries:
        if e["kind"] == "formula" and e.get("png"):
            if _tok(e["id"], "image") not in tokens:
                problems.append(f"формула {e['id']} не вставлена в текст")
    if required_ids:
        for rid in required_ids:
            if rid not in ids:
                problems.append(f"обязательная запись {rid} не упомянута")
    stripped = TOKEN_RE.sub(" ", md)
    bare = re.findall(r"\b(?:CF3|CH3|OCH3|OMe|MeO|EtO|C2H5|C3H7)\b", stripped)
    return {"ok": not problems, "problems": problems, "warnings": sorted(set(bare)), "tokens": tokens}


# --------------------------------------------------------------------- LLM-шлифовка

LLM_SYSTEM = """You are a patent drafting assistant. You will receive a draft SUMMARY section of a patent
application containing placeholders like {{ID:field}} that reference a terminology registry.
The input may be preceded by BIOLOGIST'S NOTES - factual grounding (assays, cell lines, disease
context) extracted from the biologist's bench notes. Use those notes to keep the intro paragraph
and the treatment-method aspects factually grounded.

RULES (absolute):
1. Keep EVERY placeholder {{...}} EXACTLY as written, character by character. Never translate, rename,
   split, or drop them.
2. Do not introduce new chemical names, formulas, or claims that are not already present via placeholders.
3. Do not invent biology that is not in the notes: no new cell lines, assays, targets, or disease types.
4. You may improve legal prose: sentence flow, transitions, paragraph structure, standard patent phrasing
   (mirror the style of WO 2023/083285: "In one aspect, described herein is ...").
5. Keep the numbered paragraphs [0001], [0002], ... and tables intact.
6. Output ONLY the revised text, no commentary.
"""


def llm_polish(backend, draft_md: str, notes_block: str = "") -> str:
    user = draft_md
    if notes_block:
        user = notes_block + "\n\n---\n\nDRAFT SUMMARY SECTION TO POLISH:\n\n" + draft_md
    return backend.chat(LLM_SYSTEM, user, temperature=0.2)


def split_polish_sections(md: str) -> dict:
    """Выделить «прозаические» блоки для LLM: вводный абзац [0001] и блок
    композиции/методов. Таблицы и wherein-определения не полируются."""
    lines = md.split("\n")
    intro_idx = next((i for i, l in enumerate(lines) if l.startswith("[0001]")), None)
    comp_idx = next((i for i, l in enumerate(lines)
                     if "pharmaceutical composition comprising" in l and l.startswith("[")), None)
    annex_idx = next((i for i, l in enumerate(lines) if l.startswith("Annex A.")), len(lines))
    intro = lines[intro_idx] if intro_idx is not None else ""
    methods = []
    if comp_idx is not None:
        methods = [l for l in lines[comp_idx:annex_idx] if l.strip()]
    return {
        "lines": lines,
        "intro_idx": intro_idx,
        "intro": intro,
        "comp_idx": comp_idx,
        "methods": methods,
        "annex_idx": annex_idx,
    }


def llm_polish_sections(backend, md: str, notes_block: str = "",
                        polish_methods: bool = True) -> tuple[str, dict]:
    """LLM-шлифовка только вводного абзаца и блока методов (там, где работают
    записки биолога); wherein/таблицы остаются детерминированными.

    polish_methods=False — когда блок методов уже СГЕНЕРИРОВАН моделью
    (llm_write_aspects) и его не нужно шлифовать повторно.

    Возвращает (md, отчёт): в md подставлены удачные блоки, в отчёте — статусы.
    """
    sec = split_polish_sections(md)
    report = {"intro": "skipped", "methods": "skipped"}

    def polish_chunk(text: str) -> str | None:
        user = text
        if notes_block:
            user = notes_block + "\n\n---\n\nDRAFT PARAGRAPH(S) TO POLISH:\n\n" + text
        try:
            out = backend.chat(LLM_SYSTEM, user, temperature=0.2)
        except Exception:
            return None
        out = out.strip()
        check = validate_llm_output(text, out, None)
        if not check["ok"]:
            report.setdefault("problems", []).extend(check["problems"])
            return None
        # нумерованные параграфы обязаны сохраниться
        orig_nums = re.findall(r"^\[(\d{4})\]", text, flags=re.M)
        new_nums = re.findall(r"^\[(\d{4})\]", out, flags=re.M)
        if orig_nums != new_nums:
            report.setdefault("problems", []).append("нумерация параграфов изменена")
            return None
        return out

    new_intro = None
    if sec["intro"]:
        new_intro = polish_chunk(sec["intro"])
        report["intro"] = "ok" if new_intro else "rejected"
    new_methods = None
    if polish_methods and sec["methods"]:
        joined = "\n\n".join(sec["methods"])
        polished = polish_chunk(joined)
        if polished:
            new_methods = [l for l in polished.split("\n") if l.strip()]
        report["methods"] = "ok" if new_methods else "rejected"
    elif not polish_methods:
        report["methods"] = "generated_separately"

    if not new_intro and not new_methods:
        return md, report

    lines = sec["lines"]
    if new_intro is not None and sec["intro_idx"] is not None:
        lines[sec["intro_idx"]] = new_intro
    if new_methods is not None and sec["comp_idx"] is not None:
        # заменить диапазон [comp_idx, annex_idx) на новые параграфы + пустые строки
        tail = lines[sec["annex_idx"]:]
        head = lines[:sec["comp_idx"]]
        mid = []
        for l in new_methods:
            mid.append(l)
            mid.append("")
        mid = mid[:-1]  # без последней пустой
        lines = head + mid + [""] + tail
    return "\n".join(lines), report


def llm_write_aspects(backend, md: str, bio: dict, cfg: dict) -> tuple[str, dict]:
    """Блок [0024]-[0031]: LLM ПИШЕТ его из записки биолога (ollama/zai/openai).

    Отличие от llm_polish_sections: там модель шлифует готовый текст, здесь —
    пишет блок с нуля по фактам записки (белый список) и стилю образца.
    Валидатор bio_aspects бракует любое постороннее слово (чужие клеточные
    линии, заболевания, биомаркеры, референс-ингибитор ML-323) — при браке
    остаётся детерминированный черновик.

    Возвращает (md, отчёт со статусом generated/rejected/skipped).
    """
    if not bio or not bio.get("has_bio_data"):
        return md, {"status": "skipped", "reason": "нет био-данных из записки"}
    sec = split_polish_sections(md)
    if sec["comp_idx"] is None or not sec["methods"]:
        return md, {"status": "skipped", "reason": "блок композиции/методов не найден в черновике"}

    paras, gen = bio_aspects.llm_generate_aspects(backend, bio, cfg)
    if not paras:
        return md, gen

    # нумерация: продолжаем с номера первого параграфа заменяемого блока
    m = re.match(r"\[(\d{4})\]", sec["methods"][0])
    start = int(m.group(1)) if m else 24
    new_lines: list[str] = []
    for i, p in enumerate(paras):
        new_lines.append(f"[{start + i:04d}] {p}")
        new_lines.append("")
    new_lines = new_lines[:-1]  # без хвостовой пустой строки

    lines = sec["lines"]
    md2 = "\n".join(lines[:sec["comp_idx"]] + new_lines + [""] + lines[sec["annex_idx"]:])
    gen.update({"n_paragraphs": len(paras), "start_number": start,
                "backend_paragraphs": paras})
    return md2, gen


def validate_llm_output(original: str, polished: str, reg) -> dict:
    """LLM-текст валиден, если: все токены оригинала сохранены, нет новых неизвестных."""
    orig_tokens = set(collect_tokens(original))
    new_tokens = set(collect_tokens(polished))
    missing = orig_tokens - new_tokens
    added = new_tokens - orig_tokens
    problems = [f"потерян токен {t}" for t in sorted(missing)]
    problems += [f"добавлен токен {t}" for t in sorted(added)]
    return {"ok": not problems, "problems": problems}
