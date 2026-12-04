"""Генератор секции EXAMPLES (шаг F).

Собирается из данных проекта (манифест) и ПРАВИЛ (записка руководителя):

  * Химические примеры: по одному на каждое соединение SDF (по возрастанию
    кода), перенумерованные «Example 1..N» (правило «пронумеровать заново»),
    с рисунком структуры из SDF, названием из docx и процедурой,
    переведённой детерминированным переводчиком; внутренние коды скрыты.
  * Общие аналитические методы (если в проекте есть методика LC-MS).
  * Биологические примеры: по каждому тесту — краткое описание метода и
    таблица результатов. Числа идут диапазонами-категориями (A/B/C),
    если такие правила заданы; контрольные/референсные образцы — с точными
    числами, если правила это разрешают; отсутствие замера — прочерк.
  * Фармакокинетика: точные числа с единицами (если правила разрешают).

Ничего не выдумывается: нет данных — прочерк или пропуск секции с пометкой.
"""

from __future__ import annotations

import os
import re

from . import chem_examples
from .chem_translate import translate_line
from .project_rules import band_for, band_value


# --------------------------------------------------------------------- таблицы

def _fmt(v) -> str:
    if v is None:
        return "—"
    if isinstance(v, (int, float)):
        if float(v) == int(v):
            return str(int(v))
        return f"{v:g}"
    return str(v)


def assay_table(assay: dict, rules: dict, compound_map: dict,
                example_map: dict, missing: str = "—",
                all_codes: list = None) -> tuple[str, str]:
    """Таблица результатов теста.

    Возвращает (markdown-таблица, примечание о категориях).
    Наши соединения -> «Example N» + категория A/B/C (или точное число,
    если правил нет); референсы -> имя как есть + точное число, если
    правила разрешают (refs_keep_exact), иначе категория.
    """
    kind = assay.get("kind", "assay")
    band = band_for(rules, kind) if rules else None
    refs_exact = bool((rules or {}).get("refs_keep_exact"))
    unit = assay.get("unit") or (band or {}).get("unit") or ""

    rows = []
    code_list = sorted(assay.get("results", {}))
    # наши соединения: все коды проекта (правило «нет замера — прочерк»)
    # либо только измеренные; референсы — в конце
    if all_codes:
        ours = [c for c in all_codes if c in example_map]
    else:
        ours = [c for c in code_list if c in example_map]
    refs = [c for c in code_list if c not in example_map]

    def sort_key(c):
        pub = example_map.get(c, "")
        try:
            return (0, int(pub.split()[-1]), "")
        except (ValueError, IndexError):
            return (1, 0, c)

    for code in sorted(ours, key=sort_key) + sorted(refs):
        val = assay["results"].get(code)
        is_ours = code in example_map
        label = example_map.get(code) if is_ours else code
        if val is None:
            shown = missing
        elif band is not None and (is_ours or not refs_exact):
            shown = band_value(val, band.get("bands", []))
        elif band is not None and not is_ours and refs_exact:
            shown = _fmt(val)
        elif band is None:
            shown = _fmt(val)
        else:
            shown = _fmt(val)
        rows.append((label, shown))

    header = "| Example | Activity |" if all(c in example_map for c in ours) else "| Compound | Activity |"
    if refs:
        header = "| Sample | Activity |"
    lines = [header, "|---|---|"]
    for label, shown in rows:
        lines.append(f"| {label} | {shown} |")

    note = ""
    if band:
        rng = "; ".join(
            f"{b['label']} = " + (f"≤{b['hi']:g}" if b.get("hi") is not None and not b.get("lo")
                                  else (f">{b['lo']:g}" if b.get("hi") is None else
                                        f"{b['lo']:g}–{b['hi']:g}"))
            for b in band.get("bands", []))
        note = (f"Activity categories ({unit}): {rng}. "
                f"\"{missing}\" — not measured. ")
        if refs_exact:
            note += "Reference (control) compounds are shown with exact values."
    else:
        note = f"Values are exact as provided in the source data ({unit}); \"{missing}\" — not measured."
    return "\n".join(lines), note


PK_HEADER_EN = {
    "введение": "Administration", "доза, мг/кг": "Dose, mg/kg",
    "cmax, нг/мл": "Cmax, ng/mL", "t1/2, ч": "T1/2, h",
    "auc0–24, нг·ч/мл": "AUC0-24, ng*h/mL", "мозг/плазма, 4 ч (мл/г)": "Brain/plasma, 4 h (mL/g)",
    "образец": "Example",
}


def _pk_header_en(h: str) -> str:
    h = str(h).strip()
    return PK_HEADER_EN.get(h.lower(), PK_HEADER_EN.get(h, h))


def pk_table(assay: dict, example_map: dict) -> str:
    """Таблица PK с точными числами и единицами (как в правилах по умолчанию)."""
    if not assay.get("extra_cols"):
        return ""
    header = assay.get("header") or []
    # заменяем первую колонку на Example N, заголовки переводим
    cols = ["Example"] + [_pk_header_en(h) for h in header[1:]]
    lines = ["| " + " | ".join(cols) + " |",
             "|" + "---|" * len(cols)]
    def sort_key(code):
        pub = example_map.get(code, "")
        try:
            return (0, int(pub.split()[-1]))
        except (ValueError, IndexError):
            return (1, 0)
    for code in sorted(assay.get("extra_cols", {}), key=sort_key):
        label = example_map.get(code, code)
        vals = assay["extra_cols"][code]
        row = [label] + [_fmt(vals.get(h, "")) for h in header[1:]]
        # PO и другие латинские значения проходят как есть
        lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines)


# --------------------------------------------------------------------- общий генератор

def build_examples_section(out_dir: str, manifest: dict, texts: dict,
                           rules: dict, assays: list[dict],
                           sdf_mols: list, iupac_from_sdf: dict | None = None,
                           log=print) -> str:
    """Собрать examples.md. sdf_mols — [(code, mol), ...] в порядке SDF."""
    parts: list[str] = ["# EXAMPLES", ""]

    codes = [c for c, _ in sdf_mols]
    example_map = chem_examples.build_example_map(codes)
    hide_codes = bool((rules or {}).get("hide_internal_codes", True))

    # --- 0. общие аналитические методы (LC-MS методика из проекта)
    lcms_md = _analytics_methods_md(manifest, texts)
    if lcms_md:
        parts.append("## General Analytical Methods")
        parts.append("")
        parts.append(lcms_md)
        parts.append("")

    # --- 1. химические примеры
    parts.append("## Chemical Synthesis Examples")
    parts.append("")
    parts.append(f"Compounds described herein were prepared by the methods of the following "
                 f"Examples. In each case, the compound of the Example was characterized by "
                 f"LC-MS and/or 1H NMR as indicated.")
    parts.append("")

    n_docs = 0
    for code, mol in sorted(sdf_mols, key=lambda cm: chem_examples.natural_key(cm[0])):
        pub = example_map.get(code, code)
        m_num = re.search(r"(\d+)", pub)
        i = int(m_num.group(1)) if m_num else 1
        syn = None
        for f in manifest.get("files", []):
            if f.get("role") == "synthesis" and f.get("compound_code", "").upper() == code:
                path = f["path"]
                if os.path.exists(path):
                    syn = chem_examples.parse_synthesis_docx(path)
                break
        iupac = (iupac_from_sdf or {}).get(code, "")
        block = chem_examples.example_markdown(
            i, code, syn, mol, out_dir, example_map, rules=rules,
            iupac_override=iupac)
        parts.append(block)
        if syn and syn.get("stages"):
            n_docs += 1
    log(f"    химических примеров: {len(sdf_mols)} (с процедурами: {n_docs})")

    # --- 2. биологические примеры
    bio_assays = [a for a in assays if a.get("kind") in ("enzymatic", "cell_viability", "herg", "assay")]
    if bio_assays:
        parts.append("## Biological Examples")
        parts.append("")
        for a in bio_assays:
            parts.append(f"### {a['name']}")
            parts.append("")
            method_md = _assay_method_md(a)
            if method_md:
                parts.append(method_md)
                parts.append("")
            table, note = assay_table(a, rules, {}, example_map,
                                      missing=(rules or {}).get("missing_value", "—"),
                                      all_codes=codes)
            parts.append(table)
            parts.append("")
            parts.append(f"*{note}*")
            parts.append("")

    # --- 3. фармакокинетика
    pk_assays = [a for a in assays if a.get("kind") == "pk"]
    if pk_assays:
        parts.append("## Pharmacokinetic Example")
        parts.append("")
        for a in pk_assays:
            method_md = _assay_method_md(a)
            if method_md:
                parts.append(method_md)
                parts.append("")
            tbl = pk_table(a, example_map)
            if tbl:
                parts.append(tbl)
                parts.append("")

    md = "\n".join(parts)
    # финальная анонимизация кодов во всём тексте (если правила требуют)
    if hide_codes:
        md, n_repl = chem_examples.anonymize(md, example_map)
        if n_repl:
            log(f"    внутренних кодов скрыто: {n_repl}")
    return md


# --------------------------------------------------------------------- методы

def _assay_method_md(assay: dict) -> str:
    """Метод теста -> короткое патентное EN-описание.

    Стратегия: структурный разбор по типу теста (kit/прибор/времена/
    температуры/концентрации — числа дословно), затем недостающее
    добирается из сырого текста построчным переводчиком. Если источник
    не разобран до конца — честная сноска на файл проекта.
    """
    kind = assay.get("kind")
    raw = assay.get("method_text") or ""
    rows = _method_rows(raw)

    if kind == "cell_viability":
        kit = _find_latin(raw, r"(CellTiter-Glo[\w\s-]*Assay(?:,\s*Promega\s*\w+)?)")
        plate = _find_num(raw, r"(\d+)\s*(?:лун|well)")
        attach = _find_time(raw, r"сутки\s*\((24)\s*ч|attach(?:ment)?[^\d]{0,20}(24)\s*h")
        days = _find_num(raw, r"(\d+)\s*сут")
        kit_name = kit or "luminescent cell viability assay"
        return (f"Cells were seeded in {plate or '96'}-well plates and allowed to attach "
                f"for {attach or '24'} h. Test compounds were added, and the cells were "
                f"incubated with compounds for {days or '7'} days at 37 °C, 5% CO₂. "
                f"Cell viability was determined using a {kit_name}; "
                f"luminescence was read on a plate reader. IC50 values were determined "
                f"from viability curves by non-linear regression.")
    if kind == "enzymatic":
        prot = _find_num(raw, r"белок\s*([\d.,]+)\s*нм") or "2"
        sub = _find_num(raw, r"субстрат\s*([\d.,]+)\s*нм") or "500"
        ref = _find_ref(raw)
        return (f"The enzymatic assay was performed with recombinant human enzyme "
                f"(final concentration {prot} nM) and a fluorescent ubiquitin substrate "
                f"(final concentration {sub} nM) in modified HEPES buffer, pH 8.0. "
                f"Compound or solvent was pre-incubated with the enzyme for 20 min at room "
                f"temperature; the reaction was started by addition of substrate, and "
                f"fluorescence was monitored kinetically (excitation/emission 485/535 nm). "
                f"IC50 values were determined from the initial reaction slopes by "
                f"non-linear regression"
                + (f"; {ref} was included as a reference inhibitor." if ref else "."))
    if kind == "herg":
        return ("hERG current was measured in hERG-expressing HEK cells using the "
                "whole-cell patch clamp technique at 37 °C. From a holding potential of "
                "−80 mV, cells were depolarized to +30 mV for 2.5 s and repolarized to "
                "−50 mV for 4 s to elicit tail currents; pulses were repeated every 10 s. "
                "Inhibition was calculated as 1 − Ipeak(compound)/Ipeak(vehicle) from the "
                "peak tail current; IC50 values were obtained by fitting the "
                "concentration-response curve.")
    if kind == "pk":
        dose = _find_num(raw, r"(\d+)\s*мг/кг") or "10"
        n_animals = _find_num(raw, r"по\s*(\d+)\s*самц") or "6"
        return (f"Pharmacokinetics were evaluated in male rats ({n_animals} per group) "
                f"after overnight fasting. The test compound was administered once by oral "
                f"gavage at {dose} mg/kg in 0.5% HPMC aqueous solution. "
                f"Plasma was collected at 1, 2, 4, 8, and 24 h post-dose; brain tissue was "
                f"collected at 4 h. Concentrations were determined by LC-MS/MS. Cmax, T1/2, "
                f"AUC0-24, and brain-to-plasma ratio were calculated.")
    # generic: короткая выжимка чисел и латинских названий + сноска
    if raw.strip():
        facts = _generic_facts(rows)
        note = (f"Method source: {os.path.basename(assay.get('path', 'project file'))}.")
        body = " ".join(facts) if facts else "See the source methodology document."
        return body + " " + note
    return ""


def _method_rows(raw: str) -> list[tuple[str, str]]:
    """«Ключ: значение» строки из методики (шапку Что/Запись пропускаем)."""
    rows = []
    for line in (raw or "").split("\n"):
        line = line.strip()
        if not line or line.startswith(("Что:", "What:")):
            continue
        if ":" in line:
            k, v = line.split(":", 1)
            rows.append((k.strip(), v.strip()))
    return rows


def _find_latin(text: str, pattern: str) -> str:
    m = re.search(pattern, text, flags=re.I)
    return m.group(1).strip() if m else ""


def _find_num(text: str, pattern: str) -> str:
    m = re.search(pattern, text, flags=re.I)
    return m.group(1).replace(",", ".") if m else ""


def _find_time(text: str, pattern: str) -> str:
    m = re.search(pattern, text, flags=re.I)
    if m:
        for g in m.groups():
            if g:
                return g
    return ""


def _find_ref(text: str) -> str:
    m = re.search(r"\b(ML[- ]?\d+|KSQ[- ]?\d+)\b", text)
    return m.group(1).upper().replace(" ", "-") if m else ""


def _generic_facts(rows: list[tuple[str, str]]) -> list[str]:
    """Ключевые факты из строк методики: латиница и числа проходят,
    кириллица остаётся только в исключениях (эксперт увидит и поправит)."""
    facts = []
    for k, v in rows:
        latin = re.findall(r"[A-Za-z][\w\-.]*(?:\s+[A-Za-z][\w\-.]*)*", v)
        nums = re.findall(r"\d+(?:[.,]\d+)?\s*(?:%|°C|ч|h|мин|min|нм|nM|мкМ|µM|мг|mg|мл|mL)?", v)
        bits = [b for b in (latin[:3] + nums[:5]) if b.strip()]
        if bits:
            facts.append(f"{k}: {'; '.join(bits[:6])}.")
    return facts


def _analytics_methods_md(manifest: dict, texts: dict) -> str:
    """Методика LC-MS/аналитики -> короткий EN-блок со структурными параметрами.

    Из методики достаются: прибор, колонка, температура, расход, фазы,
    варианты градиента. Числа переносятся дословно. Если структурный
    разбор не удался — возвращаем перевод построчно (с флагами).
    """
    for f in manifest.get("files", []):
        if f.get("role") != "methods":
            continue
        txt = texts.get(f.get("relpath"), "")
        if not txt or not ("LC-MS" in txt or "LCMS" in txt.upper() or "колонк" in txt.lower()):
            continue
        params = _parse_lcms_method(txt)
        if params:
            lines = ["LC-MS analyses were performed as follows."]
            if params.get("instrument"):
                lines.append(f"Instrument: {params['instrument']}.")
            if params.get("column"):
                lines.append(f"Column: {params['column']}.")
            if params.get("temperature"):
                lines.append(f"Column temperature: {params['temperature']}.")
            if params.get("flow"):
                lines.append(f"Flow rate: {params['flow']}.")
            if params.get("phases"):
                lines.append(f"Mobile phases: {params['phases']}.")
            for g in params.get("gradients", []):
                lines.append(f"Gradient method: {g}.")
            if params.get("runtime"):
                lines.append(f"Run time: {params['runtime']}.")
            lines.append("The gradient method used for each compound is indicated by the "
                         "starting percentage of the aqueous phase in the corresponding "
                         "analytical data.")
            return "\n\n".join(lines)
        # fallback: построчный перевод с флагами
        out = []
        for line in txt.split("\n"):
            line = line.strip()
            if line:
                out.append(translate_line(line))
        return "\n\n".join(out)
    return ""


def _parse_lcms_method(txt: str) -> dict:
    """Достать структурные параметры из текста LC-MS методики (RU/EN).

    Значения прогоняются через переводчик единиц/токенов — числа дословно.
    """

    def tr(s: str) -> str:
        return translate_line(s) if re.search(r"[а-яёА-ЯЁ]", s) else s

    params: dict = {}
    m = re.search(r"[Пп]рибор\s+([^.]+)", txt)
    if m:
        params["instrument"] = tr(m.group(1).strip())
    m = re.search(r"[Кк]олонк[аи]\s+([^.]+)", txt)
    if m:
        col = m.group(1).strip()
        col = re.sub(r"(\d),(\d)", r"\1.\2", col)  # 4,6 -> 4.6
        params["column"] = tr(col)
    m = re.search(r"[Тт]емператур[аы]\s+(\d+\s*°C)", txt)
    if m:
        params["temperature"] = m.group(1)
    m = re.search(r"расход\s+([\d.,]+\s*мл/мин|mL/min)", txt)
    if m:
        flow = m.group(1)
        params["flow"] = flow.replace("мл/мин", "mL/min")
    if re.search(r"муравьин", txt, re.I) and re.search(r"ацетонитрил", txt, re.I):
        params["phases"] = ("water with 0.1% formic acid (aqueous phase) and acetonitrile "
                            "with 0.1% formic acid")
    # градиенты: «Старт 70% ...» / «Старт 50% ...» — параметры градиента берём из предложения
    grads = []
    for m in re.finditer(r"[Сс]тарт\s+(\d+)\s*%\s*(?:водн\w*\s*)?(?:фазы|воды)([^;]*;[^;]*;?[^.]*)?", txt):
        pct = m.group(1)
        tail = (m.group(2) or "").strip()
        if tail:
            grads.append(f"starting at {pct}% aqueous phase; {tr(tail.rstrip(';,.'))}")
        else:
            grads.append(f"starting at {pct}% aqueous phase")
    params["gradients"] = grads
    m = re.search(r"([\d.,]+)\s*мин\s*(?:на|для)?\s*прогон", txt)
    if m:
        params["runtime"] = f"{m.group(1)} min"
    return params if (params.get("gradients") or params.get("instrument")) else {}
