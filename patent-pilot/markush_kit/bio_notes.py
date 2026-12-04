"""Биологические записки («Записка Биолога») -> структурный контекст для SUMMARY.

Файл биолога — вход для LLM и для детерминированного черновика:
из него извлекаются факты (мишень, тесты, клеточные линии, референс-ингибитор),
которые превращаются в:

  * вводный абзац SUMMARY (что проверяли и на чём);
  * методы лечения в стиле патента-образца WO 2023/083285 [0026]-[0028]:
    «method of inhibiting USP1», «method of inhibiting or reducing DNA
    repair activity modulated by USP1»;
  * embodiments по онкологии в стиле [0031]: BRCA1 mutant cancer,
    DNA damage repair pathway deficient cancer и т.д.

Поддерживаемые форматы: .docx (python-docx), .txt, .md.
Извлечение — детерминированное (regex + таблица известных клеточных линий),
без LLM: факты биологии не должны «галлюцинировать».
"""

from __future__ import annotations

import os
import re

# --------------------------------------------------------------------- факты о клеточных линиях

# детерминированная таблица: что известно науке о часто встречающихся линиях
CELL_LINE_FACTS = {
    "MDA-MB-436": {
        "disease": "breast cancer",
        "features": ["BRCA1 mutant", "homologous recombination deficient", "triple negative"],
    },
    "MDA-MB-231": {"disease": "breast cancer", "features": ["triple negative", "BRCA1 wild type"]},
    "MDA-MB-453": {"disease": "breast cancer", "features": ["HER2 positive"]},
    "MCF-7": {"disease": "breast cancer", "features": ["ER positive"]},
    "T47D": {"disease": "breast cancer", "features": ["ER positive"]},
    "HCC1937": {"disease": "breast cancer", "features": ["BRCA1 mutant"]},
    "SUM149PT": {"disease": "breast cancer", "features": ["BRCA1 mutant", "triple negative"]},
    "OVCAR3": {"disease": "ovarian cancer", "features": []},
    "A2780": {"disease": "ovarian cancer", "features": ["BRCA2 mutant"]},
    "PDX1": {"disease": "", "features": []},
    "A549": {"disease": "lung cancer", "features": []},
    "HCT116": {"disease": "colon cancer", "features": []},
    "HT-29": {"disease": "colon cancer", "features": []},
}

# regex всех известных линий (регистронезависимо, с вариациями дефисов/пробелов)
_CL_PATTERN = "|".join(
    re.escape(k).replace(r"\-", r"[-\s]?") for k in CELL_LINE_FACTS
)


# --------------------------------------------------------------------- чтение файла

def read_notes(path: str) -> str:
    """docx/txt/md -> текст записки."""
    ext = os.path.splitext(path)[1].lower()
    if ext == ".docx":
        import docx  # python-docx

        d = docx.Document(path)
        parts = [p.text for p in d.paragraphs if p.text.strip()]
        for t in d.tables:
            for row in t.rows:
                parts.append("\t".join(c.text for c in row.cells))
        return "\n".join(parts)
    with open(path, encoding="utf-8") as f:
        return f.read()


# --------------------------------------------------------------------- извлечение фактов

def _find_cell_lines(text: str) -> list:
    found = []
    for m in re.finditer(_CL_PATTERN, text, flags=re.IGNORECASE):
        name = m.group(0).upper().replace(" ", "-")
        # нормализуем к каноническому написанию
        for canon in CELL_LINE_FACTS:
            if canon.replace("-", "") == name.replace("-", ""):
                if canon not in found:
                    found.append(canon)
    return found


def _find_reference_inhibitor(text: str) -> str:
    """Референс-ингибитор (контроль assays) — универсально.

    Ловит коды соединений вида «XX-123», «XXX-45678» (ML-323, KSQ-4279,
    IQ-1, PF-07321332, AMG-510, GS-5806, ...). Дефис обязателен — ген-символы
    (BRCA1, RAD18, PARP1) и обычные слова не матчатся. Известные коды
    записаны явно, чтобы сохранить точное написание.
    """
    known = re.search(r"\b(?:ML[- ]?323|KSQ[- ]?4279|IQ[- ]?1(?:[- ]?S)?)\b",
                      text, flags=re.IGNORECASE)
    if known:
        return known.group(0).upper().replace(" ", "-")
    m = re.search(r"\b([A-Z]{2,4}-\d{1,8})\b", text)
    return m.group(1) if m else ""


def _find_substrate_name(text: str) -> str:
    """Название субстрата из записки (универсально, с учётом падежей:
    «субстрат Ubiquitin Rhodamine 110», "субстратом Dabcyl-Edans").
    Берём 1–6 токенов с заглавной буквы/чисел после любой формы слова
    «субстрат»/"substrate"; ничего не нашли — "".
    """
    m = re.search(
        r"(?:субстрат\w*|substrate\w*)\s+((?:[A-Z][\w\-]*|\d+)(?:\s+(?:[A-Z][\w\-]*|\d+)){0,5})",
        text)
    if not m:
        return ""
    name = m.group(1).strip()
    # обрезаем очевидные нерепрезентативные хвосты (артикулы, концентрации)
    name = re.sub(r"\s+(?:R&D|Sigma|Invitrogen|Thermo)\b.*$", "", name)
    return name


# --------------------------------------------------------------------- поиск мишени

# Полные названия для часто встречающихся символов мишеней (расширяемый
# справочник: добавить строку — и записка с новым символом получит полное
# патентное написание). Символы без записи используются как есть.
TARGET_FULL_NAMES = {
    "USP1": "ubiquitin specific protease 1 (USP1)",
    "USP2": "ubiquitin specific protease 2 (USP2)",
    "USP7": "ubiquitin specific protease 7 (USP7)",
    "KRAS": "Kirsten rat sarcoma viral oncogene homolog (KRAS)",
    "BRAF": "B-Raf proto-oncogene serine/threonine kinase (BRAF)",
    "EGFR": "epidermal growth factor receptor (EGFR)",
    "BTK": "Bruton's tyrosine kinase (BTK)",
    "HDAC": "histone deacetylase (HDAC)",
    "PARP1": "poly (ADP-ribose) polymerase 1 (PARP1)",
    "MPO": "myeloperoxidase (MPO)",
    "Mpro": "the main protease (Mpro)",
}

# маркеры контекста, в которых рядом стоящее слово — likely мишень
_TARGET_CONTEXT = (
    "мишень", "target", "ингибитор", "ингибиторы", "ингибирование",
    "inhibitor", "inhibitors", "inhibition", "modulator", "modulates",
    "модулятор", "инактиватор",
)

# слова, которые точно не являются мишенями (буферы, нуклеотиды, служебные)
_STOP_TOKENS = {
    "HEPES", "DMSO", "ATP", "GTP", "DNA", "RNA", "ADP", "AMP", "EDTA", "PBS",
    "R", "D", "L", "E", "GR", "PDX", "CELL", "THE", "FOR", "IN", "OF", "TO",
    "AND", "OR", "NOT", "ML", "KD", "IC", "EC", "CC", "NO", "NM", "UM", "MM",
    "PG", "ML", "UNIT", "FLAG", "HIS", "GST",
}


def _target_full_name(symbol: str) -> str:
    """Символ -> полное патентное написание (или символ как есть)."""
    s = (symbol or "").strip()
    if not s:
        return ""
    if s in TARGET_FULL_NAMES:
        return TARGET_FULL_NAMES[s]
    # USP1/UAF1-подобные комплексы из двух символов — уже полное написание
    return s


def _find_target(text: str) -> tuple[str, str]:
    """(мишень для текста, комплекс) — универсальный поиск по записке.

    Порядок попыток (первое непустое побеждает):
      1. комплекс «X/Y» рядом со словами комплекс/complex/ассоциирован;
      2. символ из TARGET_FULL_NAMES, встречающийся в тексте
         (USP1, KRAS, BRAF, ... — учитывается и контекст «ингибитор X»);
      3. ген-символоподобный токен рядом с маркером контекста
         («ингибиторы Mpro», "inhibitor of GSK3", «мишень — CDK9");
      4. ничего не найдено -> ("", "") — мишень не выдумывается.
    """
    complex_ = ""
    # 1) комплекс X/Y (например «комплекса USP1/UAF1»)
    m = re.search(r"\b([A-Z][A-Za-z0-9]{1,6})\s*/\s*([A-Z][A-Za-z0-9]{1,6})\b",
                  text)
    if m and re.search(r"комплекс|complex|ассоци|associat", text, flags=re.IGNORECASE):
        complex_ = f"{m.group(1)}/{m.group(2)}"

    # 2) известные символы из справочника (контекст не обязателен)
    for symbol in TARGET_FULL_NAMES:
        if re.search(rf"\b{re.escape(symbol)}\b", text):
            return _target_full_name(symbol), complex_

    # 3) ген-символоподобный токен рядом с маркером контекста
    for m2 in re.finditer(rf"({'|'.join(_TARGET_CONTEXT)})\s+(?:of\s+|[-—–:\s]+)([A-Za-z][A-Za-z0-9]{1,8})",
                          text, flags=re.IGNORECASE):
        cand = m2.group(2)
        if cand.upper() in _STOP_TOKENS or cand.lower() in ("активност", "комплекс"):
            continue
        # должен выглядеть как символ: с заглавной, есть заглавные буквы
        if not re.match(r"^[A-Z]", cand):
            continue
        return _target_full_name(cand), complex_

    return "", complex_


def _find_assays(text: str) -> dict:
    t = text.lower()
    enzymatic = bool(re.search(r"ферментатив|enzymatic|ингибир.{0,40}активности", t))
    substrate = bool(re.search(r"родамин|rhodamine|субстрат|substrate", t))
    fluorescence = bool(re.search(r"флуоресценц|fluorescence", t))
    viability = bool(re.search(r"жизнеспособн|viability|celltiter", t))
    luminescence = bool(re.search(r"люминесценц|luminescence", t))
    return {
        "enzymatic": enzymatic,
        "ubiquitin_substrate": substrate,
        "fluorescence_readout": fluorescence,
        "cell_viability": viability,
        "luminescence_readout": luminescence,
    }


# --------------------------------------------------------------------- главный разбор

def parse_notes(path: str) -> dict:
    """Файл записки -> структурированный био-контекст для summary_gen."""
    text = read_notes(path)
    target, target_complex = _find_target(text)
    cell_lines = _find_cell_lines(text)
    ref_inhibitor = _find_reference_inhibitor(text)
    assays = _find_assays(text)
    substrate_name = _find_substrate_name(text)
    if substrate_name:
        assays["substrate_name"] = substrate_name

    # болезни и фичи из клеточных линий
    diseases = []
    features = []
    for cl in cell_lines:
        facts = CELL_LINE_FACTS.get(cl, {})
        if facts.get("disease") and facts["disease"] not in diseases:
            diseases.append(facts["disease"])
        for f in facts.get("features", []):
            if f not in features:
                features.append(f)

    # embodiments в стиле патента-образца [0031]: только из феч клеточных
    # линий (порядок и состав — как в принятом эталонном прогоне проекта USP1:
    # BRCA1 mutant, BRCA1-deficient, DNA damage repair pathway deficient,
    # homologous recombination deficient)
    cancer_embodiments = []
    if "BRCA1 mutant" in features:
        cancer_embodiments.append("the cancer is a BRCA1 mutant cancer")
        cancer_embodiments.append("the cancer is a BRCA1-deficient cancer")
    if "BRCA2 mutant" in features:
        cancer_embodiments.append("the cancer is a BRCA2 mutant cancer")
    if "homologous recombination deficient" in features or "BRCA1 mutant" in features:
        cancer_embodiments.append("the cancer is a DNA damage repair pathway deficient cancer")
    if "homologous recombination deficient" in features:
        cancer_embodiments.append("the cancer is a homologous recombination deficient cancer")

    return {
        "source_file": os.path.basename(path),
        "text": text,
        "target": target,
        "target_complex": target_complex,
        "reference_inhibitor": ref_inhibitor,
        "assays": assays,
        "cell_lines": cell_lines,
        "cell_line_facts": {cl: CELL_LINE_FACTS[cl] for cl in cell_lines if cl in CELL_LINE_FACTS},
        "diseases": diseases,
        "disease_focus": diseases[0] if diseases else "",
        "features": features,
        "cancer_embodiments": cancer_embodiments,
        "has_bio_data": bool(cell_lines or target_complex or assays.get("enzymatic")),
    }


def notes_for_llm(bio: dict) -> str:
    """Компактная сводка записки для промпта LLM (без сырого текста)."""
    if not bio or not bio.get("has_bio_data"):
        return ""
    lines = ["BIOLOGIST'S NOTES (grounding facts for the intro and method aspects):"]
    if bio.get("target_complex"):
        lines.append(f"- Target complex assayed: {bio['target_complex']}"
                     + (f" ({bio['target']})" if bio.get("target") else "") + ".")
    elif bio.get("target"):
        lines.append(f"- Target assayed: {bio['target']}.")
    a = bio.get("assays", {})
    if a.get("enzymatic"):
        cx = bio.get("target_complex") or bio.get("target") or "the target"
        sub = ""
        if a.get("substrate_name"):
            sub = f" using the {a['substrate_name']} substrate"
            if a.get("fluorescence_readout"):
                sub += " with kinetic fluorescence readout"
        elif a.get("ubiquitin_substrate"):
            sub = " using a ubiquitin-rhodamine substrate with kinetic fluorescence readout"
        lines.append("- Compounds were evaluated for inhibition of the enzymatic activity of "
                     + (f"the {cx} complex" if bio.get("target_complex") else f"{cx}")
                     + sub + ".")
    if bio.get("cell_lines"):
        cls = ", ".join(bio["cell_lines"])
        lines.append(f"- Cellular activity was evaluated in {cls} cells"
                     + (" (CellTiter-Glo luminescent viability assay)" if a.get("cell_viability") else "") + ".")
    for cl, facts in (bio.get("cell_line_facts") or {}).items():
        if facts.get("features"):
            lines.append(f"- {cl} is a {facts['disease']} cell line ({'; '.join(facts['features'])}).")
    if bio.get("reference_inhibitor"):
        lines.append(f"- Reference inhibitor used as assay control: {bio['reference_inhibitor']} "
                     "(do NOT claim it as a compound described herein).")
    lines.append("- Use these facts ONLY to ground the intro paragraph and the treatment-method "
                 "aspects; do not invent new biology, assays, or cell lines.")
    return "\n".join(lines)


# --------------------------------------------------------------------- направленность из свойств SDF

# Когда записка биолога не передана, терапевтическая направленность определяется
# по свойствам SDF (Title и т.п.): «Nitrile-containing antiviral compounds» ->
# лечение вирусных инфекций. Правила отсортированы от частного к общему;
# берётся первое совпадение. Факты при этом НЕ выдумываются: из SDF берётся
# только то, что заявил сам депонент.
_SDF_FOCUS_RULES = [
    (("covid-19", "covid19", "sars-cov-2", "sars cov 2", "coronavirus"),
     {"disease": "viral infection", "plural": "viral infections",
      "embodiments": ["the viral infection is a coronavirus infection (e.g., COVID-19)"]}),
    (("antiviral",),
     {"disease": "viral infection", "plural": "viral infections", "embodiments": []}),
    (("antibacterial", "antibiotic"),
     {"disease": "bacterial infection", "plural": "bacterial infections", "embodiments": []}),
    (("antifungal",),
     {"disease": "fungal infection", "plural": "fungal infections", "embodiments": []}),
    (("antiparasitic", "antimalarial"),
     {"disease": "parasitic infection", "plural": "parasitic infections", "embodiments": []}),
    (("antiinflammatory", "anti-inflammatory"),
     {"disease": "inflammatory disease", "plural": "inflammatory diseases", "embodiments": []}),
    (("anticancer", "anti-cancer", "antitumor", "anti-tumor", "antineoplastic",
      "antiproliferative"),
     {"disease": "cancer", "plural": "cancers", "embodiments": []}),
]


def focus_from_sdf_props(props: dict) -> dict | None:
    """Свойства SDF -> терапевтическая направленность (или None).

    Используется, когда записка биолога не передана: методы лечения пишутся
    по направленности из метаданных SDF (без выдумывания мишени).
    """
    if not props:
        return None
    text = " ".join(
        str(props.get(k, "")) for k in ("Title", "title", "Activity", "activity", "Name")
    ).lower()
    if not text.strip():
        return None
    for keys, focus in _SDF_FOCUS_RULES:
        if any(k in text for k in keys):
            out = dict(focus)
            out["source"] = "sdf_props"
            # класс соединений из Title: «Nitrile-containing antiviral compounds»
            t = str(props.get("Title", "")).strip()
            if t:
                out["compound_class"] = t[0].lower() + t[1:]
            return out
    return None
