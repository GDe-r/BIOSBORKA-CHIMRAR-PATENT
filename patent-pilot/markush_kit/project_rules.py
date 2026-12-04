"""Правила обработки данных из записки руководителя проекта.

Проект может содержать docx с инструкциями «что включить в заявку, а что
скрыть». Типовые правила (все — необязательные, находятся по шаблонам
формулировок, НЕ по конкретным значениям):

  * renumber_examples  — «химические примеры пронумеровать заново,
                         последовательно с 1»;
  * hide_internal_codes — «внутренние коды в публичную заявку не выводить»;
  * banding             — «по активности точные цифры не раскрываем, интервалы:
                          A — до 50 включительно; B — больше 50, до 1000
                          включительно; C — больше 1000, до 10000 включительно»;
  * keep_exact          — «по PK цифры скрывать не нужно» (обратное бэндингу).

Парсер понимает русские и английские формулировки диапазонов:
  A — до 50 включительно            -> (0, 50]
  B — больше 50, до 1000 включит.   -> (50, 1000]
  C — больше 1000                   -> (1000, inf)
  A — от 10 до 20 включительно      -> [10, 20]
  меньше 10 / менее 10              -> (0, 10)   (без букв: A, B, C по порядку)

К какому тесту относится диапазон — определяет контекст предложения:
«по USP1/по активности/по клеткам» -> enzymatic + cell_viability,
«по hERG» -> herg, «PK/фармакокинетика» -> keep_exact.

Ничего не найдено -> пустые правила: тогда числа печатаются как есть,
а в лог пишется предупреждение (честность важнее угадывания).
"""

from __future__ import annotations

import math
import re

# --------------------------------------------------------------------- диапазоны

_NUM = r"(\d+(?:[.,]\d+)?)"

BAND_PATTERNS = [
    # «B — больше 50, до 1000 включительно» / "B: greater than 50 up to 1000"
    (re.compile(rf"\b([A-ZА-Я])\s*[—–:\-]\s*(?:больше|более|более чем|greater than|>)\s*{_NUM}\s*[,;]?\s*(?:до|up to|≤)\s*{_NUM}", re.I),
     lambda m: (m.group(1).upper(), float(m.group(2)), float(m.group(3)), True, False)),
    # «A — до 50 включительно (больше нуля)» / "A: up to 50"
    (re.compile(rf"\b([A-ZА-Я])\s*[—–:\-]\s*(?:до|менее|less than|up to|≤|<)\s*{_NUM}", re.I),
     lambda m: (m.group(1).upper(), 0.0, float(m.group(2)), True, False)),
    # «C — больше 1000» / "C: more than 1000"
    (re.compile(rf"\b([A-ZА-Я])\s*[—–:\-]\s*(?:больше|более|greater than|>)\s*{_NUM}"),
     lambda m: (m.group(1).upper(), float(m.group(2)), math.inf, False, False)),
    # «B — от 10 до 20 включительно»
    (re.compile(rf"\b([A-ZА-Я])\s*[—–:\-]\s*от\s*{_NUM}\s*до\s*{_NUM}", re.I),
     lambda m: (m.group(1).upper(), float(m.group(2)), float(m.group(3)), True, True)),
]

# безбуквенные диапазоны в перечислении: «меньше 10, от 10 до 20 включительно и больше 20»
NOLETTER_PATTERNS = [
    (re.compile(rf"(?:меньше|менее|less than|<)\s*{_NUM}"),
     lambda m: (0.0, float(m.group(1)), False, False)),
    (re.compile(rf"от\s*{_NUM}\s*до\s*{_NUM}"),
     lambda m: (float(m.group(1)), float(m.group(2)), True, True)),
    (re.compile(rf"(?:больше|более|greater than|>)\s*{_NUM}(?!\s*[,;]?\s*(?:до|up to))"),
     lambda m: (float(m.group(1)), math.inf, False, False)),
]

UNIT_BY_TOKEN = {
    "нм": "nM", "nm": "nM", "нмомь": "nM",
    "мкм": "µM", "um": "µM", "µm": "µM", "mkm": "µM",
    "мм": "mM", "mm": "mM",
}


def _unit_of(sentence: str) -> str:
    m = re.search(r"\b(нМ|мкМ|нм|мкм|µM|uM|nM|mM|мм)\b", sentence, flags=re.IGNORECASE)
    if not m:
        return ""
    tok = m.group(1).lower()
    return UNIT_BY_TOKEN.get(tok, tok)


def parse_bands(text: str) -> list[dict]:
    """Текст с интервалами -> [{label, lo, hi, lo_incl, hi_incl}]."""
    bands: list[dict] = []
    for rx, fn in BAND_PATTERNS:
        for m in rx.finditer(text):
            try:
                label, lo, hi, hi_incl, lo_incl = fn(m)
            except Exception:
                continue
            if hi is not None and lo is not None and hi >= lo:
                bands.append({"label": label, "lo": lo, "hi": (None if math.isinf(hi) else hi),
                              "lo_incl": lo_incl, "hi_incl": hi_incl})
    # дедупликация по label (первое упоминание побеждает)
    seen = set()
    uniq = []
    for b in bands:
        if b["label"] in seen:
            continue
        seen.add(b["label"])
        uniq.append(b)
    if uniq:
        return sorted(uniq, key=lambda b: b["lo"])
    # вариант без букв: A, B, C по порядку появления
    plain: list[tuple] = []
    for rx, fn in NOLETTER_PATTERNS:
        for m in rx.finditer(text):
            try:
                plain.append(fn(m))
            except Exception:
                continue
    if not plain:
        return []
    plain.sort(key=lambda t: t[0])
    out = []
    for i, (lo, hi, hi_incl, lo_incl) in enumerate(plain):
        out.append({"label": chr(ord("A") + i), "lo": lo,
                    "hi": (None if math.isinf(hi) else hi),
                    "lo_incl": lo_incl, "hi_incl": hi_incl})
    return out


def band_value(value: float, bands: list[dict]) -> str:
    """Число -> метка диапазона ('A') либо точное значение, если диапазонов нет."""
    if not bands:
        return _fmt_num(value)
    for b in bands:
        lo_ok = value >= b["lo"] if b["lo_incl"] else value > b["lo"]
        if b["hi"] is None:
            hi_ok = True
        else:
            hi_ok = value <= b["hi"] if b["hi_incl"] else value < b["hi"]
        if lo_ok and hi_ok:
            return b["label"]
    return _fmt_num(value)  # не попал ни в один диапазон — честно печатаем число


def _fmt_num(v) -> str:
    if v is None:
        return "—"
    if isinstance(v, (int, float)):
        if float(v) == int(v):
            return str(int(v))
        return f"{v:g}"
    return str(v)


# --------------------------------------------------------------------- контексты правил

RULE_HIDE_CODES = re.compile(
    r"код\w*\s+[^.]{0,60}не (?:выводить|раскрывать)|не (?:выводить|раскрывать)[^.]{0,60}код\w*"
    r"|в публичн\w+ заявку не выводить|do not (?:disclose|reveal|include)[^.]{0,40}code",
    re.I)
RULE_RENUMBER = re.compile(
    r"пронумер\w+ (?:заново|последовательно|снова)|renumber|нумерация с (?:единицы|1)",
    re.I)
RULE_NO_EXACT = re.compile(
    r"точн\w+ цифр\w+ не раскрыва\w+|не раскрыва\w+[^.]{0,40}цифр|не раскрываем|"
    r"без точных цифр|do not (?:disclose|reveal)[^.]{0,30}(?:numbers|values)", re.I)
RULE_KEEP_EXACT = re.compile(
    r"скрывать ничего не нужно|можно оставить цифр\w+|цифры? с единицами[^.]{0,40}скрывать не нужно"
    r"|ничего скрывать не нужно|keep (?:the )?(?:exact )?(?:numbers|values)", re.I)
# «по контрольным образцам можно оставить цифры» — про РЕФЕРЕНСЫ, не про весь тест
RULE_REFS_EXACT = re.compile(r"контрольн\w+|референс\w+|reference|control", re.I)
RULE_MISSING_DASH = re.compile(r"если замера нет|нет замера|no measurement|прочерк|dash", re.I)

# к какому kind относится предложение про интервалы
KIND_CONTEXT = [
    (re.compile(r"herg", re.I), ["herg"]),
    (re.compile(r"фармакокинет|pk\b|cmax|t1/2|auc", re.I), ["pk"]),
    (re.compile(r"uspm1|usp1|по активности|активност\w+|ферментат|enzymatic|in vitro", re.I),
     ["enzymatic", "cell_viability"]),
    (re.compile(r"клет\w+|cell|пролифераци|viability|жизнеспособн", re.I), ["cell_viability"]),
    (re.compile(r"обоих тестов|оба теста|both tests", re.I), ["enzymatic", "cell_viability"]),
]


def _split_sentences(text: str) -> list[str]:
    parts = re.split(r"(?<=[.!?])\s+|\n+", text or "")
    return [p.strip() for p in parts if p.strip()]


def _split_paragraphs(text: str) -> list[str]:
    """Абзацы — единица разбора правил (интервалы одного правила живут
    в одном абзаце и перечислены через ; — разрывать их нельзя).

    python-docx отдаёт каждый абзац отдельной строкой, поэтому делим
    по любым переводам строк; абзац с внутренними переносами объединяем.
    """
    parts = re.split(r"\n+", text or "")
    out = []
    for p in parts:
        p = p.strip()
        if p:
            out.append(re.sub(r"\s+", " ", p))
    return out


def parse_rules(text: str) -> dict:
    """Текст записки руководителя -> структурированные правила."""
    rules = {
        "source_chars": len(text or ""),
        "renumber_examples": bool(RULE_RENUMBER.search(text or "")),
        "hide_internal_codes": bool(RULE_HIDE_CODES.search(text or "")),
        "refs_keep_exact": False,   # контрольные/референсные образцы — точные числа
        "missing_value": "—",       # символ для «замера нет»
        "bands": {},           # kind -> {unit, bands: [...]}
        "keep_exact": [],      # kinds, где числа печатаем как есть
        "notes": [],           # сырые абзацы-правила (для лога и LLM)
    }
    for para in _split_paragraphs(text or ""):
        is_rule_para = any(rx.search(para) for rx in
                           (RULE_HIDE_CODES, RULE_RENUMBER, RULE_NO_EXACT, RULE_KEEP_EXACT))
        bands_here = parse_bands(para)
        if is_rule_para or bands_here or RULE_MISSING_DASH.search(para):
            rules["notes"].append(para)
        if RULE_MISSING_DASH.search(para):
            rules["missing_value"] = "—"

        # 1) «оставить цифры» — на уровне предложений, чтобы отличить
        #    «по контролам» (refs_keep_exact) от «по всему тесту» (keep_exact)
        for sent in _split_sentences(para):
            if not RULE_KEEP_EXACT.search(sent):
                continue
            if RULE_REFS_EXACT.search(sent):
                rules["refs_keep_exact"] = True
            else:
                kinds = _kinds_of(sent)
                if kinds:
                    rules["keep_exact"].extend(k for k in kinds if k not in rules["keep_exact"])

        # 2) диапазоны — на уровне абзаца (интервалы перечислены через ;)
        if not bands_here:
            continue
        if any(kind in rules["keep_exact"] for kind in _kinds_of(para)):
            continue  # для этого теста разрешены точные числа
        kinds = _kinds_of(para)
        unit = _unit_of(para) or ("nM" if any("viab" in k or "enzym" in k for k in kinds) else "")
        for kind in kinds or ["assay"]:
            entry = rules["bands"].setdefault(kind, {"unit": unit, "bands": []})
            if not entry["unit"]:
                entry["unit"] = unit
            # не перезаписывать уже найденные диапазоны (первый абзац важнее)
            if not entry["bands"]:
                entry["bands"] = bands_here
    # keep_exact перекрывает диапазоны
    for kind in rules["keep_exact"]:
        rules["bands"].pop(kind, None)
    return rules


def _kinds_of(sentence: str) -> list[str]:
    for rx, kinds in KIND_CONTEXT:
        if rx.search(sentence):
            return list(kinds)
    return []


def band_for(rules: dict, kind: str) -> dict | None:
    """Правила диапазонов для типа теста (с fallback на assay)."""
    if not rules:
        return None
    bands = rules.get("bands") or {}
    if kind in bands:
        return bands[kind]
    if "assay" in bands:
        return bands["assay"]
    if kind in (rules.get("keep_exact") or []):
        return None
    return None


def summarize_rules(rules: dict) -> str:
    """Человекочитаемая сводка для лога."""
    if not rules or not (rules.get("bands") or rules.get("renumber_examples")
                         or rules.get("hide_internal_codes") or rules.get("keep_exact")):
        return "правил не найдено (числа будут напечатаны как есть)"
    parts = []
    if rules.get("renumber_examples"):
        parts.append("примеры перенумеровать с 1")
    if rules.get("hide_internal_codes"):
        parts.append("внутренние коды скрыть")
    for kind, entry in (rules.get("bands") or {}).items():
        bs = ", ".join(f"{b['label']}: {b['lo']:g}" + (f"–{b['hi']:g}" if b["hi"] is not None else "+")
                       for b in entry["bands"])
        parts.append(f"диапазоны {kind} [{entry['unit']}]: {bs}")
    for kind in rules.get("keep_exact") or []:
        parts.append(f"{kind}: точные числа")
    return "; ".join(parts)
