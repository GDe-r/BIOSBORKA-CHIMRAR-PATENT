"""Чтение результатов биологических тестов из xlsx-файлов проекта.

Вход: manifest.json (после project_scan) + файлы assay_results/pk_results.
Выход: список «тестов» (assays) в едином виде:

    {
      "kind": "enzymatic" | "cell_viability" | "herg" | "pk" | "assay",
      "name": "USP1/UAF1 enzymatic assay",     # человекочитаемое имя
      "target": "USP1", "cell_lines": [...],
      "unit": "nM",
      "results": {"ISM0247": 12.6, ...},       # код -> число (None = нет замера)
      "extra_cols": {...},                     # PK: код -> {Cmax, T1/2, ...}
      "method_text": "...",                    # метод из листа «Записи»
    }

Коды образцов сопоставляются с кодами SDF: совпало -> «наш» образец;
не совпало -> референс (Ref-A, ML-323, ...). Скрытие/бэндинг делает
генератор секций по правилам project_rules — здесь только честные числа.
"""

from __future__ import annotations

import re
from pathlib import Path

from .project_scan import read_xlsx_sheets, find_targets, find_cell_lines

# --------------------------------------------------------------------- имена тестов

ASSAY_NAME_BY_KIND = {
    "enzymatic": "enzymatic assay",
    "cell_viability": "cell viability assay",
    "herg": "hERG inhibition assay",
    "pk": "pharmacokinetic study",
    "assay": "assay",
}

# как звучит колонка с IC50/значением
VALUE_HEADER_RE = re.compile(r"ic50|ec50|значен|value|активн|activity", re.I)
UNIT_HEADER_RE = re.compile(r"(нм|nm|мкм|µm|um|мм|mm)", re.I)


def _pretty_name(stem: str, kind: str, targets: list[str], cell_lines: list[str]) -> str:
    """Имя теста: из имени файла/мишени/клеточной линии."""
    base = stem.replace("_", "/").strip()
    if targets:
        t = "/".join(targets)
        if kind == "cell_viability" and cell_lines:
            return f"{cell_lines[0]} cell viability assay"
        if kind == "enzymatic":
            return f"{t} enzymatic assay"
        if kind == "herg":
            return "hERG inhibition assay"
        if kind == "pk":
            return "pharmacokinetic study"
    if cell_lines and kind == "cell_viability":
        return f"{cell_lines[0]} cell viability assay"
    return base or ASSAY_NAME_BY_KIND.get(kind, "assay")


def _unit_from_header(header: str) -> str:
    m = UNIT_HEADER_RE.search(header or "")
    if not m:
        return ""
    tok = m.group(1).lower()
    return {"нм": "nM", "nm": "nM", "мкм": "µM", "µm": "µM", "um": "µM",
            "мм": "mM", "mm": "mM"}.get(tok, tok)


# --------------------------------------------------------------------- главный парсер

def load_assay_from_file(info: dict, sdf_codes: list[str]) -> dict | None:
    """Один xlsx (инфо из manifest) -> тест в едином формате."""
    path = info["path"]
    sheets = read_xlsx_sheets(path)
    if not sheets:
        return None
    kind = info.get("kind", "assay")

    # лист с результатами: из манифеста или первый похожий на таблицу
    rows = sheets.get(info.get("results_sheet") or "", [])
    if not rows:
        for srows in sheets.values():
            if srows and len(srows[0]) >= 2 and any(
                    re.search(r"код|образец|compound|sample", str(v or ""), re.I)
                    for v in srows[0]):
                rows = srows
                break
    if not rows:
        return None
    header = [str(v).strip() if v is not None else "" for v in rows[0]]

    # колонка кода и колонки значений
    code_col = None
    for i, h in enumerate(header):
        if re.search(r"код|образец|compound|sample|^id$|название|name", h, re.I):
            code_col = i
            break
    if code_col is None:
        return None
    value_cols = []  # [(idx, заголовок)]
    for i, h in enumerate(header):
        if i == code_col:
            continue
        if VALUE_HEADER_RE.search(h) or kind == "pk":
            value_cols.append((i, h))

    # методы: лист «Записи»
    method_rows = info.get("method_rows") or []
    method_text = "\n".join(": ".join(v for v in r if v) for r in method_rows)

    targets = info.get("targets") or []
    cell_lines = info.get("cell_lines") or []
    name = _pretty_name(Path(path).stem, kind, targets, cell_lines)

    # PK: несколько числовых колонок -> extra_cols
    if kind == "pk":
        extra: dict[str, dict] = {}
        for row in rows[1:]:
            code = str(row[code_col]).strip() if row[code_col] is not None else ""
            if not code:
                continue
            entry = {}
            for i, h in value_cols:
                if i < len(row):
                    entry[h] = row[i]
            extra[code] = entry
        return {
            "kind": "pk", "name": name, "path": path,
            "targets": targets, "cell_lines": cell_lines,
            "unit": "", "results": {}, "extra_cols": extra,
            "method_text": method_text,
            "header": header,
        }

    # обычный тест: одна главная колонка значений (первая числовая с IC50)
    value_col = None
    unit = _unit_from_header(" ".join(header))
    for i, h in value_cols:
        value_col = i
        u = _unit_from_header(h)
        if u:
            unit = u
        break
    if value_col is None:
        # fallback: первая числовая колонка
        for i in range(len(header)):
            if i != code_col and len(rows) > 1 and isinstance(rows[1][i], (int, float)):
                value_col = i
                break
    if value_col is None:
        return None

    results: dict[str, float | None] = {}
    for row in rows[1:]:
        code = str(row[code_col]).strip() if code_col < len(row) and row[code_col] is not None else ""
        if not code or code.lower() in ("none", "название", "код"):
            continue
        raw = row[value_col] if value_col < len(row) else None
        val = None
        if isinstance(raw, (int, float)):
            val = float(raw)
        elif isinstance(raw, str) and raw.strip():
            m = re.search(r"[\d.,]+", raw)
            if m:
                try:
                    val = float(m.group(0).replace(",", "."))
                except ValueError:
                    val = None
        results[code.upper()] = val

    return {
        "kind": kind, "name": name, "path": path,
        "targets": targets, "cell_lines": cell_lines,
        "unit": unit or ("nM" if kind in ("enzymatic", "cell_viability") else ""),
        "results": results, "extra_cols": {},
        "method_text": method_text,
        "header": header,
    }


def load_all_assays(manifest: dict) -> list[dict]:
    """Все тесты проекта из manifest.json."""
    sdf_codes = set(manifest.get("sdf_codes") or [])
    assays = []
    for f in manifest.get("files", []):
        if f.get("role") not in ("assay_results", "pk_results"):
            continue
        try:
            a = load_assay_from_file(f, sdf_codes)
        except Exception as e:
            a = None
            print(f"[assay] не прочитан {f.get('relpath')}: {e}")
        if a and (a.get("results") or a.get("extra_cols")):
            # пометить, какие коды «наши» (из SDF), какие референсы
            a["our_codes"] = sorted(set(a.get("results", {})) & sdf_codes)
            a["ref_codes"] = sorted(set(a.get("results", {})) - sdf_codes
                                    - set(a.get("extra_cols", {})))
            a["pk_codes"] = sorted(set(a.get("extra_cols", {})) & sdf_codes)
            assays.append(a)
    return assays
