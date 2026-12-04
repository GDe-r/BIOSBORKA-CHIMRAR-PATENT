"""Сканер папки проекта: какие файлы есть и какой секции патента что отдать.

Идея (из ТЗ): «сначала смотрим, что за файлы есть, далее говорим, какой
секции откуда читать». Реализовано двумя контурами:

  1. ДЕТЕРМИНИРОВАННЫЙ (по умолчанию, без LLM): для каждого файла
     .sdf/.docx/.xlsx/.csv/.txt/.md/.pdf — чтение и классификация по
     содержимым маркерам. Ничего не выдумывается: если файл не понял —
     роль "other" с выжимкой первых строк, человек решает сам.
  2. LLM-контур (опционально): сомнительные файлы (роль other/ambiguous)
     отправляются одним батчем в LLM (Ollama), которая расставляет роли
     и объясняет, почему. Ответ LLM валидируется: неизвестные роли
     отклоняются, к ответу прикладывается и детерминированная гипотеза.

Роли (manifest.json):
  structures    — SDF со структурами соединений (главный вход химии)
  synthesis     — docx с синтезом конкретного соединения (Стадия/Stage, ЯМР/LC-MS)
  assay_results — xlsx с числами био-тестов (IC50 и т.п.)
  pk_results    — xlsx с фармакокинетикой (Cmax/T1/2/AUC)
  methods       — docx с методикой теста/прибора
  rules         — docx с инструкциями по заявке (руководитель проекта)
  notes         — записка биолога (legacy-формат v2)
  reference     — pdf-патенты-образцы (не парсим, только регистрируем)
  other         — не классифицировано

Для каждого файла с ролью сохраняется выжимка: коды соединений, найденные
в тексте/таблицах (для сопоставления с SDF), мишень, клеточные линии,
тип данных. Всё это попадает в manifest.json — единый вход для
генераторов секций.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path

from .bio_notes import CELL_LINE_FACTS, TARGET_FULL_NAMES

# --------------------------------------------------------------------- общие словари

CODE_RE = re.compile(r"\b([A-Z]{2,6}-?\d{2,6})\b")           # ISM0247, ML-323, KSQ-4279
GENE_RE = re.compile(r"\b([A-Z][A-Z0-9]{1,9})\b")             # USP1, BRCA1, hERG->HERG

SYNTH_MARKERS = ("стадия", "stage", "получение соединени", "synthesis of")
ANALYT_MARKERS = ("ямр", "нмр", "lc-ms", "lcms", "масс-спектр", "mass spec")
METHODS_MARKERS = ("методика", "метод определени", "рабочая запись", "настройки прибора",
                   "protocol", "методы", "в этой постановке", "settings")
RULES_MARKERS = ("в заявку", "нужно включить", "не выводить", "не раскрываем", "не раскрывать",
                 "пронумеровать", "интервал", "скрывать", "включить в", "по заявке",
                 "для публичн")
NOTES_MARKERS = ("мишень", "ингибитор", "ic50", "клеточн", "target", "inhibitor")

SKIP_DIRS = {".git", "__pycache__", "node_modules", "results", "out", "artifacts"}

ASSAY_KIND_BY_KEYWORDS = [
    # (kind, маркеры в имени файла/листа/тексте)
    ("herg", ("herg",)),
    ("pk", ("фармакокинет", "pk_", "_pk", "pk ", "cmax", "t1/2", "t½", "auc")),
    ("cell_viability", ("celltiter", "жизнеспособн", "viability", "пролифераци")),
    ("enzymatic", ("усп1", "usp1", "ферментат", "enzymatic", "ик50", "ic50")),
]


# --------------------------------------------------------------------- чтение файлов

def read_docx_text(path: str) -> str:
    try:
        import docx  # python-docx
    except ImportError:
        return ""
    d = docx.Document(path)
    parts = [p.text for p in d.paragraphs if p.text.strip()]
    for t in d.tables:
        for row in t.rows:
            parts.append("\t".join(c.text for c in row.cells))
    return "\n".join(parts)


def read_xlsx_sheets(path: str) -> dict[str, list[list]]:
    """Все листы -> {имя: строки значений} (пустые ячейки -> None)."""
    try:
        import openpyxl
    except ImportError:
        return {}
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    out = {}
    for ws in wb.worksheets:
        rows = []
        for row in ws.iter_rows(values_only=True):
            if any(v is not None and str(v).strip() for v in row):
                rows.append(list(row))
        out[ws.title] = rows
    wb.close()
    return out


def read_text_file(path: str) -> str:
    try:
        return Path(path).read_text(encoding="utf-8", errors="replace")
    except Exception:
        return ""


# --------------------------------------------------------------------- выжимки

def find_codes(text: str) -> list[str]:
    """Коды соединений вида ISM0247 / ML-323 (без пересечений с генами)."""
    seen: list[str] = []
    for m in CODE_RE.finditer(text or ""):
        code = m.group(1).upper()
        # ген-подобные (BRCA1, RAD18) не считаем кодами образцов:
        # у кодов минимум 2 буквы + 2+ цифры подряд без имени гена
        if re.fullmatch(r"[A-Z]{2,6}\d{2,6}", code):
            if code not in seen:
                seen.append(code)
        elif re.fullmatch(r"[A-Z]{2,6}-\d{2,6}", code):
            if code not in seen:
                seen.append(code)
    return seen


def find_targets(text: str) -> list[str]:
    found = []
    for symbol in TARGET_FULL_NAMES:
        if re.search(rf"\b{re.escape(symbol)}\b", text or ""):
            found.append(symbol)
    # hERG пишется по-разному
    if re.search(r"\bhERG\b|\bHERG\b", text or "", flags=re.IGNORECASE):
        if "hERG" not in found:
            found.append("hERG")
    return found


def find_cell_lines(text: str) -> list[str]:
    found = []
    norm = re.sub(r"[-\s]", "", (text or "").upper())
    for canon in CELL_LINE_FACTS:
        if canon.replace("-", "") in norm:
            found.append(canon)
    return found


# --------------------------------------------------------------------- классификация

def classify_sdf(path: str) -> dict:
    try:
        from rdkit import Chem
        supp = Chem.SDMolSupplier(path)
        mols = [m for m in supp if m]
        names = [(m.GetProp("_Name") or "").strip() for m in mols]
        props = set()
        for m in mols[:5]:
            props |= set(m.GetPropNames())
    except Exception as e:
        return {"path": path, "role": "other", "error": str(e)}
    return {
        "path": path,
        "role": "structures",
        "n_molecules": len(mols),
        "names": names,
        "props": sorted(props),
        "codes": [n for n in names if re.fullmatch(r"[A-Z]{2,6}-?\d{2,6}", n or "")],
    }


def classify_docx(path: str, folder_hint: str = "") -> dict:
    text = read_docx_text(path)
    t = (text or "").lower()
    head = (text or "")[:2000]
    info = {
        "path": path,
        "text": text,
        "n_chars": len(text or ""),
        "codes": find_codes(head),
        "targets": find_targets(head),
        "cell_lines": find_cell_lines(head),
    }

    synth = sum(1 for m in SYNTH_MARKERS if m in t)
    analyt = sum(1 for m in ANALYT_MARKERS if m in t)
    methods = sum(1 for m in METHODS_MARKERS if m in t)
    rules = sum(1 for m in RULES_MARKERS if m in t)
    notes = sum(1 for m in NOTES_MARKERS if m in t)

    # записка руководителя: инструкции про заявку — самый сильный сигнал
    if rules >= 2 and synth == 0:
        info["role"] = "rules"
    elif synth >= 1 and analyt >= 1:
        info["role"] = "synthesis"
    elif methods >= 1:
        info["role"] = "methods"
        kind = "other"
        low_all = t
        for k, marks in ASSAY_KIND_BY_KEYWORDS:
            if any(mm in low_all for mm in marks):
                kind = k
                break
        info["method_kind"] = kind
    elif notes >= 2 and rules == 0:
        info["role"] = "notes"
    elif folder_hint.lower() in ("хими", "chemi", "chemistry") and analyt:
        info["role"] = "synthesis"
    else:
        info["role"] = "other"

    # файл с именем-кодом в химической папке — синтез этого соединения,
    # даже если внутри только заглушка («записей пока нет»)
    if info["role"] in ("other", "notes"):
        fname = Path(path).stem.upper()
        m_code_in_name = re.fullmatch(r"([A-Z]{2,6}-?\d{2,6}).*", fname)
        if m_code_in_name and (info["codes"] or folder_hint.lower().startswith(("хими", "chem"))):
            info["role"] = "synthesis"
            info["ambiguous"] = True  # внутри может не быть стадий — это нормально

    if info["role"] == "synthesis":
        # код соединения: первая строка или имя файла
        first_line = (text or "").strip().splitlines()[0].strip() if text else ""
        code = ""
        if re.fullmatch(r"[A-Z]{2,6}-?\d{2,6}", first_line):
            code = first_line
        fname = Path(path).stem.upper()
        m = re.fullmatch(r"([A-Z]{2,6}-?\d{2,6}).*", fname)
        if not code and m:
            code = m.group(1)
        if not code:
            for c in info["codes"]:
                if c in fname or c in head[:200]:
                    code = c
                    break
        info["compound_code"] = code

    # папка-подсказка уточняет kind для methods
    if info["role"] == "methods" and info.get("method_kind") == "other":
        if "доклинник" in folder_hint.lower() or "preclin" in folder_hint.lower():
            info["method_kind"] = "preclinical"
        elif "биолог" in folder_hint.lower() or "biolog" in folder_hint.lower():
            info["method_kind"] = "biology"
        elif "аналитик" in folder_hint.lower() or "analyt" in folder_hint.lower():
            info["method_kind"] = "analytics"
    return info


def _header_looks_like_results(rows: list[list]) -> tuple[bool, dict | None]:
    """Похож ли лист на таблицу результатов: шапка + колонка кода + колонка числа."""
    if not rows or len(rows) < 2:
        return False, None
    header = [str(v).strip().lower() if v is not None else "" for v in rows[0]]
    if len(header) < 2:
        return False, None
    code_col = None
    for i, h in enumerate(header):
        if re.search(r"код|образец|образца|compound|sample|id|название|name", h):
            code_col = i
            break
    if code_col is None:
        return False, None
    # хотя бы одна числовая колонка с IC50/значениями
    value_col = None
    for i, h in enumerate(header):
        if i == code_col:
            continue
        if re.search(r"ic50|ec50|значен|value|активн|activity|%|ингиб", h):
            value_col = i
            break
    if value_col is None:
        # fallback: любая колонка, где во 2-й строке число
        for i in range(len(header)):
            if i != code_col and len(rows) > 1 and isinstance(rows[1][i], (int, float)):
                value_col = i
                break
    if value_col is None:
        return False, None
    return True, {"code_col": code_col, "value_col": value_col, "header": header}


def classify_xlsx(path: str, folder_hint: str = "") -> dict:
    sheets = read_xlsx_sheets(path)
    info: dict = {"path": path, "sheets": {k: len(v) for k, v in sheets.items()}}
    blob = path.replace("_", " ") + " " + " ".join(sheets.keys())
    for rows in sheets.values():
        for row in rows[:6]:
            blob += " " + " ".join(str(v) for v in row if v is not None)
    blob_l = blob.lower()

    kind = "other"
    for k, marks in ASSAY_KIND_BY_KEYWORDS:
        if any(mm in blob_l for mm in marks):
            kind = k
            break

    # ищем лист с таблицей результатов
    results_sheet = None
    meta: dict | None = None
    for sname, rows in sheets.items():
        if not rows:
            continue
        ok, m = _header_looks_like_results(rows)
        if ok:
            # PK-таблицы узнаём по шапке с Cmax/AUC
            hl = " ".join(str(v).lower() for v in rows[0] if v)
            if re.search(r"cmax|t1/2|t½|auc", hl):
                kind = "pk"
            elif kind == "other":
                kind = "assay"
            results_sheet = sname
            meta = m
            break

    # методы: листы вида «Записи» (Что/Запись)
    method_rows = []
    for sname, rows in sheets.items():
        if rows and len(rows[0]) >= 2:
            h0 = str(rows[0][0] or "").lower()
            if h0 in ("что", "what", "параметр", "parameter", "ключ", "key"):
                method_rows = rows
                break

    info.update({
        "role": "pk_results" if kind == "pk" else ("assay_results" if kind != "other" else "other"),
        "kind": kind,
        "results_sheet": results_sheet,
        "results_header": (meta or {}).get("header"),
        "code_col": (meta or {}).get("code_col") if meta else None,
        "value_col": (meta or {}).get("value_col") if meta else None,
        "has_method_sheet": bool(method_rows),
        "method_rows": [[str(v) for v in r] for r in (method_rows or [])][:30],
        "targets": find_targets(blob),
        "cell_lines": find_cell_lines(blob),
    })
    if info["role"] == "other" and meta is not None:
        info["role"] = "assay_results"
        info["kind"] = "assay"
    return info


# --------------------------------------------------------------------- LLM-контур классификации

LLM_ROLES = ["structures", "synthesis", "assay_results", "pk_results", "methods",
             "rules", "notes", "reference", "other"]

_LLM_SCAN_SYSTEM = """You are a pharmaceutical patent project archivist.
You receive a list of files from a chemistry/biology project folder, each with
a guessed role and a text preview. Decide the final role of each file.

Allowed roles exactly one of:
- structures: SDF with compound structures
- synthesis: per-compound synthesis procedure (multi-step chemistry)
- assay_results: spreadsheet with biological assay numbers (IC50 etc.)
- pk_results: pharmacokinetics spreadsheet (Cmax, T1/2, AUC)
- methods: assay/analytical methodology description document
- rules: instructions about what to include/hide in the patent application
  (e.g. from a project manager)
- notes: biologist's informal notes about experiments
- reference: reference patent PDFs
- other: anything else

Return ONLY JSON: {"files": [{"file": "<name as given>", "role": "<role>",
"reason": "<short>"}]}. No text outside JSON."""


def llm_refine_scan(files: list[dict], backend, log=print) -> dict[str, str]:
    """LLM уточняет роли ТОЛЬКО неклассифицированных файлов (role=other).

    Уверенные детерминированные роли LLM не переопределяет: у неё меньше
    контекста (600 символов превью), чем у детерминированного разборщика.
    """
    ambiguous = [f for f in files if f.get("role") in ("other", None)]
    if not ambiguous:
        return {}
    from .llm_backend import chat_json

    listing = []
    for f in ambiguous:
        preview = (f.get("text") or f.get("preview") or "")[:600].replace("\n", " ")
        listing.append({"file": os.path.basename(f["path"]),
                        "folder": f.get("folder", ""),
                        "guessed_role": f.get("role", "other"),
                        "preview": preview})
    user = ("Files:\n" + json.dumps(ensafety(listing), ensure_ascii=False, indent=1))
    try:
        out = chat_json(backend, _LLM_SCAN_SYSTEM, user, label="scan", log=log)
    except Exception as e:
        log(f"    [scan] LLM не смогла уточнить роли: {e} — оставляю детерминированные")
        return {}
    result = {}
    for item in out.get("files", []):
        role = item.get("role")
        name = item.get("file")
        if role in LLM_ROLES and name:
            result[name] = role
    return result


def ensafety(obj):
    """JSON-безопасная обёртка (на случай нестандартных типов в preview)."""
    return json.loads(json.dumps(obj, ensure_ascii=False, default=str))


# --------------------------------------------------------------------- главный скан

def scan_project(project_dir: str, llm_backend=None, log=print) -> dict:
    project = Path(project_dir)
    if not project.is_dir():
        raise SystemExit(f"не найден каталог проекта: {project_dir}")

    files: list[dict] = []
    for root, dirs, names in os.walk(project):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS and not d.startswith(".")]
        for name in sorted(names):
            ext = Path(name).suffix.lower()
            if ext not in (".sdf", ".docx", ".xlsx", ".xls", ".csv", ".txt", ".md", ".pdf"):
                continue
            p = os.path.join(root, name)
            rel = os.path.relpath(p, project)
            folder_hint = os.path.basename(root)
            try:
                if ext == ".sdf":
                    f = classify_sdf(p)
                elif ext == ".docx":
                    f = classify_docx(p, folder_hint)
                elif ext in (".xlsx", ".xls"):
                    f = classify_xlsx(p, folder_hint)
                elif ext == ".csv":
                    f = {"path": p, "role": "other", "preview": read_text_file(p)[:400]}
                elif ext == ".pdf":
                    f = {"path": p, "role": "reference"}
                else:
                    f = {"path": p, "role": "other", "preview": read_text_file(p)[:400]}
            except Exception as e:
                f = {"path": p, "role": "other", "error": str(e)}
            f["relpath"] = rel
            f["folder"] = folder_hint
            files.append(f)

    # ---- LLM-уточнение неоднозначных
    llm_roles = {}
    if llm_backend is not None and not getattr(llm_backend, "is_offline", False):
        llm_roles = llm_refine_scan(files, llm_backend, log=log)
        for f in files:
            new_role = llm_roles.get(os.path.basename(f["path"]))
            if new_role and new_role != f.get("role"):
                log(f"  [scan] {f['relpath']}: {f.get('role')} -> {new_role} (LLM)")
                f["role_llm"] = new_role
                f["role"] = new_role

    # ---- сводка по ролям
    by_role: dict[str, list[str]] = {}
    for f in files:
        by_role.setdefault(f["role"], []).append(f["relpath"])

    # ---- главный SDF: больше всего молекул
    structures = [f for f in files if f["role"] == "structures"]
    main_sdf = ""
    if structures:
        main_sdf = max(structures, key=lambda f: f.get("n_molecules", 0))["path"]

    # ---- внутренние коды: паттерн из имён молекул главного SDF
    code_pattern = ""
    codes: list[str] = []
    if main_sdf:
        for f in structures:
            if f["path"] == main_sdf:
                codes = f.get("codes", [])
                break
        if codes:
            m = re.match(r"([A-Z]{2,6})", codes[0])
            if m and all(c.startswith(m.group(1)) for c in codes):
                code_pattern = m.group(1)

    manifest = {
        "project_dir": str(project),
        "n_files": len(files),
        "files": [{k: v for k, v in f.items() if k != "text"} for f in files],
        "by_role": by_role,
        "main_sdf": main_sdf,
        "sdf_codes": codes,
        "internal_code_pattern": code_pattern,
        "llm_roles": llm_roles,
    }
    # тексты docx держим отдельно — пригодятся генераторам
    for f in files:
        if "text" in f:
            manifest.setdefault("_texts", {})[f["relpath"]] = f.pop("text")
    return manifest


def save_manifest(manifest: dict, out_path: str) -> None:
    """manifest.json (без тяжёлых текстов) + manifest_texts.json рядом."""
    texts = manifest.pop("_texts", {})
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, ensure_ascii=False, indent=2)
    if texts:
        tp = os.path.join(os.path.dirname(out_path), "manifest_texts.json")
        with open(tp, "w", encoding="utf-8") as fh:
            json.dump(texts, fh, ensure_ascii=False, indent=1)
        manifest["_texts"] = texts  # вернуть в память


def load_manifest(out_dir: str) -> tuple[dict, dict]:
    """(manifest, texts) из каталога результатов."""
    with open(os.path.join(out_dir, "manifest.json"), encoding="utf-8") as f:
        manifest = json.load(f)
    texts = {}
    tp = os.path.join(out_dir, "manifest_texts.json")
    if os.path.exists(tp):
        with open(tp, encoding="utf-8") as f:
            texts = json.load(f)
    return manifest, texts
