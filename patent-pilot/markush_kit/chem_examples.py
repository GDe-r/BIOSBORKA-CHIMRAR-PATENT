"""Химические примеры: docx-синтезы -> перенумерованные EXAMPLES для заявки.

Что делает:
  * читает docx синтеза одного соединения (Стадия 1..N, Аналитика, Название);
  * строит карту «внутренний код -> Example N» (перенумерация с 1, как
    требует типовая записка руководителя; порядок — по коду);
  * анонимизирует внутренние коды во ВСЕХ текстах (ISM0247 -> Compound 3);
  * переводит процедуры на английский детерминированным переводчиком
    (chem_translate), непереводимое честно флагается;
  * рисует структуру каждого соединения из SDF (RDKit png).

Общие принципы (из ТЗ): ничего не выдумываем — нет стадии, значит нет;
нет названия, пишем «Compound N» (или подтягиваем из PubChem в online);
замер отсутствует -> прочерк.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

from .chem_translate import translate_line, translate_chem_name

STAGE_RE = re.compile(r"^Стадия\s+(\d+)\.?\s*(.*)$")
NAME_RE = re.compile(r"^Название:\s*(.+)$")
ANALYT_RE = re.compile(r"^Аналитика:")
CODE_LINE_RE = re.compile(r"^([A-Z]{2,6}-?\d{2,6})\s*$")


# --------------------------------------------------------------------- чтение docx

def read_paragraphs(path: str) -> list[str]:
    import docx  # python-docx
    d = docx.Document(path)
    return [p.text.strip() for p in d.paragraphs if p.text.strip()]


def parse_synthesis_docx(path: str) -> dict:
    """docx синтеза -> {code, iupac_name, stages: [{num, title, body}], analytics: [...]}."""
    paras = read_paragraphs(path)
    code = ""
    iupac = ""
    stages: list[dict] = []
    current: dict | None = None

    for line in paras:
        m_name = NAME_RE.match(line)
        if m_name and not iupac:
            iupac = m_name.group(1).strip()
            continue
        m_code = CODE_LINE_RE.match(line)
        if m_code and not code:
            code = m_code.group(1).upper()
            continue
        m = STAGE_RE.match(line)
        if m:
            num = m.group(1)
            title = m.group(2).strip()
            current = {"num": int(num), "title": title, "body": []}
            stages.append(current)
            continue
        # текст до первой «Стадии» — заголовок/шапка, пропускаем
        if current is not None:
            current["body"].append(line)

    if not code:
        stem = Path(path).stem.upper()
        m = re.match(r"([A-Z]{2,6}-?\d{2,6})", stem)
        if m:
            code = m.group(1)
    stages.sort(key=lambda s: s["num"])
    return {
        "source": os.path.basename(path),
        "code": code,
        "iupac_name": iupac,
        "stages": stages,
        "n_stages": len(stages),
    }


# --------------------------------------------------------------------- карта кодов

# «уже публичные» имена примеров (Example 7, Compound 3, Ex. 12, No. 5):
# перенумеровывать НЕ нужно — это не внутренние коды проекта
PUBLIC_NAME_RE = re.compile(r"^(?:Example|Compound|Ex\.?|No\.?)\s*(\d+)$", re.I)


def natural_key(code: str):
    """Естественная сортировка: Example 2 < Example 10 (не по алфавиту)."""
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", code)]


def build_example_map(codes: list[str], start: int = 1) -> dict[str, str]:
    """Внутренние коды -> «Example N» (порядок — естественная сортировка).

    Если имена УЖЕ публичные (Example N из исходного патента) — карта
    тождественная: сохраняем исходные номера (с пропусками, как в источнике).
    """
    codes = list(codes or [])
    if not codes:
        return {}
    if all(PUBLIC_NAME_RE.match(c) for c in codes):
        return {c: c for c in codes}
    ordered = sorted(codes, key=natural_key)
    return {code: f"Example {i}" for i, code in enumerate(ordered, start=start)}


def build_compound_map(codes: list[str], start: int = 1) -> dict[str, str]:
    """Внутренние коды -> «Compound N» (для био-таблиц, где примеры не в фокусе)."""
    codes = list(codes or [])
    if not codes:
        return {}
    if all(PUBLIC_NAME_RE.match(c) for c in codes):
        return {c: c for c in codes}
    ordered = sorted(codes, key=natural_key)
    return {code: f"Compound {i}" for i, code in enumerate(ordered, start=start)}


def code_pattern_of(codes: list[str]) -> str:
    """Общий префикс кодов (ISM) — для замены во всех текстах."""
    if not codes:
        return ""
    m = re.match(r"([A-Z]{2,6})", sorted(codes)[0])
    return m.group(1) if m else ""


def anonymize(text: str, code_map: dict[str, str]) -> tuple[str, int]:
    """Заменить внутренние коды на Example N. Возвращает (текст, число замен)."""
    n = 0
    for code, public in sorted(code_map.items(), key=lambda kv: -len(kv[0])):
        if code in text:
            n += text.count(code)
            text = re.sub(rf"\b{re.escape(code)}\b", public, text)
    return text, n


# --------------------------------------------------------------------- структуры

def draw_example_structure(smiles_or_mol, out_png: str, label: str = "",
                           width: int = 480, height: int = 360) -> str:
    """Нарисовать молекулу примера (белый фон, без рамок)."""
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D
    mol = smiles_or_mol if hasattr(smiles_or_mol, "GetNumAtoms") else Chem.MolFromSmiles(smiles_or_mol)
    if mol is None:
        return ""
    d = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = d.drawOptions()
    opts.clearBackground = True
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol, legend=label or "")
    d.FinishDrawing()
    with open(out_png, "wb") as f:
        f.write(d.GetDrawingText())  # bytes (Cairo)
    return out_png


# --------------------------------------------------------------------- пример в markdown

def example_markdown(ex_num: int, code: str, syn: dict | None, mol, out_dir: str,
                     code_map: dict[str, str], rules: dict | None = None,
                     iupac_override: str = "") -> str:
    """Один химический пример -> markdown-блок EXAMPLES.

    ex_num     — публичный номер примера (1..N после перенумерации)
    code       — внутренний код (в публичный текст не попадает)
    syn        — результат parse_synthesis_docx (может быть None)
    mol        — молекула RDKit из SDF (может быть None)
    """
    parts = [f"## Example {ex_num}"]
    parts.append("")

    # структура
    if mol is not None:
        png = os.path.join(out_dir, "figs", "examples", f"example_{ex_num:03d}.png")
        os.makedirs(os.path.dirname(png), exist_ok=True)
        try:
            draw_example_structure(mol, png, label=f"Example {ex_num}")
            parts.append(f"![Example {ex_num} structure](figs/examples/example_{ex_num:03d}.png)")
            parts.append("")
        except Exception:
            pass

    # название
    name = iupac_override or (syn or {}).get("iupac_name", "")
    if name:
        name_en = translate_chem_name(name) if re.search(r"[а-яёА-ЯЁ]", name) else name
        name_en, _ = anonymize(name_en, code_map)
        parts.append(f"**Example {ex_num}: {name_en}**")
        parts.append("")

    if not syn or not syn.get("stages"):
        parts.append(f"[No synthesis procedure was provided for this compound in the "
                     f"source materials; only the structure is disclosed.]")
        parts.append("")
        return "\n".join(parts)

    # стадии
    for st in syn["stages"]:
        title_en = translate_line(st["title"]) if st["title"] else ""
        title_en, _ = anonymize(title_en, code_map)
        if title_en:
            parts.append(f"**Step {st['num']}. {title_en.rstrip('.')}**")
        else:
            parts.append(f"**Step {st['num']}.**")
        parts.append("")
        for line in st["body"]:
            line_en = translate_line(line)
            line_en, _ = anonymize(line_en, code_map)
            if ANALYT_RE.match(line) or line.startswith("Analytical"):
                line_en = re.sub(r"^Analytical data:\s*", "Analytical data: ", line_en)
            parts.append(line_en)
            parts.append("")
    return "\n".join(parts)
