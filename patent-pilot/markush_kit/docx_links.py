"""Word-документ с «живыми» ссылками (шаг D): закладки + REF-поля.

Как это работает:
  * Table A (Fragment Dictionary) содержит ячейки с ЗАКЛАДКАМИ (bookmark) на каждое
    имя/формулу термина — это источник правды внутри документа;
  * каждое упоминание термина в тексте Summary — поле { REF bookmark \\h },
    отображающее текущее значение;
  * правка значения в таблице (или в registry.json + перегенерация) -> все ссылки
    обновляются: в Word — Ctrl+A, затем F9 (или правый клик -> Update Field);
    автообновление перед печатью: File -> Options -> Display -> Update fields
    before printing.

python-docx создаёт поля через прямой OXML (fldSimple + bookmarkStart/End).
"""

from __future__ import annotations

import os
import re

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt

from .summary_gen import TOKEN_RE

BOOKMARK_RE = re.compile(r"^[A-Za-z0-9_]+$")


def _bm_name(eid: str, field: str) -> str:
    """Имя закладки: F0001_name (Word не любит дефисы в именах закладок? — любит, но
    для совместимости заменяем дефис на подчёркивание)."""
    return f"{eid.replace('-', '_')}_{field}"


def add_bookmarked_run(paragraph, name: str, text: str, bm_id: int, bold=False):
    """Рун с текстом, обёрнутый закладкой."""
    start = parse_xml(f'<w:bookmarkStart {nsdecls("w")} w:id="{bm_id}" w:name="{name}"/>')
    run = paragraph.add_run(text)
    if bold:
        run.bold = True
    end = parse_xml(f'<w:bookmarkEnd {nsdecls("w")} w:id="{bm_id}"/>')
    run._r.addprevious(start)
    run._r.addnext(end)
    return run


def add_ref_field(paragraph, bookmark: str, text: str):
    """Поле REF на закладку; text — текущее (кэшированное) значение."""
    from xml.sax.saxutils import escape

    fld = parse_xml(
        f'<w:fldSimple {nsdecls("w")} w:instr=" REF {bookmark} \\h ">'
        f'<w:r><w:t xml:space="preserve">{escape(text)}</w:t></w:r></w:fldSimple>'
    )
    paragraph._p.append(fld)


def add_token_run(paragraph, token: str, reg, bold=False, base_dir=".", plain=False):
    """Токен {{id:field}} -> REF-поле (или картинка для :image).

    plain=True — «чистый» режим: значение обычным текстом, без REF-полей
    (для саммари без словаря внутри — реестр идёт отдельным документом).
    """
    eid, field = token[2:-2].split(":", 1)
    e = reg.get_by_id(eid)
    if e is None:
        paragraph.add_run(token)
        return
    if field == "image":
        png = e.get("png", "")
        for cand in (png, os.path.join(base_dir, png)):
            if png and os.path.exists(cand):
                paragraph.add_run().add_picture(cand, width=Inches(5.2))
                return
        return
    from .registry import TOKEN_FIELD_MAP

    real = TOKEN_FIELD_MAP.get(field, field)
    value = str(e.get(real, token))
    if plain:
        run = paragraph.add_run(value)
        if bold:
            run.bold = True
        return
    add_ref_field(paragraph, _bm_name(eid, field), value)
    if bold:
        # fldSimple нельзя сделать bold целиком легко — оставляем обычным
        pass


BOLD_MD_RE = re.compile(r"\*\*(.+?)\*\*")


def add_text_with_tokens(paragraph, text: str, reg, base_dir=".", plain=False):
    """Обычный текст с инлайн-токенами и **жирным** markdown."""
    pos = 0
    for m in TOKEN_RE.finditer(text):
        if m.start() > pos:
            _add_md_bold(paragraph, text[pos:m.start()])
        add_token_run(paragraph, m.group(0), reg, base_dir=base_dir, plain=plain)
        pos = m.end()
    if pos < len(text):
        _add_md_bold(paragraph, text[pos:])


def _add_md_bold(paragraph, chunk: str):
    """Кусок текста с возможным **жирным**: звёздочки -> bold-раны."""
    pos = 0
    for m in BOLD_MD_RE.finditer(chunk):
        if m.start() > pos:
            paragraph.add_run(chunk[pos:m.start()])
        r = paragraph.add_run(m.group(1))
        r.bold = True
        pos = m.end()
    if pos < len(chunk):
        paragraph.add_run(chunk[pos:])


# --------------------------------------------------------------------- сборка документа

def build_docx(reg, md: str, out_path: str, title: str = "SUMMARY",
               note: str | None = None, base_dir: str = ".",
               annex_a: bool = True, annex_b: bool = True, ref_fields: bool = True):
    """Собирает .docx: текст Summary (формулы-картинки + REF-поля) + Annex A со
    словарём фрагментов (закладки — источник правды) + Annex B (переменные).

    md — текст с токенами (out/summary_section.md). Markdown-таблицы Annex A/B
    заменяются нативными таблицами Word с картинками и закладками.

    annex_a/annex_b=False — без приложений (реестр — отдельным документом,
    см. build_registry_docx); ref_fields=False — «чистый» режим: токены
    заменяются обычным текстом без REF-полей (саммари без словаря внутри).
    """
    doc = Document()
    style = doc.styles["Normal"]
    style.font.size = Pt(10.5)
    plain = not ref_fields

    # --- какие (eid, field) нужны тексту ---
    used: dict[tuple[str, str], int] = {}
    for m in TOKEN_RE.finditer(md):
        eid, field = m.group(0)[2:-2].split(":", 1)
        if field == "image":
            continue
        used[(eid, field)] = used.get((eid, field), 0) + 1

    # --- заголовок ---
    h = doc.add_heading(title, level=0)
    h.alignment = WD_ALIGN_PARAGRAPH.CENTER

    if note:
        p = doc.add_paragraph()
        r = p.add_run(note)
        r.italic = True
        r.font.size = Pt(9)

    bm_id = 100  # w:id закладок

    doc.add_page_break()

    # --- текст Summary ---
    lines = md.split("\n")
    i = 0
    in_annex_table = False
    while i < len(lines):
        line = lines[i].rstrip()
        # markdown-таблицы Annex A/B пропускаем (заменяя нативными ниже)
        if line.startswith("Annex A.") or line.startswith("Annex B.") or line.startswith("Table A."):
            in_annex_table = True
            i += 1
            continue
        if in_annex_table:
            if line.startswith("|"):
                i += 1
                continue
            if not line.strip():
                in_annex_table = False
            i += 1
            continue

        if line.startswith("|"):
            # markdown-таблица -> таблица Word
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                row = lines[i].strip()
                if not re.match(r"^\|[\s:-]+\|", row):  # пропускаем разделитель
                    tbl_lines.append([c.strip() for c in row.strip("|").split("|")])
                i += 1
            if tbl_lines:
                t = doc.add_table(rows=0, cols=len(tbl_lines[0]))
                t.style = "Table Grid"
                for ri, row in enumerate(tbl_lines):
                    cells = t.add_row().cells
                    for ci, cell in enumerate(row[: len(cells)]):
                        if ri == 0:
                            add_text_with_tokens(cells[ci].paragraphs[0], cell, reg, base_dir=base_dir, plain=plain)
                            for r_ in cells[ci].paragraphs[0].runs:
                                r_.bold = True
                        else:
                            add_text_with_tokens(cells[ci].paragraphs[0], cell, reg, base_dir=base_dir, plain=plain)
            continue

        if not line.strip():
            i += 1
            continue
        # заголовок-дубликат (уже добавлен как heading документа)
        if line.strip().upper() == title.upper():
            i += 1
            continue
        # подпись формулы: «Formula (I)», «Formula (II′) (second aspect)»...
        if re.match(r"^Formula \(.+\)", line.strip()) and TOKEN_RE.search(line) is None:
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.add_run(line.strip()).bold = True
            i += 1
            continue
        if line.startswith("#"):
            doc.add_heading(line.lstrip("# ").strip(), level=2)
            i += 1
            continue

        # строка-картинка формулы -> центрированный параграф с изображением
        stripped = line.strip()
        only_image = re.fullmatch(r"(\{\{[A-Z]+-\d+:image\}\}|!\[[^\]]*\]\([^)]+\))", stripped)
        p = doc.add_paragraph()
        if only_image:
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        # markdown-картинка ![alt](path) -> вставляем само изображение
        m_img = re.fullmatch(r"!\[([^\]]*)\]\(([^)]+)\)", stripped)
        if m_img and not plain:
            img_path = m_img.group(2)
            added = False
            for cand in (img_path, os.path.join(base_dir, img_path)):
                if os.path.exists(cand):
                    try:
                        p.add_run().add_picture(cand, width=Inches(4.6))
                        added = True
                        break
                    except Exception:
                        pass
            if added:
                i += 1
                continue
            # файла нет — оставляем подпись как текст (видно эксперту)
        # выравнивание отступов wherein-списка
        if line.startswith("         "):
            p.paragraph_format.left_indent = Inches(0.4)
            line = line.strip()
        add_text_with_tokens(p, line, reg, base_dir=base_dir, plain=plain)
        i += 1

    # ================================================= Annex A: словарь фрагментов
    covered = set()
    if annex_a:
        doc.add_page_break()
        doc.add_heading("Annex A. Fragment Dictionary", level=2)
        p = doc.add_paragraph()
        r = p.add_run("Источник терминов (drafting annex). Правка ячейки здесь + Ctrl+A → F9 "
                      "обновляет все ссылки в документе.")
        r.italic = True
        r.font.size = Pt(9)

        kinds = ("substituent", "linker", "module", "alt_core")
        rows = [e for e in reg.entries if e["kind"] in kinds]
        table = doc.add_table(rows=1, cols=5)
        table.style = "Table Grid"
        hdr = table.rows[0].cells
        for i_, htxt in enumerate(["ID", "Variable", "Term (bookmarked)", "Formula (bookmarked)", "Structure"]):
            hdr[i_].paragraphs[0].add_run(htxt).bold = True

        for e in rows:
            cells = table.add_row().cells
            cells[0].paragraphs[0].add_run(e["id"])
            cells[1].paragraphs[0].add_run(e.get("label", "") or "—")
            bm_id += 1
            add_bookmarked_run(cells[2].paragraphs[0], _bm_name(e["id"], "name"), e.get("name_en", ""), bm_id)
            bm_id += 1
            add_bookmarked_run(cells[3].paragraphs[0], _bm_name(e["id"], "formula_text"), e.get("formula_text", ""), bm_id)
            covered |= {(e["id"], "name"), (e["id"], "formula_text")}
            png = e.get("png", "")
            if png and os.path.exists(os.path.join(base_dir, png)):
                cells[4].paragraphs[0].add_run().add_picture(os.path.join(base_dir, png), width=Inches(1.0))

    # ================================================= Annex B: переменные/соединения/формулы
    if annex_b:
        annex = [(eid, field) for (eid, field) in sorted(used) if (eid, field) not in covered]
        if annex:
            doc.add_heading("Annex B. Term Registry (bookmarks)", level=2)
            p = doc.add_paragraph()
            r = p.add_run("Закладки переменных и соединений; правится так же (ячейка + F9).")
            r.italic = True
            r.font.size = Pt(9)
            t2 = doc.add_table(rows=1, cols=4)
            t2.style = "Table Grid"
            for i_, htxt in enumerate(["ID", "Variable", "Field", "Value (bookmarked)"]):
                t2.rows[0].cells[i_].paragraphs[0].add_run(htxt).bold = True
            from .registry import TOKEN_FIELD_MAP

            for eid, field in annex:
                e = reg.get_by_id(eid)
                if e is None:
                    continue
                real = TOKEN_FIELD_MAP.get(field, field)
                value = str(e.get(real, ""))
                if len(value) > 180:
                    value = value[:177] + "..."
                cells = t2.add_row().cells
                cells[0].paragraphs[0].add_run(eid)
                cells[1].paragraphs[0].add_run(e.get("label", "") or "—")
                cells[2].paragraphs[0].add_run(field)
                bm_id += 1
                add_bookmarked_run(cells[3].paragraphs[0], _bm_name(eid, field), value, bm_id)

    doc.save(out_path)
    return out_path


# --------------------------------------------------------------- отдельный реестр фрагментов

def build_registry_docx(reg, out_path: str, base_dir: str = ".", meta: dict | None = None):
    """Отдельный документ «Реестр фрагментов» (fragment_registry.docx).

    То же содержимое, что Annex A/B динамического саммари, но самостоятельным
    документом: словарь фрагментов (с картинками и закладками), переменные,
    соединения, формулы. Закладки в ячейках — те же имена, что в linked-версии
    саммари, поэтому документ можно использовать как справочник при драфтинге.
    """
    doc = Document()
    style = doc.styles["Normal"]
    style.font.size = Pt(10)

    h = doc.add_heading("Fragment Registry", level=0)
    h.alignment = WD_ALIGN_PARAGRAPH.CENTER

    m = meta or {}
    p = doc.add_paragraph()
    bits = []
    if m.get("sdf"):
        bits.append(f"источник: {m['sdf']}")
    if m.get("generated"):
        bits.append(f"собрано: {m['generated']}")
    bits.append(f"записей: {len(reg.entries)}")
    r = p.add_run("Реестр фрагментов и терминов — " + "; ".join(bits) + ".")
    r.italic = True
    r.font.size = Pt(9)

    bm_id = 5000  # w:id закладок (отдельный диапазон от Annex A/B саммари)

    # --- 1. словарь фрагментов ---
    doc.add_heading("1. Fragment Dictionary", level=2)
    kinds = ("substituent", "linker", "module", "alt_core")
    rows = [e for e in reg.entries if e["kind"] in kinds]
    table = doc.add_table(rows=1, cols=6)
    table.style = "Table Grid"
    for i_, htxt in enumerate(["ID", "Variable", "Term (bookmarked)", "Formula", "Synonyms", "Structure"]):
        table.rows[0].cells[i_].paragraphs[0].add_run(htxt).bold = True
    for e in rows:
        cells = table.add_row().cells
        cells[0].paragraphs[0].add_run(e["id"])
        cells[1].paragraphs[0].add_run(e.get("label", "") or "—")
        bm_id += 1
        add_bookmarked_run(cells[2].paragraphs[0], _bm_name(e["id"], "name"), e.get("name_en", ""), bm_id)
        bm_id += 1
        add_bookmarked_run(cells[3].paragraphs[0], _bm_name(e["id"], "formula_text"), e.get("formula_text", ""), bm_id)
        syn = "; ".join((e.get("synonyms") or [])[:4])
        cells[4].paragraphs[0].add_run((syn[:160] + "…") if len(syn) > 160 else syn)
        png = e.get("png", "")
        if png and os.path.exists(os.path.join(base_dir, png)):
            cells[5].paragraphs[0].add_run().add_picture(os.path.join(base_dir, png), width=Inches(1.0))

    # --- 2. переменные (X/R/B/Rb/Y + патентные R8/R9) ---
    doc.add_page_break()
    doc.add_heading("2. Variables", level=2)
    t2 = doc.add_table(rows=1, cols=4)
    t2.style = "Table Grid"
    for i_, htxt in enumerate(["ID", "Variable", "Values", "Definition"]):
        t2.rows[0].cells[i_].paragraphs[0].add_run(htxt).bold = True
    for e in reg.entries:
        if e["kind"] != "atom_value":
            continue
        cells = t2.add_row().cells
        cells[0].paragraphs[0].add_run(e["id"])
        cells[1].paragraphs[0].add_run(e.get("label", "") or "—")
        vals = e.get("values_text") or ", ".join(e.get("values") or []) or "—"
        cells[2].paragraphs[0].add_run(str(vals))
        d = str(e.get("definition") or "")
        cells[3].paragraphs[0].add_run((d[:300] + "…") if len(d) > 300 else d)

    # --- 3. соединения (входные молекулы) ---
    doc.add_heading("3. Compounds", level=2)
    t3 = doc.add_table(rows=1, cols=4)
    t3.style = "Table Grid"
    for i_, htxt in enumerate(["ID", "Label", "Name / IUPAC", "SMILES"]):
        t3.rows[0].cells[i_].paragraphs[0].add_run(htxt).bold = True
    for e in reg.entries:
        if e["kind"] != "compound":
            continue
        cells = t3.add_row().cells
        cells[0].paragraphs[0].add_run(e["id"])
        cells[1].paragraphs[0].add_run(e.get("label", ""))
        name = e.get("name_en", "") or ""
        iupac = e.get("iupac", "") or ""
        txt = name if not iupac else (f"{name}\n({iupac})" if name != iupac else iupac)
        cells[2].paragraphs[0].add_run(txt[:400])
        smi = e.get("smiles", "")
        cells[3].paragraphs[0].add_run((smi[:120] + "…") if len(smi) > 120 else smi)

    # --- 4. формулы ---
    doc.add_heading("4. Formulae", level=2)
    t4 = doc.add_table(rows=1, cols=4)
    t4.style = "Table Grid"
    for i_, htxt in enumerate(["ID", "Formula", "Role", "Molecules"]):
        t4.rows[0].cells[i_].paragraphs[0].add_run(htxt).bold = True
    for e in reg.entries:
        if e["kind"] != "formula":
            continue
        cells = t4.add_row().cells
        cells[0].paragraphs[0].add_run(e["id"])
        cells[1].paragraphs[0].add_run(e.get("label", ""))
        cells[2].paragraphs[0].add_run(e.get("roles", [""])[0] if e.get("roles") else "")
        cells[3].paragraphs[0].add_run(str(len(e.get("mols", []))))

    doc.save(out_path)
    return out_path


# --------------------------------------------------------------------- проверка целостности

def check_docx(path: str, reg) -> dict:
    """Проверка: все REF-поля указывают на существующие закладки."""
    import zipfile

    from lxml import etree

    with zipfile.ZipFile(path) as z:
        xml = z.read("word/document.xml")
    root = etree.fromstring(xml)
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    bookmarks = {b.get(f"{{{ns['w']}}}name") for b in root.iter(f"{{{ns['w']}}}bookmarkStart")}
    refs = []
    for fld in root.iter(f"{{{ns['w']}}}fldSimple"):
        instr = fld.get(f"{{{ns['w']}}}instr") or ""
        m = re.search(r"REF\s+(\S+)", instr)
        if m:
            refs.append(m.group(1))
    broken = [r for r in refs if r not in bookmarks]
    return {"n_bookmarks": len(bookmarks), "n_refs": len(refs), "broken_refs": sorted(set(broken)),
            "ok": not broken}
