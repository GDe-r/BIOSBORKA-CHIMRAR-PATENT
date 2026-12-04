"""Статический дашборд (результат команды): один самодостаточный index.html.

Воспроизводит разделы интерактивного дашборда пилота, но без сервера:
  * все данные читаются из результатов конвейера (out-каталог);
  * все картинки (формулы, структуры, сетки) вшиты base64-data-URI;
  * весь HTML рендерится на стороне Python, JS — только фильтры/переключатели;
  * работает офлайн: открой dashboard/index.html в любом браузере (file://).

Разделы: Конвейер -> Формулы -> A. Маркуш -> B. Словарь -> B2. Проверка ->
C. SUMMARY (подставленный текст / черновик с токенами) -> D. Ссылки -> Артефакты.
"""

from __future__ import annotations

import base64
import datetime
import html
import json
import os
import re

from .summary_gen import TOKEN_RE


# ----------------------------------------------------------------- утилиты

def _esc(s) -> str:
    return html.escape(str(s if s is not None else ""))


def _load_json(path: str):
    if not os.path.exists(path):
        return None
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return None


def _read_text(path: str) -> str:
    try:
        with open(path, encoding="utf-8") as f:
            return f.read()
    except Exception:
        return ""


def _b64_image(path: str) -> str:
    """PNG/SVG -> data-URI (пустая строка, если файла нет)."""
    if not path or not os.path.exists(path):
        return ""
    ext = os.path.splitext(path)[1].lower()
    mime = {"png": "image/png", "svg": "image/svg+xml", "jpg": "image/jpeg",
            "jpeg": "image/jpeg"}.get(ext.lstrip("."), "application/octet-stream")
    with open(path, "rb") as f:
        return f"data:{mime};base64,{base64.b64encode(f.read()).decode('ascii')}"


def _fmt_size(n_bytes: int) -> str:
    if n_bytes >= 1024 * 1024:
        return f"{n_bytes / 1024 / 1024:.1f} МБ"
    if n_bytes >= 1024:
        return f"{n_bytes / 1024:.0f} КБ"
    return f"{n_bytes} Б"


def _img_tag(uri: str, cls: str = "", alt: str = "structure") -> str:
    if not uri:
        return '<div class="noimg">нет изображения</div>'
    cls_attr = f' class="{cls}"' if cls else ""
    return f'<img{cls_attr} src="{uri}" alt="{_esc(alt)}" loading="lazy">'


KIND_LABELS = {
    "substituent": "заместитель", "module": "модуль", "linker": "линкер",
    "compound": "соединение", "atom_value": "переменная", "core": "ядро",
    "alt_core": "альт. ядро", "formula": "формула",
}
KIND_COLORS = {
    "substituent": "#78716c", "module": "#059669", "linker": "#d97706",
    "compound": "#7c3aed", "atom_value": "#0284c7", "core": "#57534e",
    "alt_core": "#e11d48", "formula": "#ea580c",
}
ROLE_LABELS = {
    "genus": "широкий genus", "second_edition": "вторая редакция",
    "subgenus": "subgenus", "separate_genus": "отдельный genus",
    "narrow": "узкая формула", "narrower": "fallback-позиция",
}


# ----------------------------------------------------------------- markdown -> HTML (SUMMARY)

def _inline_html(text: str, reg, images: dict, draft: bool) -> str:
    """Инлайн-разметка + токены {{ID:field}}."""
    out = []
    pos = 0
    for m in TOKEN_RE.finditer(text):
        if m.start() > pos:
            out.append(_md_inline(text[pos:m.start()]))
        tok = m.group(0)
        eid, field = tok[2:-2].split(":", 1)
        if draft:
            out.append(f'<span class="tok" title="{_esc(tok)}">{_esc(tok)}</span>')
        else:
            e = reg.get_by_id(eid) if reg else None
            if e is None:
                out.append(f'<span class="tok tok-bad">{_esc(tok)}</span>')
            elif field == "image":
                uri = images.get(e.get("png", ""), "")
                out.append(_img_tag(uri, cls="formula-img", alt=e.get("label", "formula")))
            else:
                from .registry import TOKEN_FIELD_MAP

                real = TOKEN_FIELD_MAP.get(field, field)
                val = e.get(real, "")
                out.append(f'<span class="resolved" title="{_esc(tok)}">{_esc(val)}</span>')
        pos = m.end()
    if pos < len(text):
        out.append(_md_inline(text[pos:]))
    return "".join(out)


def _md_inline(text: str) -> str:
    """**bold**, *italic*, `code`."""
    text = _esc(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<!\w)\*([^*\n]+)\*(?!\w)", r"<em>\1</em>", text)
    text = re.sub(r"`([^`]+)`", r"<code>\1</code>", text)
    return text


def render_summary_html(md: str, reg, images: dict, draft: bool) -> str:
    """SUMMARY (markdown с токенами) -> HTML. draft=True — токены подсвечены,
    draft=False — значения подставлены, формулы — картинками."""
    lines = md.split("\n")
    out = []
    i = 0
    para_buf: list[str] = []

    def flush():
        nonlocal para_buf
        if para_buf:
            body = "<br>".join(_inline_html(l, reg, images, draft) for l in para_buf)
            out.append(f"<p>{body}</p>")
            para_buf = []

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        # маркдаун-таблица
        if stripped.startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s:-]+\|", lines[i + 1].strip()):
            flush()
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                row = lines[i].strip()
                if not re.match(r"^\|[\s:-]+\|", row):
                    cells = [c.strip() for c in row.strip("|").split("|")]
                    rows.append(cells)
                i += 1
            if rows:
                thead = "".join(f"<th>{_md_inline(c)}</th>" for c in rows[0])
                trs = [f"<tr>{thead}</tr>"]
                for r in rows[1:]:
                    trs.append("<tr>" + "".join(f"<td>{_md_inline(c)}</td>" for c in r) + "</tr>")
                out.append('<div class="tbl-wrap"><table class="md-table">' + "".join(trs) + "</table></div>")
            continue

        if not stripped:
            flush()
            i += 1
            continue

        # заголовок
        if stripped.startswith("#"):
            flush()
            level = min(len(stripped) - len(stripped.lstrip("#")), 4)
            out.append(f"<h{level + 2}>{_md_inline(stripped.lstrip('# ').strip())}</h{level + 2}>")
            i += 1
            continue

        # строка-картинка (одна на строке)
        if re.fullmatch(r"(\{\{[A-Za-z|:-]+\}\}|!\[[^\]]*\]\([^)]+\))", stripped):
            flush()
            out.append(f'<div class="formula-block">{_inline_html(stripped, reg, images, draft)}</div>')
            i += 1
            continue

        # wherein-строка (с отступом)
        if line.startswith("         ") or (line.startswith("   ") and not line.startswith("          ") and re.match(r"^\s+(each|the atom|provided|or R|p is|Y\d)", line)):
            flush()
            indent_cls = "wherein" if line.startswith("         ") else "wherein2"
            out.append(f'<p class="{indent_cls}">{_inline_html(line.strip(), reg, images, draft)}</p>')
            i += 1
            continue

        # маркер абзаца [0001]
        para_buf.append(line)
        i += 1

    flush()
    return "\n".join(out)


# ----------------------------------------------------------------- секции

def _section_hero(meta: dict, mk: dict, reg_entries: list, verif: dict, report: dict, formulas: dict) -> str:
    n_mols = meta.get("n_molecules") or (mk or {}).get("n_molecules") or "?"
    n_frag = len([e for e in reg_entries if e.get("kind") in ("substituent", "module", "linker", "alt_core")])
    n_formulas = len((formulas or {}).get("formulas", []))
    s = (verif or {}).get("summary", {})
    n_tokens = sum(v.get("total", 0) for v in (report or {}).get("token_usage", {}).values())

    steps = [
        ("A", "Маркуш + иерархия формул", f"{(mk or {}).get('n_columns', '?')} колонок хребта, {n_formulas} формул"),
        ("B", "Словарь синонимов", f"{len(reg_entries)} записей реестра"),
        ("B2", "Проверка фрагментов", f"{s.get('ok', 0)}/{s.get('total', 0)} ok, починено {s.get('repaired', 0)}"),
        ("C", "SUMMARY", f"{n_tokens} подстановок токенов"),
        ("D", "Word с динамическими ссылками", "REF-поля на закладки Annex"),
    ]
    steps_html = "".join(
        f'<div class="step"><span class="step-badge">{k}</span>'
        f'<div><div class="step-name">{_esc(name)}</div><div class="step-sub">{_esc(sub)}</div></div></div>'
        for k, name, sub in steps
    )

    stats = [
        ("Молекул во входном SDF", n_mols, "#059669"),
        ("Фрагментов в реестре", n_frag, "#0284c7"),
        ("Формул в лестнице", n_formulas, "#d97706"),
        ("Токенов в SUMMARY", n_tokens, "#7c3aed"),
    ]
    stats_html = "".join(
        f'<div class="stat-card"><div class="stat-num" style="color:{color}">{_esc(v)}</div>'
        f'<div class="stat-label">{_esc(label)}</div></div>'
        for label, v, color in stats
    )
    return f"""
<section id="pipeline" class="section">
  <h2>Конвейер</h2>
  <div class="stats-grid">{stats_html}</div>
  <div class="card"><div class="steps">{steps_html}</div></div>
</section>"""


def _section_formulas(out_dir: str, formulas: dict, images: dict) -> str:
    chain_uri = images.get("figs/formula_chain.png", "")
    cards = []
    for fr in (formulas or {}).get("formulas", []):
        uri = images.get(fr.get("image", "")) or images.get(os.path.join("figs", "formulas", f"{fr['id']}.png"), "")
        role = ROLE_LABELS.get(fr.get("role", ""), fr.get("role", ""))
        variables = ", ".join(fr.get("variables", [])) or "—"
        cards.append(
            f'<div class="card formula-card">{_img_tag(uri, cls="formula-img", alt=fr.get("label", ""))}'
            f'<div class="formula-meta"><div class="formula-label">{_esc(fr.get("label", ""))}</div>'
            f'<div class="muted">{_esc(role)} · {_esc(len(fr.get("mols", [])))} молекул</div>'
            f'<div class="muted small">переменные: {_esc(variables)}</div></div></div>'
        )
    chain = (
        f'<div class="card"><div class="card-title">Вся цепочка формул</div>{_img_tag(chain_uri, cls="wide-img", alt="formula chain")}</div>'
        if chain_uri else ""
    )
    return f"""
<section id="formulas" class="section">
  <h2>Формулы (I)–(IIa-1)</h2>
  <p class="muted">Иерархия построена по данным (профиль {(_esc((formulas or {}).get("profile", {}).get("id", "?")))}): широкая
  Formula (I) -> вторая редакция -> subgenus (Ia)-(Ic) -> отдельный genus (II′) -> узкие (IIa), (IIa-1), (IIb), (IIb-1).</p>
  {chain}
  <div class="formula-grid">{''.join(cards)}</div>
</section>"""


def _section_markush(mk: dict, images: dict) -> str:
    if not mk:
        return '<section id="markush" class="section"><h2>A. Маркуш</h2><p class="muted">markush.json не найден.</p></section>'
    core_uri = images.get("figs/core_markush.png", "")
    grid_uri = images.get("figs/molecules_grid.png", "")

    var_rows = []
    kind_names = {"X": "атом кольца", "R": "заместитель", "B": "слот модуля", "Rb": "слот модуля", "Y": "атом ядра"}
    for kind in ("X", "R", "B", "Rb", "Y"):
        for label, vd in ((mk.get("variables") or {}).get(kind) or {}).items():
            if not vd:
                continue
            if kind in ("X", "R"):
                vals = " or ".join(f"{k} ({len(v)})" for k, v in (vd.get("values") or {}).items())
            else:
                vals = " | ".join(f"{v['smiles'][:44]} ({len(v.get('mols', []))})" for v in (vd.get("values") or []))
            var_rows.append(
                "<tr><td><b>" + _esc(label) + "</b></td><td>" + _esc(kind_names.get(kind, "слот модуля")) + "</td>"
                + '<td>col ' + _esc(vd.get("column", "?")) + '</td><td class="mono">' + _esc(vals) + "</td></tr>"
            )
    var_table = (
        '<div class="tbl-wrap"><table class="grid-table"><tr><th>Переменная</th><th>Тип</th><th>Колонка</th><th>Значения (по данным)</th></tr>'
        + "".join(var_rows) + "</table></div>") if var_rows else ""

    extra = []
    for key, title in (("figs/alt_cores.png", "Альтернативные ядра"),
                       ("figs/substituents.png", "Заместители (R)"),
                       ("figs/members_highlight.png", "Члены с подсветкой ядра")):
        uri = images.get(key, "")
        if uri:
            extra.append(f'<div class="card"><div class="card-title">{_esc(title)}</div>{_img_tag(uri, cls="wide-img", alt=title)}</div>')

    slot_cards = []
    for rel, uri in images.items():
        m = re.match(r"^figs/slot_([A-Za-z0-9]+)\.png$", rel)
        if m:
            slot_cards.append(f'<div class="card formula-card">{_img_tag(uri, cls="formula-img", alt="slot")}'
                              f'<div class="formula-meta"><div class="formula-label">Слот {_esc(m.group(1))}</div></div></div>')
    slot_html = f'<div class="formula-grid">{"".join(slot_cards)}</div>' if slot_cards else ""

    return f"""
<section id="markush" class="section">
  <h2>A. Маркуш</h2>
  <p class="muted">Ядро Formula (I) с метками X# —{_esc(mk.get("representative", {}).get("label", ""))} как представитель;
  якорная колонка {_esc(mk.get("anchor_column", "?"))} из {_esc(mk.get("n_columns", "?"))}.</p>
  <div class="two-col">
    <div class="card"><div class="card-title">Ядро Маркуша (Formula I)</div>{_img_tag(core_uri, cls="wide-img", alt="markush core")}</div>
    <div class="card"><div class="card-title">Молекулы входного SDF</div>{_img_tag(grid_uri, cls="wide-img", alt="molecules grid")}</div>
  </div>
  <div class="card"><div class="card-title">Переменные</div>{var_table}</div>
  {slot_html}
  {''.join(extra)}
</section>"""


def _section_registry(reg_entries: list, images: dict) -> str:
    if not reg_entries:
        return '<section id="registry" class="section"><h2>B. Словарь синонимов</h2><p class="muted">registry.json не найден.</p></section>'
    kinds_present = []
    for k in ("substituent", "module", "linker", "alt_core", "atom_value", "compound", "formula", "core"):
        if any(e.get("kind") == k for e in reg_entries):
            kinds_present.append(k)
    chips = '<button class="chip chip-active" data-kind="all">все</button>' + "".join(
        f'<button class="chip" data-kind="{k}">{_esc(KIND_LABELS.get(k, k))} ({sum(1 for e in reg_entries if e.get("kind") == k)})</button>'
        for k in kinds_present
    )
    rows = []
    for e in reg_entries:
        syn = "; ".join((e.get("synonyms") or [])[:3])
        uri = images.get(e.get("png", ""), "")
        color = KIND_COLORS.get(e.get("kind", ""), "#57534e")
        rows.append(
            f'<tr data-kind="{_esc(e.get("kind", ""))}" data-search="{_esc((e.get("id", "") + " " + e.get("name_en", "") + " " + e.get("label", "") + " " + (e.get("smiles") or "") + " " + syn).lower())}">'
            f'<td class="mono"><b>{_esc(e.get("id", ""))}</b></td>'
            f'<td><span class="badge" style="background:{color}1a;color:{color}">{_esc(KIND_LABELS.get(e.get("kind", ""), e.get("kind", "")))}</span></td>'
            f'<td>{_esc(e.get("label", "") or "—")}</td>'
            f'<td class="term"><b>{_esc(e.get("name_en", "") or "—")}</b>'
            + (f'<div class="muted small">{_esc(e.get("formula_text", ""))}</div>' if e.get("formula_text") else "")
            + (f'<div class="muted small" title="{_esc(syn)}">{_esc(syn[:90])}{"…" if len(syn) > 90 else ""}</div>' if syn else "")
            + "</td>"
            f'<td>{_img_tag(uri, cls="thumb", alt=e.get("id", ""))}</td>'
            f'<td class="mono small">{_esc((e.get("smiles") or "")[:40])}</td>'
            f'<td>{_esc(e.get("name_source", ""))}</td>'
            f'<td>{_esc(len(e.get("mols", []) or []))}</td>'
            "</tr>"
        )
    return f"""
<section id="registry" class="section">
  <h2>B. Словарь синонимов</h2>
  <p class="muted">Реестр терминов — единый источник правды: имена из встроенного словаря -> PubChem -> NCI Cactus -> формула.
  Ручные правки (registry.json, поле manual) переживают регенерацию.</p>
  <div class="chips">{chips}</div>
  <input id="reg-search" class="input" type="search" placeholder="Поиск: ID, имя, SMILES, синоним…">
  <div class="tbl-wrap reg-scroll">
    <table class="grid-table" id="reg-table">
      <tr><th>ID</th><th>Тип</th><th>Переменная</th><th>Термин</th><th>Структура</th><th>SMILES</th><th>Источник имени</th><th>Молекул</th></tr>
      {''.join(rows)}
    </table>
  </div>
  <p class="muted small" id="reg-count"></p>
</section>"""


def _section_verification(verif: dict) -> str:
    if not verif:
        return '<section id="verification" class="section"><h2>B2. Проверка фрагментов</h2><p class="muted">fragment_verification.json не найден — шаг B2 не выполнялся.</p></section>'
    s = verif.get("summary", {})
    chips = "".join(
        f'<div class="stat-card"><div class="stat-num" style="color:{color}">{_esc(s.get(k, 0))}</div><div class="stat-label">{label}</div></div>'
        for k, label, color in (("total", "фрагментов", "#57534e"), ("ok", "найдены в SDF", "#059669"),
                                ("repaired", "починено автоисправлением", "#d97706"), ("failed", "не удалось", "#e11d48"))
    )
    rows = []
    for r in verif.get("fragments", []):
        status = r.get("status", "")
        color = {"ok": "#059669", "repaired": "#d97706", "failed": "#e11d48"}.get(status, "#57534e")
        repair = r.get("repair") or {}
        rep_txt = f"источник {_esc(repair.get('source_mol', ''))}, имя: {_esc(repair.get('name_source', ''))}" if repair else ""
        rows.append(
            f'<tr><td class="mono"><b>{_esc(r.get("id", ""))}</b></td>'
            f'<td>{_esc(r.get("name", ""))}</td>'
            f'<td><span class="badge" style="background:{color}1a;color:{color}">{_esc(status)}</span></td>'
            f'<td class="mono">{_esc(r.get("matched", ""))}/{_esc(r.get("n_mols", ""))}</td>'
            f'<td class="small">{rep_txt}</td></tr>'
        )
    selftest = verif.get("selftest")
    st_html = ""
    if selftest:
        ok = selftest.get("ok")
        st_html = (f'<div class="card"><div class="card-title">Selftest контура правки: '
                   f'<span class="badge" style="background:{"#059669" if ok else "#e11d48"}1a;color:{"#059669" if ok else "#e11d48"}">{"OK" if ok else "FAIL"}</span></div>'
                   f'<p class="muted small">сломан {_esc(selftest.get("corrupted_to", ""))} -> починен в {_esc(selftest.get("repaired_to", ""))} '
                   f'(источник {_esc(selftest.get("source_mol", ""))})</p></div>')
    return f"""
<section id="verification" class="section">
  <h2>B2. Проверка фрагментов</h2>
  <p class="muted">Каждый фрагмент реестра ищется substructure-поиском в молекулах SDF-источника.
  Не нашёлся -> автоправка: молекула-источник растаскивается классической декомпозицией RDKit
  (BRICS/Murcko/spine), ответственность локализуется, SMILES и имя берутся заново (PubChem/Cactus).
  Подробности — в <code>fragment_check.log</code>.</p>
  <div class="stats-grid">{chips}</div>
  {st_html}
  <div class="tbl-wrap reg-scroll">
    <table class="grid-table">
      <tr><th>ID</th><th>Термин</th><th>Статус</th><th>Найдено/молекул</th><th>Правка</th></tr>
      {''.join(rows)}
    </table>
  </div>
</section>"""


def _section_summary(md: str, reg, images: dict) -> str:
    filled = render_summary_html(md, reg, images, draft=False)
    draft = render_summary_html(md, reg, images, draft=True)
    return f"""
<section id="summary" class="section">
  <h2>C. SUMMARY</h2>
  <div class="chips">
    <button class="chip chip-active" id="btn-filled">Подставленный текст</button>
    <button class="chip" id="btn-draft">Черновик с токенами {{{{ID:field}}}}</button>
  </div>
  <div class="card summary-card" id="view-filled">{filled}</div>
  <div class="card summary-card" id="view-draft" style="display:none">{draft}</div>
</section>"""




def _section_patent_docs(out_dir: str, reg, images: dict) -> str:
    """Секции патента: SUMMARY, DETAILED DESCRIPTION, EXAMPLES, CLAIMS."""
    import re as _re
    docs = []
    for md_file, anchor, title, descr in (
        ("summary_section.md", "summary", "SUMMARY", "Формулы картинками + wherein-определения переменных"),
        ("detailed_description.md", "desc", "DETAILED DESCRIPTION", "Определения терминов, композиция, методы лечения, методы тестов"),
        ("examples.md", "examples", "EXAMPLES", "Химические примеры (перенумерованы, коды скрыты) + биология + PK"),
        ("claims.md", "claims", "CLAIMS", "Пункты притязаний с evidence-ссылками и валидацией"),
    ):
        p = os.path.join(out_dir, md_file)
        if not os.path.exists(p):
            continue
        text = _read_text(p)
        n_paras = len(_re.findall(r"^\[\d{4}\]", text, flags=_re.M))
        n_ex = len(_re.findall(r"^## Example", text, flags=_re.M))
        n_claims = len(_re.findall(r"^\d+\. ", text, flags=_re.M))
        stats = []
        if n_paras: stats.append(f"{n_paras} абзацев")
        if n_ex: stats.append(f"{n_ex} примеров")
        if n_claims: stats.append(f"{n_claims} пунктов")
        docx = {
            "summary_section.md": "patent_summary.docx",
            "detailed_description.md": "patent_detailed_description.docx",
            "examples.md": "patent_examples.docx",
            "claims.md": "patent_claims.docx",
        }[md_file]
        docs.append(f"""
  <div class="link-card">
    <div class="formula-label">{_esc(title)}</div>
    <div class="muted small">{_esc(descr)}</div>
    <div class="muted small">{_esc(' · '.join(stats)) if stats else ''} → {_esc(docx)}</div>
  </div>""")
        # счётчик непереведённой кириллицы в примерах (честность перевода)
        if md_file == "examples.md":
            cyr = len(_re.findall(r"[а-яё]{3,}", text))
            docs.append(f'<div class="link-card"><div class="formula-label">Перевод RU→EN</div>'
                        f'<div class="muted small">Детерминированный переводчик: непереведённых '
                        f'русских слов в EXAMPLES — {cyr} (видны эксперту; LLM-режим переводит их сам).</div></div>')
    if not docs:
        return ""
    return f"""
<section id="patentdocs" class="section">
  <h2>Секции патента (4 документа)</h2>
  <div class="formula-grid">{''.join(docs)}</div>
</section>"""

def _section_links(docx_check: dict, meta: dict) -> str:
    chk = docx_check or {}
    files = []
    for key, title, desc in (
        ("docx_clean", "patent_summary.docx", "SUMMARY без приложений: термины — обычный текст, формулы — картинки. Основной документ."),
        ("docx_linked", "patent_summary_linked.docx", "Пилот динамических ссылок: термины — REF-поля на закладки Annex A/B; правка ячейки + Ctrl+A → F9 обновляет все упоминания."),
        ("registry_docx", "fragment_registry.docx", "Реестр фрагментов отдельным документом (словарь + переменные + соединения + формулы)."),
    ):
        if meta.get(key):
            files.append(f'<div class="link-card"><div class="formula-label">{_esc(title)}</div><div class="muted small">{_esc(desc)}</div></div>')
    stats = "".join(
        f'<div class="stat-card"><div class="stat-num">{_esc(chk.get(k, "—"))}</div><div class="stat-label">{label}</div></div>'
        for k, label in (("n_bookmarks", "закладок"), ("n_refs", "REF-полей"))
    )
    broken = chk.get("broken_refs") or []
    broken_html = (f'<div class="card"><div class="card-title" style="color:#e11d48">Битые ссылки: {len(broken)}</div>'
                   f'<p class="muted small">{_esc(", ".join(broken[:8]))}</p></div>') if broken else ""
    return f"""
<section id="links" class="section">
  <h2>D. Ссылки и документы</h2>
  <div class="stats-grid">{stats}</div>
  {broken_html}
  <div class="formula-grid">{''.join(files)}</div>
  <div class="card"><div class="card-title">Как обновить термины в linked-версии</div>
    <p class="muted small">1) Откройте patent_summary_linked.docx в Word. 2) Измените ячейку в Annex A (например, имя термина).
    3) Ctrl+A (выделить всё) → F9 (обновить поля) — все упоминания в тексте обновятся.
    Без Word: <code>python run.py --edit "F-0001.name_en=fluoromethyl"</code> (правка пишется в реестр и переживает регенерацию).</p></div>
</section>"""


ARTIFACT_DESCR = {
    "patent_summary.docx": "SUMMARY — основной документ (формулы картинками, термины текстом)",
    "patent_summary_linked.docx": "SUMMARY с динамическими REF-ссылками + Annex A/B",
    "fragment_registry.docx": "Реестр фрагментов — отдельный документ",
    "terms_registry.csv": "Реестр терминов — CSV",
    "llm_context.txt": "Контекст для LLM из записки биолога",
    "fragment_check.log": "Лог проверки фрагментов (шаг B2)",
    "run.log": "Полный лог запуска конвейера",
    "markush.json": "Полная модель Маркуша",
    "formulas.json": "Иерархия формул (I)–(IIa-1)",
    "registry.json": "Реестр терминов (JSON — источник правды)",
    "summary_section.md": "SUMMARY с плейсхолдерами {{ID:field}}",
    "summary_section_filled.md": "SUMMARY — предпросмотр с подставленными значениями",
    "summary_report.json": "Отчёт валидации + карта токенов",
    "summary_config.json": "Настройки SUMMARY (мишень, заболевания, био-контекст)",
    "fragment_verification.json": "Отчёт проверки фрагментов",
    "patent_comparison.md": "Сравнение структуры с патентом-образцом",
    "name_cache.json": "Кэш онлайн-имён (PubChem/Cactus)",
}


def _section_artifacts(out_dir: str) -> str:
    rows = []

    def walk(rel_dir: str):
        base = os.path.join(out_dir, rel_dir) if rel_dir else out_dir
        try:
            names = sorted(os.listdir(base))
        except Exception:
            return
        for name in names:
            rel = f"{rel_dir}/{name}" if rel_dir else name
            full = os.path.join(base, name)
            if os.path.isdir(full):
                if name in ("dashboard",):
                    continue
                walk(rel)
            else:
                size = os.path.getsize(full)
                descr = ARTIFACT_DESCR.get(name, "")
                if not descr and rel_dir == "figs":
                    descr = "схема (PNG)" if name.endswith(".png") else "для ChemDraw (CDXML/MOL)"
                elif not descr and rel_dir.startswith("tables"):
                    descr = "таблица CSV"
                elif not descr and rel_dir.startswith("figs/"):
                    descr = "схема формулы/структуры"
                rows.append(f'<tr><td class="mono">{_esc(rel)}</td><td>{_esc(_fmt_size(size))}</td><td class="muted">{_esc(descr)}</td></tr>')

    walk("")
    return f"""
<section id="artifacts" class="section">
  <h2>Артефакты</h2>
  <p class="muted">Все файлы лежат рядом с этим дашбордом, в каталоге результатов конвейера.</p>
  <div class="tbl-wrap reg-scroll">
    <table class="grid-table"><tr><th>Файл</th><th>Размер</th><th>Что это</th></tr>{''.join(rows)}</table>
  </div>
</section>"""


# ----------------------------------------------------------------- сборка

CSS = """
:root { --fg:#1c1917; --muted:#78716c; --border:#e7e5e4; --bg:#fafaf9; --card:#ffffff; --accent:#059669; }
* { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body { margin:0; font-family: -apple-system, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
  color:var(--fg); background:var(--bg); line-height:1.55; }
.page { min-height:100vh; display:flex; flex-direction:column; }
header { position:sticky; top:0; z-index:20; background:rgba(255,255,255,.95); backdrop-filter:blur(6px);
  border-bottom:1px solid var(--border); }
.hwrap { max-width:1200px; margin:0 auto; padding:14px 20px; display:flex; flex-wrap:wrap; gap:12px; align-items:center; justify-content:space-between; }
.logo { display:flex; align-items:center; gap:10px; }
.logo-ic { width:38px; height:38px; border-radius:10px; background:var(--accent); color:#fff; display:flex; align-items:center; justify-content:center; font-size:19px; }
h1 { font-size:20px; margin:0; }
nav ul { list-style:none; display:flex; flex-wrap:wrap; gap:2px; margin:0; padding:0; }
nav a { text-decoration:none; color:var(--muted); font-size:13.5px; padding:6px 10px; border-radius:8px; }
nav a:hover { background:#f5f5f4; color:var(--fg); }
main { max-width:1200px; margin:0 auto; padding:26px 20px 40px; width:100%; flex:1; }
footer { margin-top:auto; border-top:1px solid var(--border); background:#f5f5f4; }
.fwrap { max-width:1200px; margin:0 auto; padding:16px 20px; color:var(--muted); font-size:12.5px; }
.section { margin: 34px 0; }
h2 { font-size:21px; margin: 0 0 8px; }
.muted { color: var(--muted); }
.small { font-size: 12.5px; }
.mono { font-family: ui-monospace, "SF Mono", Menlo, Consolas, monospace; font-size: 12.5px; }
.card { background:var(--card); border:1px solid var(--border); border-radius:14px; padding:16px; margin:12px 0; }
.card-title { font-weight:600; margin-bottom:8px; }
.stats-grid { display:grid; gap:12px; grid-template-columns:repeat(auto-fit,minmax(180px,1fr)); margin:14px 0; }
.stat-card { background:var(--card); border:1px solid var(--border); border-radius:14px; padding:14px 16px; }
.stat-num { font-size:26px; font-weight:700; }
.stat-label { color:var(--muted); font-size:12.5px; }
.steps { display:grid; gap:10px; grid-template-columns:repeat(auto-fit,minmax(280px,1fr)); }
.step { display:flex; gap:10px; align-items:flex-start; padding:8px 10px; border-radius:10px; background:#fafaf9; }
.step-badge { min-width:34px; height:34px; border-radius:9px; background:var(--accent); color:#fff; font-weight:700;
  display:flex; align-items:center; justify-content:center; }
.step-name { font-weight:600; font-size:14px; }
.step-sub { color:var(--muted); font-size:12.5px; }
.formula-grid { display:grid; gap:14px; grid-template-columns:repeat(auto-fill,minmax(300px,1fr)); margin:14px 0; }
.formula-card { display:flex; flex-direction:column; gap:8px; }
.formula-card img { width:100%; height:auto; border-radius:8px; }
.formula-label { font-weight:700; }
.formula-meta .muted { font-size:12.5px; }
.two-col { display:grid; gap:14px; grid-template-columns:repeat(auto-fit,minmax(320px,1fr)); }
.wide-img { width:100%; height:auto; }
.formula-img { max-width:100%; height:auto; }
.chips { display:flex; flex-wrap:wrap; gap:8px; margin:10px 0; }
.chip { border:1px solid var(--border); background:var(--card); color:var(--muted); border-radius:999px;
  padding:6px 14px; font-size:13px; cursor:pointer; }
.chip:hover { border-color:var(--accent); color:var(--fg); }
.chip-active { background:var(--accent); border-color:var(--accent); color:#fff; }
.input { border:1px solid var(--border); border-radius:10px; padding:9px 12px; font-size:14px; width:100%; max-width:420px; margin-bottom:10px; }
.tbl-wrap { overflow-x:auto; }
.reg-scroll { max-height:520px; overflow-y:auto; border:1px solid var(--border); border-radius:12px; background:var(--card); }
.reg-scroll::-webkit-scrollbar { width:8px; height:8px; }
.reg-scroll::-webkit-scrollbar-thumb { background:#d6d3d1; border-radius:4px; }
.reg-scroll::-webkit-scrollbar-track { background:#fafaf9; }
table { border-collapse:collapse; width:100%; font-size:13.5px; }
th { position:sticky; top:0; background:#fafaf9; text-align:left; padding:9px 10px; border-bottom:1px solid var(--border); font-size:12.5px; }
td { padding:7px 10px; border-bottom:1px solid #f0efee; vertical-align:top; }
tr:hover td { background:#fafaf9; }
.badge { display:inline-block; padding:2px 9px; border-radius:999px; font-size:11.5px; font-weight:600; }
.thumb { width:86px; height:70px; object-fit:contain; background:#fafaf9; border-radius:6px; }
.term b { font-size: 13.5px; }
.summary-card { font-size:14.5px; }
.summary-card h2, .summary-card h3, .summary-card h4, .summary-card h5 { margin:18px 0 6px; }
.summary-card p { margin:8px 0; }
.summary-card .wherein { padding-left:22px; color:#44403c; }
.summary-card .wherein2 { padding-left:10px; }
.formula-block { text-align:center; margin:14px 0; }
.formula-block img { max-width:min(560px,100%); }
.tok { background:#fef3c7; border:1px dashed #d97706; border-radius:5px; padding:0 3px; font-family:ui-monospace,Menlo,Consolas,monospace; font-size:12px; color:#92400e; }
.tok-bad { background:#fee2e2; border-color:#e11d48; color:#b91c1c; }
.resolved { border-bottom:1px dotted #a8a29e; }
.md-table { font-size:12.5px; }
.noimg { display:flex; align-items:center; justify-content:center; width:86px; height:70px; background:#f5f5f4;
  border-radius:6px; color:#a8a29e; font-size:10.5px; }
.link-card { background:var(--card); border:1px solid var(--border); border-radius:12px; padding:12px 14px; }
code { background:#f5f5f4; border-radius:5px; padding:1px 5px; font-size:12.5px; }
@media (max-width: 720px) { nav { display:none; } }
"""


JS = """
(function () {
  // --- фильтры словаря ---
  var chips = document.querySelectorAll('#registry .chip[data-kind]');
  var rows = document.querySelectorAll('#reg-table tr[data-kind]');
  var search = document.getElementById('reg-search');
  var count = document.getElementById('reg-count');
  var kind = 'all';
  function apply() {
    var q = (search && search.value || '').toLowerCase().trim();
    var shown = 0;
    rows.forEach(function (r) {
      var okKind = kind === 'all' || r.dataset.kind === kind;
      var okText = !q || (r.dataset.search || '').indexOf(q) >= 0;
      var vis = okKind && okText;
      r.style.display = vis ? '' : 'none';
      if (vis) shown++;
    });
    if (count) count.textContent = 'показано ' + shown + ' из ' + rows.length + ' записей';
  }
  chips.forEach(function (c) {
    c.addEventListener('click', function () {
      chips.forEach(function (x) { x.classList.remove('chip-active'); });
      c.classList.add('chip-active');
      kind = c.dataset.kind;
      apply();
    });
  });
  if (search) search.addEventListener('input', apply);
  apply();

  // --- переключатель SUMMARY ---
  var bF = document.getElementById('btn-filled');
  var bD = document.getElementById('btn-draft');
  var vF = document.getElementById('view-filled');
  var vD = document.getElementById('view-draft');
  function swap(showFilled) {
    if (!vF || !vD) return;
    vF.style.display = showFilled ? '' : 'none';
    vD.style.display = showFilled ? 'none' : '';
    bF.classList.toggle('chip-active', showFilled);
    bD.classList.toggle('chip-active', !showFilled);
  }
  if (bF) bF.addEventListener('click', function () { swap(true); });
  if (bD) bD.addEventListener('click', function () { swap(false); });
})();
"""


def build_dashboard(out_dir: str, dest: str | None = None, meta: dict | None = None) -> str:
    """Собрать статический дашборд по результатам конвейера.

    out_dir — каталог результатов (markush.json, registry.json, figs/, ...);
    meta   — {sdf, notes, n_molecules, llm, generated, docx_check, docx_clean,
              docx_linked, registry_docx}.
    """
    meta = dict(meta or {})
    out_dir = os.path.abspath(out_dir)
    dest = dest or os.path.join(out_dir, "dashboard", "index.html")
    os.makedirs(os.path.dirname(dest), exist_ok=True)

    mk = _load_json(os.path.join(out_dir, "markush.json")) or {}
    reg_data = _load_json(os.path.join(out_dir, "registry.json")) or {}
    formulas = _load_json(os.path.join(out_dir, "formulas.json")) or {}
    verif = _load_json(os.path.join(out_dir, "fragment_verification.json"))
    report = _load_json(os.path.join(out_dir, "summary_report.json")) or {}
    md = _read_text(os.path.join(out_dir, "summary_section.md"))

    # --- реестр как объект (для подстановки токенов) ---
    from .registry import TerminologyRegistry

    reg = TerminologyRegistry(os.path.join(out_dir, "registry.json"))
    reg_entries = reg_data.get("entries", reg.entries)

    # --- картинки: всё, что рисовал конвейер ---
    images: dict[str, str] = {}
    for root, _dirs, files in os.walk(os.path.join(out_dir, "figs")):
        for name in files:
            if name.endswith((".png", ".svg")):
                full = os.path.join(root, name)
                rel = os.path.relpath(full, out_dir).replace(os.sep, "/")
                images[rel] = _b64_image(full)

    if not meta.get("generated"):
        meta["generated"] = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    if not meta.get("n_molecules") and mk:
        meta["n_molecules"] = len(mk.get("molecules", []))

    nav = [("pipeline", "Конвейер"), ("formulas", "Формулы (I)–(IIa-1)"), ("markush", "A. Маркуш"),
           ("registry", "B. Словарь"), ("verification", "B2. Проверка"), ("summary", "C. SUMMARY"),
           ("patentdocs", "4 секции"), ("links", "D. Ссылки"), ("artifacts", "Артефакты")]
    nav_html = "".join(f'<li><a href="#{i}">{_esc(t)}</a></li>' for i, t in nav)

    bio_line = f" · записка: {_esc(os.path.basename(meta['notes']))}" if meta.get("notes") else ""
    llm_line = f" · LLM: {_esc(meta['llm'])}" if meta.get("llm") else ""

    page = f"""<!DOCTYPE html>
<html lang="ru">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Patent Pilot — дашборд конвейера</title>
<style>{CSS}</style>
</head>
<body>
<div class="page">
<header>
  <div class="hwrap">
    <div class="logo">
      <div class="logo-ic">⚗</div>
      <div>
        <h1>Patent Pilot</h1>
        <div class="muted small">SDF → Маркуш → Словарь → SUMMARY → Word · {_esc(meta.get('n_molecules', '?'))} молекул{bio_line}{llm_line}</div>
      </div>
    </div>
    <nav><ul>{nav_html}</ul></nav>
  </div>
</header>
<main>
{_section_hero(meta, mk, reg_entries, verif, report, formulas)}
{_section_formulas(out_dir, formulas, images)}
{_section_markush(mk, images)}
{_section_registry(reg_entries, images)}
{_section_verification(verif)}
{_section_summary(md, reg, images)}
{_section_patent_docs(out_dir, reg, images)}
{_section_links(meta.get("docx_check") or {}, meta)}
{_section_artifacts(out_dir)}
</main>
<footer><div class="fwrap">Patent Pilot — воспроизводимый конвейер (RDKit · PubChem/Cactus · Ollama/OpenAI · python-docx).
Собрано {_esc(meta.get('generated', ''))} · статический дашборд: работает офлайн, все картинки вшиты.</div></footer>
</div>
<script>{JS}</script>
</body>
</html>"""

    with open(dest, "w", encoding="utf-8") as f:
        f.write(page)
    return dest
