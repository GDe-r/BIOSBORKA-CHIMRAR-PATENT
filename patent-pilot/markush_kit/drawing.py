"""Отрисовка: RDKit (без лицензии) + экспорт CDXML/MOL для ChemDraw.

Все картинки пишутся в out/figs/. CDXML — экспериментальный экспорт
(ChemDraw открывает такие файлы; метки R1/B1 — как текстовые атомные лейблы).
"""

from __future__ import annotations

import math
import os
from xml.sax.saxutils import quoteattr

from rdkit import Chem
from rdkit import RDLogger
from rdkit.Geometry import Point3D

RDLogger.DisableLog("rdApp.*")

from rdkit.Chem import Draw, AllChem

# --------------------------------------------------------------------- кубан: проекция «кубом»

_CUBANE_QUERY = None
try:
    # C8H8 — восьмиатомная клетка-куб (проверка: CalcMolFormula == C8H8)
    _CUBANE_QUERY = Chem.MolFromSmiles("C12C3C4C1C1C2C3C41")
except Exception:
    _CUBANE_QUERY = None

_CUBE_VERTICES = [(x, y, z) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]


def _cube_adjacency(vertices):
    """Смежность вершин куба: ребро = различие ровно в одной координате."""
    adj = [set() for _ in vertices]
    for i, a in enumerate(vertices):
        for j in range(i + 1, len(vertices)):
            if sum(1 for u, v in zip(a, vertices[j]) if u != v) == 1:
                adj[i].add(j)
                adj[j].add(i)
    return adj


_CUBE_VADJ = _cube_adjacency(_CUBE_VERTICES)


def _embed_cube(adj_atoms: dict) -> dict | None:
    """Изоморфизм графа из 8 атомов на вершины куба.

    adj_atoms: {atom_idx: set(соседей внутри клетки)}. Возвращает
    {atom_idx: vertex_idx} или None, если граф — не куб.
    """
    atoms = sorted(adj_atoms)
    if len(atoms) != 8:
        return None
    assign: dict[int, int] = {}
    used: set[int] = set()

    def bt(k: int) -> bool:
        if k == 8:
            return True
        a = atoms[k]
        for v in range(8):
            if v in used or len(adj_atoms[a]) != len(_CUBE_VADJ[v]):
                continue
            if any(nb in assign and assign[nb] not in _CUBE_VADJ[v] for nb in adj_atoms[a]):
                continue
            assign[a] = v
            used.add(v)
            if bt(k + 1):
                return True
            del assign[a]
            used.discard(v)
        return False

    return dict(assign) if bt(0) else None


def cubeify(mol: Chem.Mol) -> bool:
    """Кубан в молекуле — рисовать настоящим кубом (как в патентах/статьях).

    RDKit по умолчанию кладёт кубан плоской «лесенкой» из четырёхугольников —
    химик такое за кубан не признаёт. Здесь 2D-координаты 8 атомов клетки
    заменяются ортогональной проекцией куба (гексагональный контур с двумя
    остриями вдоль большой диагонали), вписанной в готовую раскладку: масштаб,
    поворот и сдвиг подбираются по прежним координатам клетки, поэтому
    соседние фрагменты (линкеры, кольца, метки X/R) остаются на местах.

    Ось куба направляется вдоль пары замещённых атомов клетки (в данных —
    1,4-замещённый кубан: заместители смотрят влево/вправо). Вызывать после
    Compute2DCoords; если кубана нет — молекула не трогается.
    """
    if _CUBANE_QUERY is None or mol is None or not mol.GetNumConformers():
        return False
    try:
        match = mol.GetSubstructMatch(_CUBANE_QUERY)
    except Exception:
        return False
    if not match:
        return False
    cage = set(match)
    adj = {
        i: {nb.GetIdx() for nb in mol.GetAtomWithIdx(i).GetNeighbors() if nb.GetIdx() in cage}
        for i in cage
    }
    if any(len(v) != 3 for v in adj.values()):
        return False
    emb = _embed_cube(adj)
    if emb is None:
        return False
    conf = mol.GetConformer()
    old = {i: (conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in cage}

    # ось куба: пара атомов клетки с внешними тяжёлыми соседями (паттерн 1,4),
    # иначе — большая диагональ от первого замещённого атома клетки
    ext = [
        i for i in sorted(cage)
        if any(nb.GetIdx() not in cage and nb.GetAtomicNum() != 1
               for nb in mol.GetAtomWithIdx(i).GetNeighbors())
    ]
    if len(ext) == 2 and len(Chem.GetShortestPath(mol, ext[0], ext[1])) - 1 == 3:
        a1, a2 = ext
    else:
        a1 = ext[0] if ext else sorted(cage)[0]
        far = [i for i in cage if i != a1 and len(Chem.GetShortestPath(mol, a1, i)) - 1 == 3]
        if not far:
            return False
        a2 = max(far, key=lambda i: (old[i][0] - old[a1][0]) ** 2 + (old[i][1] - old[a1][1]) ** 2)

    # масштаб: средняя длина связи клетки в текущей раскладке
    bl = [math.dist(old[i], old[j]) for i in cage for j in adj[i] if i < j]
    l_old = (sum(bl) / len(bl)) if bl else 1.5
    if l_old < 1e-6:
        l_old = 1.5

    s3 = 1.0 / math.sqrt(3.0)
    s2 = 1.0 / math.sqrt(2.0)
    best = None  # (err, cos, sin, cx_new, cx_old, pts)
    for swap in (False, True):
        p1, p2 = (a2, a1) if swap else (a1, a2)
        # симметрия куба: вершину emb[p1] -> (1,1,1); emb[p2] автоматически -> (-1,-1,-1)
        u = _CUBE_VERTICES[emb[p1]]
        verts = {
            i: tuple(u[k] * _CUBE_VERTICES[emb[i]][k] for k in range(3))
            for i in cage
        }
        for mirror in (1.0, -1.0):
            e2x, e2y = mirror * s2, -mirror * s2  # второй базисный вектор проекции
            pts = {
                i: (s3 * (v[0] + v[1] + v[2]), e2x * v[0] + e2y * v[1])
                for i, v in verts.items()
            }
            pl = [math.dist(pts[i], pts[j]) for i in cage for j in adj[i] if i < j]
            l_cube = (sum(pl) / len(pl)) if pl else 1.5
            sc = l_old / l_cube
            pts = {i: (x * sc, y * sc) for i, (x, y) in pts.items()}
            cx_n = (sum(p[0] for p in pts.values()) / 8.0, sum(p[1] for p in pts.values()) / 8.0)
            cx_o = (sum(p[0] for p in old.values()) / 8.0, sum(p[1] for p in old.values()) / 8.0)
            for deg in range(0, 360, 2):
                t = math.radians(deg)
                c, s = math.cos(t), math.sin(t)
                err = 0.0
                for i in cage:
                    x, y = pts[i][0] - cx_n[0], pts[i][1] - cx_n[1]
                    rx, ry = x * c - y * s, x * s + y * c
                    err += (rx + cx_o[0] - old[i][0]) ** 2 + (ry + cx_o[1] - old[i][1]) ** 2
                if best is None or err < best[0]:
                    best = (err, c, s, cx_n, cx_o, dict(pts))
    if best is None:
        return False
    _, c, s, cx_n, cx_o, pts = best
    for i in cage:
        x, y = pts[i][0] - cx_n[0], pts[i][1] - cx_n[1]
        rx, ry = x * c - y * s, x * s + y * c
        conf.SetAtomPosition(i, Point3D(rx + cx_o[0], ry + cx_o[1], 0))
    return True


def _prep_2d(mol: Chem.Mol) -> Chem.Mol:
    """Копия молекулы с 2D-координатами (кубан — кубом).

    Существующие 2D-конформеры сохраняются (минимум изменений в картинках);
    если конформера нет — считаем свежие координаты.
    """
    m = Chem.Mol(mol)
    if m.GetNumConformers() == 0:
        AllChem.Compute2DCoords(m)
    cubeify(m)
    return m


# --------------------------------------------------------------------- сетки молекул


def draw_mols_grid(mols, legends, path, mols_per_row=4, sub_img_size=(320, 260), title=None):
    """Сетка молекул с подписями; mols — list[Chem.Mol]."""
    img = Draw.MolsToGridImage(
        [_prep_2d(m) for m in mols],
        legends=legends,
        molsPerRow=mols_per_row,
        subImgSize=sub_img_size,
        returnPNG=True,
    )
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as f:
        f.write(img)
    return path


def draw_fragment_cards(fragments, path, mols_per_row=5, sub_img_size=(260, 220)):
    """Карточки фрагментов: fragments = [{'smiles':..., 'legend':...}, ...]"""
    mols, legends = [], []
    for fr in fragments:
        m = Chem.MolFromSmiles(fr["smiles"])
        if m is None:
            m = Chem.MolFromSmiles(fr["smiles"], sanitize=False)
        mols.append(m)
        legends.append(fr.get("legend", ""))
    return draw_mols_grid(mols, legends, path, mols_per_row, sub_img_size)


# --------------------------------------------------------------------- ядро Маркуша

def draw_core(tmol: Chem.Mol, path_png: str, path_svg: str | None = None, size=(1000, 520), recompute_coords=True):
    """Отрисовка шаблона ядра: дамми показываются как B1/R1 (prop dummyLabel),
    X-позиции — как метки атомов (prop atomLabel).

    recompute_coords=True — свежие 2D-координаты RDKit (просторнее для меток X/B/R);
    False — координаты исходного SDF (ближе к ChemDraw-раскладке).
    """
    os.makedirs(os.path.dirname(path_png), exist_ok=True)
    m = Chem.Mol(tmol)
    if recompute_coords:
        m.RemoveAllConformers()
        AllChem.Compute2DCoords(m)
    cubeify(m)  # кубан — кубом, не плоской «лесенкой»
    # PNG
    img = Draw.MolToImage(m, size=size, kekulize=True)
    img.save(path_png)
    # SVG
    if path_svg:
        drawer = Draw.MolDraw2DSVG(size[0], size[1])
        opts = drawer.drawOptions()
        opts.additionalAtomLabelPadding = 0.15
        opts.bondLineWidth = 2
        Draw.PrepareAndDrawMolecule(drawer, m)
        drawer.FinishDrawing()
        with open(path_svg, "w") as f:
            f.write(drawer.GetDrawingText())
    return path_png


# --------------------------------------------------------------------- цепочка формул

def _font(size: int):
    from PIL import ImageFont

    for name in ("DejaVuSans-Bold.ttf", "DejaVuSans.ttf", "Arial Bold.ttf", "Arial.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except Exception:
            continue
    return ImageFont.load_default()


def draw_formula(tmol: Chem.Mol, path_png: str, size=(1150, 560)):
    """Формула Маркуша крупно (для вставки в Summary/docx)."""
    return draw_core(tmol, path_png, size=size)


# --------------------------------------------------------------------- патентный стиль

def _patent_font(size: int, bold=False, serif=False):
    from PIL import ImageFont

    names = []
    if bold:
        names.append("DejaVuSans-Bold.ttf")
    if serif:
        names += ["DejaVuSerif.ttf", "DejaVuSerif-Italic.ttf"]
    names.append("DejaVuSans.ttf")
    for n in names:
        try:
            return ImageFont.truetype(n, size)
        except Exception:
            continue
    return ImageFont.load_default()


def _draw_module_label(d, cx: float, top: float, letter: str, base=31, small=20,
                       fill="#111111"):
    """(R^B)n под кружком-модулем: R с надстрочной буквой, n — подстрочное.

    Возвращает (ширина, y_верха, y_низа) для белой подложки.
    """
    f_big = _patent_font(base)
    f_small = _patent_font(small)
    sup_dy = -int(base * 0.38)
    sub_dy = int(base * 0.16)
    parts = [
        ("(", f_big, 0), ("R", f_big, 0), (letter, f_small, sup_dy),
        (")", f_big, 0), ("n", f_small, sub_dy),
    ]
    widths = [d.textlength(t, font=f) for t, f, _ in parts]
    total = sum(widths)
    x = cx - total / 2
    for (t, f, dy), w in zip(parts, widths):
        d.text((x, top + dy), t, fill=fill, font=f)
        x += w
    return total, top + sup_dy - 2, top + sub_dy + small + 2


def draw_patent_formula(tmol: Chem.Mol, path_png: str, caption: str | None = None,
                        modules: dict | None = None, size=(1500, 660),
                        bond_width=2.4):
    """Формула в стиле патента (WO 2023/083285):

    * только чёрный цвет (useBWAtomPalette);
    * слоты-модули (B1...) рисуются УСЛОВНОЙ ФИГУРОЙ — кружок с буквой внутри
      и подписью (R^B)n: «структура — модуль — структура»;
    * подпись «Formula (…)» под схемой — как в фигурах патента.

    modules = {метка дамби: буква}, например {"B1": "B"}.
    """
    import io

    from PIL import Image, ImageDraw

    modules = modules or {}
    m = Chem.Mol(tmol)
    m.RemoveAllConformers()
    AllChem.Compute2DCoords(m)
    cubeify(m)  # кубан в (Ib)/(IIb)-цепочке — настоящим кубом

    # модульные дамми: буква запоминается, метка гасится (кружок нарисуем сами)
    mod_atoms = {}
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0 and a.HasProp("dummyLabel"):
            lb = a.GetProp("dummyLabel")
            if lb in modules:
                mod_atoms[a.GetIdx()] = modules[lb]
                a.SetProp("dummyLabel", " ")

    # патентный приём: отодвинуть модуль от соседей — длинные связи к кружку,
    # вокруг условной фигуры появляется воздух (метки соседей не задеваются)
    if mod_atoms and m.GetNumConformers():
        conf = m.GetConformer()
        for idx in mod_atoms:
            nbs = [n.GetIdx() for n in m.GetAtomWithIdx(idx).GetNeighbors()]
            if not nbs:
                continue
            px = [conf.GetAtomPosition(i) for i in nbs]
            cx = sum(p.x for p in px) / len(px)
            cy = sum(p.y for p in px) / len(px)
            p0 = conf.GetAtomPosition(idx)
            dx, dy = p0.x - cx, p0.y - cy
            norm = math.hypot(dx, dy)
            if norm < 1e-6:
                continue
            push = 0.6  # доля текущего расстояния — насколько отодвинуть
            conf.SetAtomPosition(idx, Point3D(cx + dx * (1 + push),
                                              cy + dy * (1 + push), 0))

    drawer = Draw.MolDraw2DCairo(size[0], size[1])
    opts = drawer.drawOptions()
    try:
        opts.useBWAtomPalette()
    except Exception:
        pass
    opts.bondLineWidth = bond_width
    opts.additionalAtomLabelPadding = 0.12
    drawer.DrawMolecule(m)

    # геометрия (в пикселях канвы): центр каждого модуля + средняя длина связи
    pts = {}
    for idx in mod_atoms:
        p = drawer.GetDrawCoords(idx)
        pts[idx] = (p.x, p.y)
    bond_px = []
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in mod_atoms or j in mod_atoms:
            continue
        p1, p2 = drawer.GetDrawCoords(i), drawer.GetDrawCoords(j)
        bond_px.append(math.dist((p1.x, p1.y), (p2.x, p2.y)))
    avg_bond = (sum(bond_px) / len(bond_px)) if bond_px else 40.0

    drawer.FinishDrawing()
    img = Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")

    # канва с запасом: место под (R^B)n и под подпись Formula (…)
    caption_h = 78 if caption else 12
    label_h = 96 if mod_atoms else 8
    canvas = Image.new("RGB", (img.width, img.height + caption_h + label_h), "#ffffff")
    canvas.paste(img, (0, 0))
    d = ImageDraw.Draw(canvas)

    for idx, letter in mod_atoms.items():
        cx, cy = pts[idx]
        r = max(0.55 * avg_bond, 16.0)
        # условная фигура: белый круг с контуром (связи внутри гасятся заливкой)
        d.ellipse([cx - r, cy - r, cx + r, cy + r], fill="#ffffff", outline="#111111", width=3)
        f = _patent_font(int(r * 1.2), bold=True)
        bbox = d.textbbox((0, 0), letter, font=f)
        tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
        d.text((cx - tw / 2 - bbox[0], cy - th / 2 - bbox[1]), letter, fill="#111111", font=f)
        # (R^B)n под кружком: сначала белая подложка (не выше края кружка), затем текст
        probe_top = cy + r + 14
        lw, y_top, y_bot = _draw_module_label(d, cx, probe_top, letter)
        pad = 6
        rect_top = max(y_top, cy + r + 4)
        d.rectangle([cx - lw / 2 - pad, rect_top, cx + lw / 2 + pad, y_bot], fill="#ffffff")
        _draw_module_label(d, cx, probe_top, letter)

    if caption:
        f = _patent_font(34, serif=True)
        bbox = d.textbbox((0, 0), caption, font=f)
        tw = bbox[2] - bbox[0]
        d.text(((canvas.width - tw) / 2, img.height + label_h + 16), caption,
               fill="#111111", font=f)

    os.makedirs(os.path.dirname(path_png) or ".", exist_ok=True)
    canvas.save(path_png)
    return path_png


def draw_formula_chain(images: list, labels: list | None, path_png: str, per_row=2,
                       cell_w=860, caption_h=64, pad=24, bg="#ffffff"):
    """Общая PNG со всей цепочкой формул.

    images — пути к PNG формул; labels — подписи над ячейками (если None,
    подписи не рисуются: они уже впечатаны в сами PNG патентного стиля).
    """
    from PIL import Image, ImageDraw

    cells = []
    for i, p in enumerate(images):
        im = Image.open(p).convert("RGB")
        scale = cell_w / im.width
        im = im.resize((cell_w, max(1, int(im.height * scale))), Image.LANCZOS)
        cells.append((im, (labels[i] if labels else None)))

    rows = (len(cells) + per_row - 1) // per_row
    row_heights = []
    for r in range(rows):
        row = cells[r * per_row:(r + 1) * per_row]
        row_heights.append(max(im.height for im, _ in row) + (caption_h if labels else 0))

    W = per_row * cell_w + (per_row + 1) * pad
    H = sum(row_heights) + (rows + 1) * pad
    canvas = Image.new("RGB", (W, H), bg)
    draw = ImageDraw.Draw(canvas)
    font = _font(30)

    y = pad
    for r in range(rows):
        row = cells[r * per_row:(r + 1) * per_row]
        for c, (im, lbl) in enumerate(row):
            x = pad + c * (cell_w + pad)
            if lbl:
                bbox = draw.textbbox((0, 0), lbl, font=font)
                tw = bbox[2] - bbox[0]
                draw.text((x + (cell_w - tw) // 2, y + 8), lbl, fill="#111111", font=font)
            canvas.paste(im, (x, y + (caption_h if labels else 0)))
        y += row_heights[r] + pad

    os.makedirs(os.path.dirname(path_png) or ".", exist_ok=True)
    canvas.save(path_png)
    return path_png


# --------------------------------------------------------------------- CDXML (ChemDraw)

_CDXML_HEADER = """<?xml version="1.0" encoding="UTF-8"?>
<CDXML CreationProgram="markush_kit" Name="{name}" BondLength="{bl}" >
<page>
"""


def export_cdxml(mol: Chem.Mol, path: str, name: str = "Markush"):
    """Экспорт молекулы в CDXML (ChemDraw XML). Атомы-дамми с prop dummyLabel
    пишутся как текстовые лейблы (R1, B1...). Ароматика кекулизуется.

    Экспериментально: ChemDraw открывает файл, но сложные лейблы могут
    потребовать правки вручную.
    """
    m = Chem.Mol(mol)
    try:
        Chem.Kekulize(m, clearAromaticFlags=True)
    except Exception:
        pass
    if not m.GetNumConformers():
        AllChem.Compute2DCoords(m)
    cubeify(m)
    conf = m.GetConformer()

    # масштаб: средняя длина связи -> 1.0 (внутренние единицы CDXML)
    bl = []
    for b in m.GetBonds():
        p1, p2 = conf.GetAtomPosition(b.GetBeginAtomIdx()), conf.GetAtomPosition(b.GetEndAtomIdx())
        bl.append(math.dist((p1.x, p1.y), (p2.x, p2.y)))
    scale = 1.0 / (sum(bl) / len(bl)) if bl else 1.0

    lines = [_CDXML_HEADER.format(name=name, bl="1.0")]
    frag_id = 100
    atom_ids = {}
    lines.append(f'  <fragment id="{frag_id}">')
    nid = frag_id + 1
    for i, atom in enumerate(m.GetAtoms()):
        atom_ids[i] = nid
        p = conf.GetAtomPosition(i)
        x, y = p.x * scale, -p.y * scale  # y в CDXML растёт вверх
        if atom.GetAtomicNum() == 0:
            label = atom.GetProp("dummyLabel") if atom.HasProp("dummyLabel") else "R"
            lines.append(
                f'    <n id="{nid}" p="{x:.4f} {y:.4f}">'
                f'<t><s>{label}</s></t></n>'
            )
        else:
            z = atom.GetAtomicNum()
            lines.append(f'    <n id="{nid}" p="{x:.4f} {y:.4f}" Z="{z}"/>')
        nid += 1
    for b in m.GetBonds():
        order = int(b.GetBondTypeAsDouble() + 0.01) if b.GetBondTypeAsDouble() in (1.0, 2.0, 3.0) else 1
        lines.append(
            f'    <b id="{nid}" B="{atom_ids[b.GetBeginAtomIdx()]}" E="{atom_ids[b.GetEndAtomIdx()]}" Order="{order}"/>'
        )
        nid += 1
    lines.append("  </fragment>")
    lines.append("</page>")
    lines.append("</CDXML>")
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    return path


def export_molfile(mol: Chem.Mol, path: str):
    """MOL-файл (V2000) — ChemDraw тоже открывает."""
    m = Chem.Mol(mol)
    if not m.GetNumConformers():
        AllChem.Compute2DCoords(m)
    cubeify(m)
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    Chem.MolToMolFile(m, path, includeStereo=True, kekulize=True)
    return path


# --------------------------------------------------------------------- подсветка вариантов

def draw_highlighted_members(mols, core_smarts, legends, path, mols_per_row=4, sub_img_size=(320, 260)):
    """Молекулы с подсвеченным ядром (match по SMARTS)."""
    q = Chem.MolFromSmarts(core_smarts)
    highlights = []
    mols2 = []
    for m, leg in zip(mols, legends):
        if m is None:
            continue
        match = m.GetSubstructMatches(q)
        highlights.append(list(match[0]) if match else [])
        mols2.append(_prep_2d(m))  # 2D + кубан-куб; индексы атомов не меняются
    img = Draw.MolsToGridImage(
        mols2,
        legends=legends[: len(mols2)],
        highlightAtomLists=highlights,
        molsPerRow=mols_per_row,
        subImgSize=sub_img_size,
        returnPNG=True,
    )
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as f:
        f.write(img)
    return path


def smiles_png(smiles: str, path: str, size=(300, 250)):
    """Быстрый PNG одного фрагмента по SMILES (для словаря синонимов)."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        m = Chem.MolFromSmiles(smiles, sanitize=False)
    if m is None:
        return None
    if m.GetNumConformers() == 0:
        AllChem.Compute2DCoords(m)
    cubeify(m)
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    Draw.MolToImage(m, size=size).save(path)
    return path
