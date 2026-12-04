"""Сборка Маркуша из декомпозиций молекул.

Пайплайн (шаг A):
  1. Граф модулей каждой молекулы (кольцевые системы + линкеры + pendant-группы).
  2. «Хребет» (spine) — самый длинный путь по модулям.
  3. Выравнивание хребтов всех молекул (Needleman–Wunsch по топологическим ключам).
  4. Колонки хребта -> константы / слоты-переменные:
       * колонка с несколькими топологическими семействами (кроме якорной) -> слот B# (внутренняя)
         или Rb# (листовая); значения = точные члены (например, фенилен | пиридин | кубан);
       * якорная колонка (самый крупный модуль) -> ядро с X-переменными (замены атомов в кольце);
       * внутри одного семейства различия атомов -> X# («X1 is N or CH»);
       * pendant-группы в данной позиции -> R# (Me | Et | iPr ...);
  5. Консенсус-представитель -> шаблон ядра (дамми B#/R# на местах слотов, метки X# на атомах).
"""

from __future__ import annotations

import os

from collections import defaultdict, Counter
from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Geometry import Point3D

from .modules import Fragment, MolDecomposition, _clear_atom_query_props, family_key, generic_topology

SPINE_MAP_PREV = 901  # map-номер дамми «к предыдущей колонке хребта»
SPINE_MAP_NEXT = 902  # map-номер дамми «к следующей колонке хребта»


# --------------------------------------------------------------------- граф модулей

def module_graph(d: MolDecomposition):
    """Рёбра между кольцевыми модулями и pendant-группы.

    edges: [(fragA, fragB, {'direct': bool, 'linker': frag_id|None, 'cutA': label, 'cutB': label})]
    pendants: {ring_frag_id: [acyclic_frag_id, ...]}
    """
    ring_ids = {f.frag_id for f in d.ring_fragments()}
    edges, pendants = [], defaultdict(list)
    for fr in d.acyclic_fragments():
        nbs = d.neighbors(fr.frag_id)
        if fr.n_attach == 1:
            pendants[nbs[0][0]].append(fr.frag_id)
        elif fr.n_attach >= 2:
            (f1, _, c1), (f2, _, c2) = nbs[0], nbs[1]
            edges.append((f1, f2, {"direct": False, "linker": fr.frag_id, "cutA": c1, "cutB": c2}))
    for c in d.cuts:
        if c.kind == "inter" and c.frag1 in ring_ids and c.frag2 in ring_ids:
            edges.append((c.frag1, c.frag2, {"direct": True, "linker": None, "cutA": c.label, "cutB": c.label}))
    return edges, pendants


def _bfs_farthest(adj, src):
    dist = {src: (0, None)}
    order, qi = [src], 0
    while qi < len(order):
        x = order[qi]
        qi += 1
        for y, info in adj[x]:
            if y not in dist:
                dist[y] = (dist[x][0] + 1, (x, info))
                order.append(y)
    far = max(dist, key=lambda k: dist[k][0])
    return far, dist


def longest_path(adj, start_node):
    """Самый длинный путь (2×BFS); (path, meta), meta[i] — ребро path[i]→path[i+1]."""
    u, _ = _bfs_farthest(adj, start_node)
    v, dist = _bfs_farthest(adj, u)
    path, meta = [v], []
    while dist[path[-1]][1] is not None:
        prev, info = dist[path[-1]][1]
        meta.append(info)
        path.append(prev)
    path.reverse()
    meta.reverse()
    return path, meta


@dataclass
class SpineNode:
    frag: Fragment
    edge_to_prev: dict | None  # ребро к предыдущему узлу хребта


def build_spine(d: MolDecomposition):
    """Хребет молекулы: самый длинный путь по кольцевым модулям."""
    edges, pendants = module_graph(d)
    adj = defaultdict(list)
    for a, b, info in edges:
        adj[a].append((b, info))
        adj[b].append((a, info))
    ring_frags = d.ring_fragments()
    if not ring_frags:
        return None, pendants
    start = max(ring_frags, key=lambda f: (len(f.orig_atoms), -f.frag_id)).frag_id
    path, meta = longest_path(adj, start)
    nodes = []
    for i, fid in enumerate(path):
        frag = next(f for f in d.fragments if f.frag_id == fid)
        nodes.append(SpineNode(frag, meta[i - 1] if i > 0 else None))
    return nodes, pendants


def edge_token(d: MolDecomposition, info: dict) -> str:
    """Код ребра: 'D' (прямая связь) или 'L:<smiles линкера>'."""
    if info["direct"]:
        return "D"
    linker = next(f for f in d.fragments if f.frag_id == info["linker"])
    return "L:" + family_key(linker.mol)


# --------------------------------------------------------------------- выравнивание хребтов

def nw_align(ref: list, seq: list, match=2, sub=0, gap=-2):
    """Needleman–Wunsch; возвращает список длины len(ref): токен seq или None (gap)."""
    n, m = len(ref), len(seq)
    F = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        F[i][0] = F[i - 1][0] + gap
    for j in range(1, m + 1):
        F[0][j] = F[0][j - 1] + gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = match if ref[i - 1] == seq[j - 1] else sub
            F[i][j] = max(F[i - 1][j - 1] + s, F[i - 1][j] + gap, F[i][j - 1] + gap)
    out = [None] * n
    i, j = n, m
    while i > 0 and j > 0:
        s = match if ref[i - 1] == seq[j - 1] else sub
        if F[i][j] == F[i - 1][j - 1] + s:
            out[i - 1] = seq[j - 1]
            i, j = i - 1, j - 1
        elif F[i][j] == F[i - 1][j] + gap:
            i -= 1
        else:
            j -= 1
    return out


# --------------------------------------------------------------------- выравнивание внутри семейства

def _spine_anchored_mol(frag: Fragment, cut_prev: int | None, cut_next: int | None) -> Chem.Mol:
    """Копия фрагмента: дамми хребта получают map 901/902,
    pendant-дамми СОХРАНЯЮТ исходные метки разрезов (нужны для слотов)."""
    m = Chem.Mol(frag.mol)
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0 and a.HasProp("molAtomMapNumber"):
            lbl = int(a.GetProp("molAtomMapNumber"))
            if cut_prev is not None and lbl == cut_prev:
                a.SetProp("molAtomMapNumber", str(SPINE_MAP_PREV))
            elif cut_next is not None and lbl == cut_next:
                a.SetProp("molAtomMapNumber", str(SPINE_MAP_NEXT))
            # остальные дамми — pendant: метку разреза оставляем как есть
    return m


def _generic_query_from(rep_mol: Chem.Mol) -> Chem.Mol:
    """Генерик-запрос по топологии представителя.

    Map-номера дамми: 901/902 (якоря хребта) сохраняются, pendant-метки чистятся
    (иначе запрос потребует совпадения номеров разрезов, которые у каждой молекулы свои).
    """
    rw = Chem.RWMol(rep_mol)
    for a in rw.GetAtoms():
        if a.GetAtomicNum() == 0:
            if a.HasProp("molAtomMapNumber") and a.GetProp("molAtomMapNumber") not in (str(SPINE_MAP_PREV), str(SPINE_MAP_NEXT)):
                a.ClearProp("molAtomMapNumber")
            continue
        a.SetAtomicNum(6)
        a.SetFormalCharge(0)
        a.SetNumExplicitHs(0)
        a.SetNoImplicit(True)
        a.SetIsAromatic(False)
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for b in rw.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
        b.SetStereo(Chem.BondStereo.STEREONONE)
    q = rw.GetMol()
    try:
        Chem.SanitizeMol(q, Chem.SanitizeFlags.SANITIZE_SYMMRINGS | Chem.SanitizeFlags.SANITIZE_ADJUSTHS)
    except Exception:
        pass
    qp = Chem.AdjustQueryParameters()
    qp.makeAtomsGeneric = True
    qp.makeBondsGeneric = True
    qp.adjustDegree = False
    qp.adjustRingCount = False
    return Chem.AdjustQueryProperties(q, qp)


def align_to_rep(rep_mol: Chem.Mol, inst_mol: Chem.Mol):
    """Выравнивание члена семейства на представителя: match[rep_idx] = inst_idx (или None).

    Выбираем матч, где максимум дамми представителя переходит в дамми экземпляра.
    """
    rep_dummy_idx = [a.GetIdx() for a in rep_mol.GetAtoms() if a.GetAtomicNum() == 0]
    q = _generic_query_from(rep_mol)
    matches = inst_mol.GetSubstructMatches(q, uniquify=False, maxMatches=500)
    if not matches:
        return None
    best, best_score = None, -1
    for mt in matches:
        score = sum(1 for qi in rep_dummy_idx if inst_mol.GetAtomWithIdx(mt[qi]).GetAtomicNum() == 0)
        if score > best_score:
            best, best_score = mt, score
        if best_score == len(rep_dummy_idx):
            break
    return best


# --------------------------------------------------------------------- анализ семейства

@dataclass
class Instance:
    mol_label: str
    mol_idx: int
    frag: Fragment
    gen_key: str
    exact_key: str
    cut_prev: int | None
    cut_next: int | None


@dataclass
class FamilyAnalysis:
    gen_key: str
    rep_exact: str
    rep_mol: Chem.Mol  # anchored-копия представителя (map 901/902 на дамми хребта)
    x_vars: list = field(default_factory=list)
    pendant_slots: list = field(default_factory=list)


def analyze_family(instances: list, decomps_by_label: dict) -> FamilyAnalysis:
    by_exact = defaultdict(list)
    for inst in instances:
        by_exact[inst.exact_key].append(inst)
    rep_key = max(by_exact.items(), key=lambda kv: (len(kv[1]), kv[0]))[0]
    rep_inst = by_exact[rep_key][0]
    rep_mol = _spine_anchored_mol(rep_inst.frag, rep_inst.cut_prev, rep_inst.cut_next)
    rep_dummy_idx = [a.GetIdx() for a in rep_mol.GetAtoms() if a.GetAtomicNum() == 0]
    dummy_host = {a.GetIdx(): a.GetNeighbors()[0].GetIdx() for a in rep_mol.GetAtoms() if a.GetAtomicNum() == 0}

    per_pos_atoms = defaultdict(lambda: defaultdict(list))
    per_pos_pend = defaultdict(lambda: defaultdict(list))
    slot_cut_by_mol = {}  # mol_label -> {rep_host_atom: cut_label}

    for inst in instances:
        inst_mol = _spine_anchored_mol(inst.frag, inst.cut_prev, inst.cut_next)
        mt = align_to_rep(rep_mol, inst_mol)
        if mt is None:
            continue
        pend_map = {}
        for ri in range(rep_mol.GetNumAtoms()):
            ia = inst_mol.GetAtomWithIdx(mt[ri])
            if rep_mol.GetAtomWithIdx(ri).GetAtomicNum() == 0:
                # дамми представителя; если у экземпляра тут pendant-дамми — запомним cut
                if ia.GetAtomicNum() == 0 and ia.HasProp("molAtomMapNumber"):
                    raw = int(ia.GetProp("molAtomMapNumber"))
                    if raw not in (SPINE_MAP_PREV, SPINE_MAP_NEXT):
                        pend_map[dummy_host[ri]] = raw
                continue
            if ia.GetAtomicNum() == 0:
                # у экземпляра тут дамми, а у представителя атом — «лишний» pendant экземпляра
                per_pos_pend[ri]["*"].append(inst.mol_label)
                continue
            per_pos_atoms[ri][ia.GetSymbol()].append(inst.mol_label)
            for nb in ia.GetNeighbors():
                if nb.GetAtomicNum() != 0 and not nb.IsInRing():
                    per_pos_pend[ri][nb.GetSymbol()].append(inst.mol_label)
        slot_cut_by_mol[inst.mol_label] = pend_map

    x_vars = []
    for pos in sorted(per_pos_atoms):
        vals = per_pos_atoms[pos]
        if len(vals) > 1:
            x_vars.append(
                {
                    "rep_atom": pos,
                    "values": {k: sorted(set(v)) for k, v in vals.items()},
                    "sub_atoms": {k: sorted(set(v)) for k, v in per_pos_pend[pos].items()},
                }
            )

    # pendant-слоты: rep_host_atom -> {фрагмент_key: [молекулы]}
    slot_values = defaultdict(lambda: defaultdict(list))
    for label, pend_map in slot_cut_by_mol.items():
        dd = decomps_by_label[label]
        for host_atom, cut in pend_map.items():
            pend_frag = next((f for f in dd.acyclic_fragments() if cut in f.attach), None)
            if pend_frag is not None:
                slot_values[host_atom][family_key(pend_frag.mol)].append(label)
    pendant_slots = []
    for host_atom in sorted(slot_values):
        vals = slot_values[host_atom]
        pendant_slots.append(
            {
                "rep_atom": host_atom,
                "values": {k: sorted(set(v)) for k, v in vals.items()},
                "variable": len(vals) > 1,
                "smiles_by_key": {k: next(
                    f.smiles for lbl in vals[k] for f in decomps_by_label[lbl].acyclic_fragments() if family_key(f.mol) == k
                ) for k in vals},
            }
        )
    return FamilyAnalysis(instances[0].gen_key, rep_key, rep_mol, x_vars, pendant_slots)


# --------------------------------------------------------------------- сборка Маркуша

def build_markush(decomps: list, mols: list, anchor_column: int | None = None):
    """Главная функция шага A. Возвращает dict: колонки, переменные, фрагменты, ядро."""
    decomps_by_label = {d.label: d for d in decomps}

    # --- хребты ---
    spines = {}
    for d in decomps:
        nodes, pendants = build_spine(d)
        spines[d.label] = {"nodes": nodes, "pendants": pendants, "decomp": d}

    def signature(sp):
        toks = []
        for i, node in enumerate(sp["nodes"]):
            gk = family_key(node.frag.mol, generic=True)
            ec = edge_token(sp["decomp"], node.edge_to_prev) if node.edge_to_prev else "START"
            toks.append(f"{gk}#{ec}")
        return toks

    labels = [d.label for d in decomps]
    ref_sig = signature(spines[labels[0]])
    aligned = {labels[0]: list(ref_sig)}
    for lb in labels[1:]:
        aligned[lb] = nw_align(ref_sig, signature(spines[lb]))
    n_cols = len(ref_sig)

    # --- инстансы по колонкам ---
    col_meta = []
    for j in range(n_cols):
        insts = []
        for lb in labels:
            tok = aligned[lb][j]
            if tok is None:
                continue
            sp = spines[lb]
            if j >= len(sp["nodes"]):
                continue
            node = sp["nodes"][j]
            d = sp["decomp"]
            cut_prev = _cut_on_fragment(d, node.frag, node.edge_to_prev) if node.edge_to_prev else None
            cut_next = None
            if j + 1 < len(sp["nodes"]):
                cut_next = _cut_on_fragment(d, node.frag, sp["nodes"][j + 1].edge_to_prev)
            insts.append(
                Instance(lb, d.mol_idx, node.frag, family_key(node.frag.mol, generic=True),
                         family_key(node.frag.mol), cut_prev, cut_next)
            )
        gen_counts = Counter(i.gen_key for i in insts)
        col_meta.append(
            {
                "index": j,
                "n_mols": len(insts),
                "gen_counts": dict(gen_counts),
                "exact_counts": dict(Counter(i.exact_key for i in insts)),
                "majority_gen": gen_counts.most_common(1)[0][0],
                "variable": len(gen_counts) > 1,
                "instances": insts,
            }
        )

    # якорная колонка: самый крупный модуль (по числу атомов представителя большинства)
    if anchor_column is None:
        def col_size(cm):
            for i in cm["instances"]:
                if i.gen_key == cm["majority_gen"]:
                    return len(i.frag.orig_atoms)
            return 0
        anchor_column = max(col_meta, key=col_size)["index"]

    # --- переменные и фрагменты ---
    x_n = r_n = b_n = rb_n = 0
    variables = {"B": {}, "Rb": {}, "X": {}, "R": {}}
    fragments = []
    frag_index = {}

    def add_fragment(kind, key, smiles, mols_, role):
        if key in frag_index:
            f = fragments[frag_index[key]]
            f["mols"] = sorted(set(f["mols"]) | set(mols_))
            if role not in f["roles"]:
                f["roles"].append(role)
            return
        frag_index[key] = len(fragments)
        fragments.append({"kind": kind, "key": key, "smiles": smiles,
                          "mols": sorted(set(mols_)), "roles": [role]})

    for cm in col_meta:
        j = cm["index"]
        is_anchor = j == anchor_column
        by_gen = defaultdict(list)
        for inst in cm["instances"]:
            by_gen[inst.gen_key].append(inst)
        for gk, insts in by_gen.items():
            cm.setdefault("families", {})[gk] = analyze_family(insts, decomps_by_label)
        majority_gen = cm["majority_gen"]

        # модули-фрагменты (все точные члены всех семейств колонки)
        for gk, insts in by_gen.items():
            by_exact = defaultdict(list)
            for i in insts:
                by_exact[i.exact_key].append(i)
            for ek, members in by_exact.items():
                add_fragment("module", ek, members[0].frag.smiles, [m.mol_label for m in members], f"module_col{j}")

        role = "anchor_core" if is_anchor else ("slot" if cm["variable"] else "constant")

        if role in ("anchor_core", "constant"):
            fa = cm["families"][majority_gen]
            # X-переменные
            for xv in fa.x_vars:
                x_n += 1
                xv = dict(xv)
                xv.update({"label": f"X{x_n}", "column": j, "family_gen": majority_gen})
                variables["X"][xv["label"]] = xv
            # pendant-слоты
            for ps in fa.pendant_slots:
                if ps["variable"]:
                    r_n += 1
                    ps["label"] = f"R{r_n}"
                    variables["R"][ps["label"]] = {"column": j, **{k: v for k, v in ps.items() if k != "smiles_by_key"}}
                else:
                    ps["label"] = None
                for key, mol_labels in ps["values"].items():
                    add_fragment("substituent", key, ps["smiles_by_key"][key], mol_labels,
                                 f"pendant_col{j}" + (f"|{ps['label']}" if ps["label"] else "|constant"))
        elif role == "slot":
            leaf = j == 0 or j == n_cols - 1
            if leaf:
                rb_n += 1
                label = f"Rb{rb_n}"
                variables["Rb"][label] = None  # заполним ниже
            else:
                b_n += 1
                label = f"B{b_n}"
                variables["B"][label] = None
            values = []
            for gk, insts in by_gen.items():
                by_exact = defaultdict(list)
                for i in insts:
                    by_exact[i.exact_key].append(i)
                for ek, members in by_exact.items():
                    values.append({"key": ek, "smiles": members[0].frag.smiles,
                                   "mols": [m.mol_label for m in members], "gen": gk})
            slot_def = {"column": j, "leaf": leaf, "values": values, "label": label}
            (variables["Rb"] if leaf else variables["B"])[label] = slot_def
            cm["slot_label"] = label
            # pendant-слоты majority-семейства слота (если вдруг есть)
            fa = cm["families"][majority_gen]
            for ps in fa.pendant_slots:
                if ps["variable"]:
                    r_n += 1
                    ps["label"] = f"R{r_n}"
                    variables["R"][ps["label"]] = {"column": j, **{k: v for k, v in ps.items() if k != "smiles_by_key"}}
                else:
                    ps["label"] = None
                for key, mol_labels in ps["values"].items():
                    add_fragment("substituent", key, ps["smiles_by_key"][key], mol_labels,
                                 f"pendant_col{j}" + (f"|{ps['label']}" if ps["label"] else "|constant"))

        # альтернативные ядра (меньшинственные семейства якорной колонки)
        if is_anchor and cm["variable"]:
            cm["alt_core_modules"] = []
            for gk, insts in by_gen.items():
                if gk == majority_gen:
                    continue
                by_exact = defaultdict(list)
                for i in insts:
                    by_exact[i.exact_key].append(i)
                for ek, members in by_exact.items():
                    cm["alt_core_modules"].append({"key": ek, "smiles": members[0].frag.smiles,
                                                   "mols": [m.mol_label for m in members], "gen": gk})

    # линкеры и молекулы -> фрагменты
    for lb in labels:
        sp = spines[lb]
        for node in sp["nodes"]:
            if node.edge_to_prev and not node.edge_to_prev["direct"]:
                lf = next(f for f in sp["decomp"].fragments if f.frag_id == node.edge_to_prev["linker"])
                add_fragment("linker", family_key(lf.mol), lf.smiles, [lb], "linker")
    for rec in mols:
        add_fragment("compound", rec["smiles"], rec["smiles"], [rec["label"]], "input_molecule")

    # --- представитель и шаблон ядра ---
    rep_label = _pick_representative(col_meta, labels)
    rep_idx = next(i for i, r in enumerate(mols) if r["label"] == rep_label)
    template = build_core_template(spines[rep_label], col_meta, variables, anchor_column)

    molecule_rows = []
    for lb in labels:
        sp = spines[lb]
        row = {"label": lb, "mol_idx": sp["decomp"].mol_idx,
               "spine": [family_key(n.frag.mol) for n in sp["nodes"]],
               "aligned": aligned[lb],
               "partial": any(t is None for t in aligned[lb])}
        molecule_rows.append(row)

    return {
        "n_molecules": len(decomps),
        "n_columns": n_cols,
        "anchor_column": anchor_column,
        "columns": _public_columns(col_meta),
        "variables": variables,
        "fragments": fragments,
        "representative": {"label": rep_label, "mol_idx": rep_idx},
        "template": template,
        "molecules": molecule_rows,
        # свойства SDF (Title/Applicant/...), одинаковые для всех молекул:
        # используются как био-контекст, когда записка биолога не передана
        "sdf_props": _collect_sdf_props(mols),
        # приватные (не сериализуются): нужны для построения шаблонов формул
        "_col_meta": col_meta,
        "_spines": spines,
    }


def _collect_sdf_props(mols) -> dict:
    """Свойства SDF, одинаковые у всех молекул (Title, Applicant, ...).

    Различающиеся поля (CompoundID и т.п.) отбрасываются. Соли не учитываются.
    """
    if not mols:
        return {}
    out = {}
    all_props = [r.get("props") or {} for r in mols]
    keys = []
    for p in all_props:
        for k in p:
            if k not in keys:
                keys.append(k)
    for k in keys:
        if k.startswith("_"):
            continue
        vals = {str(p.get(k, "")) for p in all_props}
        if len(vals) == 1 and next(iter(vals)).strip():
            out[k] = next(iter(vals))
    return out


# --------------------------------------------------------------------- сериализация

def to_json_dict(mk: dict) -> dict:
    """Маркуш -> JSON-совместимый dict (Chem.Mol шаблона -> molblock)."""
    return {
        "sdf": mk.get("sdf", ""),
        "n_molecules": mk["n_molecules"],
        "n_columns": mk["n_columns"],
        "anchor_column": mk["anchor_column"],
        "representative": mk["representative"],
        "columns": mk["columns"],
        "variables": mk["variables"],
        "fragments": mk["fragments"],
        "molecules": mk["molecules"],
        "sdf_props": mk.get("sdf_props") or {},
        "template": {
            "smiles": mk["template"]["smiles"],
            "molblock": Chem.MolToMolBlock(mk["template"]["mol"]),
            "x_atom_map": mk["template"]["x_atom_map"],
            "dummy_map": mk["template"]["dummy_map"],
            "slot_columns": mk["template"]["slot_columns"],
        },
    }


def save_markush(mk: dict, path: str):
    import json

    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(to_json_dict(mk), f, ensure_ascii=False, indent=2, default=str)
    return path


def _cut_on_fragment(d: MolDecomposition, frag: Fragment, edge_info: dict | None) -> int | None:
    if not edge_info:
        return None
    for lbl in (edge_info["cutA"], edge_info["cutB"]):
        if lbl in frag.attach:
            return lbl
    return None


def _pick_representative(col_meta, labels):
    scores = {}
    for lb in labels:
        s = 0
        for cm in col_meta:
            inst = next((i for i in cm["instances"] if i.mol_label == lb), None)
            if inst is None:
                s -= 1
                continue
            if inst.gen_key == cm["majority_gen"]:
                s += 2
                top_exact = max(cm["exact_counts"].items(), key=lambda kv: (kv[1], kv[0]))[0]
                if inst.exact_key == top_exact:
                    s += 1
        scores[lb] = s
    return max(labels, key=lambda lb: (scores[lb], -labels.index(lb)))


def _public_columns(col_meta):
    out = []
    for cm in col_meta:
        fams = {}
        for gk, fa in cm.get("families", {}).items():
            fams[gk] = {
                "rep_exact": fa.rep_exact,
                "rep_smiles": Chem.MolToSmiles(fa.rep_mol),
                "x_vars": [dict(x) for x in fa.x_vars],
                "pendant_slots": [{k: v for k, v in p.items() if k != "smiles_by_key"} for p in fa.pendant_slots],
                "n_mols": len([i for i in cm["instances"] if i.gen_key == gk]),
            }
        pub = {k: v for k, v in cm.items() if k not in ("instances", "families")}
        pub["families"] = fams
        out.append(pub)
    return out


# --------------------------------------------------------------------- шаблон ядра

def _rep_frag_atom(col_meta, col, rep_frag: Fragment, analysis_rep_atom: int,
                   cut_prev: int | None = None, cut_next: int | None = None) -> int | None:
    """Позиция analysis_rep_atom (индекс в anchored-фрагменте представителя семейства)
    -> индекс атома В ФРАГМЕНТЕ представителя молекулы (через выравнивание)."""
    cm = col_meta[col]
    gk = family_key(rep_frag.mol, generic=True)
    fa = cm["families"].get(gk)
    if fa is None:
        return None
    if family_key(rep_frag.mol) == fa.rep_exact:
        return analysis_rep_atom
    # выравнивание с якорями 901/902 (дамми хребта совпадают по смыслу)
    anchored = _spine_anchored_mol(rep_frag, cut_prev, cut_next)
    mt = align_to_rep(fa.rep_mol, anchored)
    if mt is None:
        return None
    return mt[analysis_rep_atom]  # anchored-копия сохраняет порядок атомов фрагмента


def _strip_spine_maps(mol: Chem.Mol) -> Chem.Mol:
    m = Chem.Mol(mol)
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0 and a.HasProp("molAtomMapNumber"):
            a.ClearProp("molAtomMapNumber")
    return m


def build_core_template(spine_rep: dict, col_meta: list, variables: dict, anchor_column: int,
                        rvar_slots: dict | None = None):
    """Шаблон ядра Маркуша на основе молекулы-представителя.

    Слоты B#/Rb# -> дамми с меткой; R-переменные -> дамми R#; X-позиции -> atomLabel X#.
    Возвращает {'mol', 'smiles', 'x_atom_map', 'dummy_map', 'deleted_atoms', 'slot_columns'}.

    rvar_slots: {метка слота: [метка R, метка R]} — ПАТЕНТНЫЙ стиль (как в WO 2023/083285):
    слот рисуется не дамби B#, а реальным атомом C, несущим два R-заместителя
    (—C(R8)(R9)—); альтернативные модули покрываются wherein-определениями и провизо
    смыкания («R8 and R9 taken together with the carbon ... form a cycloalkyl»).
    """
    d = spine_rep["decomp"]
    nodes = spine_rep["nodes"]
    rw = Chem.RWMol(d.mol)
    n_orig = d.mol.GetNumAtoms()
    # координаты исходной молекулы (SDF 2D) — управляем вручную, чтобы не зависеть
    # от синхронизации конформера при AddAtom/RemoveAtom
    orig_pos = {}
    if d.mol.GetNumConformers():
        c0 = d.mol.GetConformer()
        orig_pos = {i: (c0.GetAtomPosition(i).x, c0.GetAtomPosition(i).y, c0.GetAtomPosition(i).z) for i in range(n_orig)}

    x_atom_map, dummy_map = {}, {}
    new_atom_pos = {}  # индекс добавленного дамми -> (x, y, z)
    to_delete = set()
    rvar_slots = rvar_slots or {}

    def add_dummy(label, neighbors, host=None):
        dummy = Chem.Atom(0)
        dummy.SetProp("dummyLabel", label)
        dummy.SetNoImplicit(True)
        di = rw.AddAtom(dummy)
        if host is not None:
            rw.AddBond(di, host, Chem.BondType.SINGLE)
            if host in orig_pos:
                x, y, z = orig_pos[host]
                new_atom_pos[di] = (x + 1.2, y + 1.2, z)
        else:
            for nb in neighbors:
                rw.AddBond(di, nb, Chem.BondType.SINGLE)
            ps = [orig_pos[nb] for nb in neighbors if nb in orig_pos]
            if ps:
                new_atom_pos[di] = (sum(p[0] for p in ps) / len(ps),
                                    sum(p[1] for p in ps) / len(ps),
                                    sum(p[2] for p in ps) / len(ps))
        dummy_map[di] = label
        return di

    # --- слоты B#/Rb# ---
    slot_columns = {}
    for label, sd in list(variables["B"].items()) + list(variables["Rb"].items()):
        if not sd:
            continue
        col = sd["column"]
        slot_columns[col] = label
        if col >= len(nodes):
            continue
        node = nodes[col]
        frag_atoms = set(node.frag.orig_atoms.values())
        for pf in spine_rep["pendants"].get(node.frag.frag_id, []):
            pf_obj = next(f for f in d.fragments if f.frag_id == pf)
            frag_atoms |= set(pf_obj.orig_atoms.values())
        # соседи по хребту вне удаляемого модуля
        neighbors = []
        for cut_lbl in _spine_cuts_of(spine_rep, col):
            cut = next(c for c in d.cuts if c.label == cut_lbl)
            if cut.a1 in frag_atoms and cut.a2 not in frag_atoms:
                neighbors.append(cut.a2)
            elif cut.a2 in frag_atoms and cut.a1 not in frag_atoms:
                neighbors.append(cut.a1)
        to_delete |= frag_atoms
        if neighbors:
            neighbors = list(dict.fromkeys(neighbors))  # без дублей (прямое ребро даёт cutA==cutB)
            if label in rvar_slots:
                # патентный стиль: —C(R8)(R9)— (атом + два R-дамми вместо дамби B#)
                r1, r2 = rvar_slots[label]
                carbon = Chem.Atom(6)
                carbon.SetNoImplicit(True)
                ci = rw.AddAtom(carbon)
                for nb in neighbors:
                    rw.AddBond(ci, nb, Chem.BondType.SINGLE)
                ps = [orig_pos[nb] for nb in neighbors if nb in orig_pos]
                if ps:
                    cx = sum(p[0] for p in ps) / len(ps)
                    cy = sum(p[1] for p in ps) / len(ps)
                    cz = sum(p[2] for p in ps) / len(ps)
                else:
                    cx, cy, cz = 0.0, 0.0, 0.0
                new_atom_pos[ci] = (cx, cy, cz)
                for rl, (dx, dy) in ((r1, (1.6, -1.2)), (r2, (1.6, 1.2))):
                    di = add_dummy(rl, [], host=None)
                    rw.AddBond(di, ci, Chem.BondType.SINGLE)
                    new_atom_pos[di] = (cx + dx, cy + dy, cz)
            else:
                add_dummy(label, neighbors)

    # --- R-переменные (variable pendant) ---
    for rlabel, rv in variables["R"].items():
        col = rv["column"]
        if col >= len(nodes):
            continue
        node = nodes[col]
        cut_prev = _cut_on_fragment(d, node.frag, node.edge_to_prev) if node.edge_to_prev else None
        cut_next = _cut_on_fragment(d, node.frag, nodes[col + 1].edge_to_prev) if col + 1 < len(nodes) else None
        fa_atom = _rep_frag_atom(col_meta, col, node.frag, rv["rep_atom"], cut_prev, cut_next)
        if fa_atom is None or fa_atom not in node.frag.orig_atoms:
            continue
        orig_atom = node.frag.orig_atoms[fa_atom]
        # pendant-фрагмент на этом атоме
        for pf in spine_rep["pendants"].get(node.frag.frag_id, []):
            pf_obj = next(f for f in d.fragments if f.frag_id == pf)
            cut_lbl = next(iter(pf_obj.attach.keys()))
            cut = next(c for c in d.cuts if c.label == cut_lbl)
            host = cut.a2 if cut.a1 in pf_obj.orig_atoms.values() else cut.a1
            if host == orig_atom:
                to_delete |= set(pf_obj.orig_atoms.values())
                add_dummy(rlabel, [], host=orig_atom)
                break

    # --- удаляем атомы, пересчитываем индексы ---
    removed = sorted(to_delete)

    def new_idx(old):
        return old - sum(1 for r in removed if r < old)

    for idx in reversed(removed):
        rw.RemoveAtom(idx)
    dummy_map = {new_idx(k): v for k, v in dummy_map.items()}
    # --- X-метки ---
    for xlabel, xv in variables["X"].items():
        col = xv["column"]
        if col >= len(nodes):
            continue
        node = nodes[col]
        cut_prev = _cut_on_fragment(d, node.frag, node.edge_to_prev) if node.edge_to_prev else None
        cut_next = _cut_on_fragment(d, node.frag, nodes[col + 1].edge_to_prev) if col + 1 < len(nodes) else None
        fa_atom = _rep_frag_atom(col_meta, col, node.frag, xv["rep_atom"], cut_prev, cut_next)
        if fa_atom is None or fa_atom not in node.frag.orig_atoms:
            continue
        orig_atom = node.frag.orig_atoms[fa_atom]
        if orig_atom in to_delete:
            continue
        ni = new_idx(orig_atom)
        rw.GetAtomWithIdx(ni).SetProp("atomLabel", xlabel)
        x_atom_map[ni] = xlabel

    tmol = rw.GetMol()
    try:
        tmol.UpdatePropertyCache(strict=False)
    except Exception:
        pass

    # свежий конформер с корректными координатами
    if orig_pos:
        old_map = _old_index_map(set(removed), n_orig, len(new_atom_pos))
        conf = Chem.Conformer(tmol.GetNumAtoms())
        conf.Set3D(False)
        for ai in range(tmol.GetNumAtoms()):
            old = old_map[ai] if ai < len(old_map) else None
            if old is not None and old in orig_pos:
                x, y, z = orig_pos[old]
            elif old is not None and old in new_atom_pos:
                x, y, z = new_atom_pos[old]
            else:
                x, y, z = 0.0, 0.0, 0.0
            conf.SetAtomPosition(ai, Point3D(x, y, z))
        tmol.RemoveAllConformers()
        tmol.AddConformer(conf, assignId=True)

    return {
        "mol": tmol,
        "smiles": Chem.MolToSmiles(tmol),
        "x_atom_map": x_atom_map,
        "dummy_map": dummy_map,
        "deleted_atoms": len(to_delete),
        "slot_columns": slot_columns,
    }


def _old_index_map(removed: set, n_orig: int, n_added: int) -> list:
    """Список old_idx для каждого атома финальной молекулы (после удалений).

    До удалений: атомы 0..n_orig-1 исходные, n_orig..n_orig+n_added-1 — добавленные дамми.
    После удалений остаются: исходные (не удалённые) в порядке возрастания + дамми по порядку.
    """
    kept = [o for o in range(n_orig) if o not in removed]
    return kept + list(range(n_orig, n_orig + n_added))


def _spine_cuts_of(spine_rep: dict, col: int):
    nodes = spine_rep["nodes"]
    out = []
    node = nodes[col]
    if col > 0 and node.edge_to_prev:
        out += [node.edge_to_prev["cutA"], node.edge_to_prev["cutB"]]
    if col + 1 < len(nodes):
        nxt = nodes[col + 1]
        if nxt.edge_to_prev:
            out += [nxt.edge_to_prev["cutA"], nxt.edge_to_prev["cutB"]]
    return [c for c in out if c is not None]
