"""Разбиение молекулы на МОДУЛИ (кольцевые системы) и фрагменты.

Идея (шаг A конвейера):
  * кольцевая система = компонент связности атомов, соединённых связями, входящими в циклы;
  * режем все одинарные внециклические связи:
      - между двумя атомами колец из РАЗНЫХ систем  -> межмодульная связь (inter);
      - между атомом кольца и ациклическим атомом    -> pendant-связь;
  * получаем фрагменты: модули (с кольцами), pendant-группы (1 точка присоединения)
    и линкеры (2 точки, например -CH2-).

Каждый разрез помечается парой дамми [*:k] (k = номер разреза), что позволяет
точно восстановить граф молекулы по фрагментам.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")


# ----------------------------------------------------------------------------- утилиты

def _clear_atom_query_props(mol: Chem.Mol) -> Chem.Mol:
    """Убирает molAtomMapNumber у дамми-атомов (для канонических ключей)."""
    m = Chem.Mol(mol)
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0:
            try:
                a.ClearProp("molAtomMapNumber")
            except Exception:
                pass
            a.SetIsotope(0)
    return m


def generic_topology(mol: Chem.Mol) -> Chem.Mol:
    """Топологический «скелет»: все атомы -> C, все связи -> одинарные, без зарядов/H.

    Используется для семейства модулей «по топологии»: замены N<->C в кольце
    не различаются — различия внутри семейства и есть источник X-переменных.
    """
    rw = Chem.RWMol(_clear_atom_query_props(mol))
    for a in rw.GetAtoms():
        if a.GetAtomicNum() == 0:
            continue  # дамми оставляем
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
    m = rw.GetMol()
    try:
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_SYMMRINGS | Chem.SanitizeFlags.SANITIZE_ADJUSTHS)
    except Exception:
        pass
    return m


def family_key(frag_mol: Chem.Mol, generic: bool = False) -> str:
    """Ключ семейства фрагмента: канонический SMILES (generic=True — только топология)."""
    m = _clear_atom_query_props(frag_mol)
    if generic:
        m = generic_topology(m)
    return Chem.MolToSmiles(m)


# ----------------------------------------------------------------------------- структуры

@dataclass
class Cut:
    label: int
    a1: int  # индекс атома в исходной молекуле
    a2: int
    kind: str  # 'inter' | 'pendant'
    frag1: int = -1
    frag2: int = -1


@dataclass
class Fragment:
    frag_id: int
    is_ring: bool
    mol: Chem.Mol
    orig_atoms: dict = field(default_factory=dict)  # frag atom idx -> orig atom idx
    attach: dict = field(default_factory=dict)      # cut label -> frag atom idx (атом фрагмента, несущий дамми)
    smiles: str = ""

    @property
    def n_attach(self) -> int:
        return len(self.attach)


@dataclass
class MolDecomposition:
    mol_idx: int
    label: str
    mol: Chem.Mol
    smiles: str = ""
    fragments: list = field(default_factory=list)  # list[Fragment]
    cuts: list = field(default_factory=list)       # list[Cut]

    def neighbors(self, frag_id: int) -> list:
        """Соседи фрагмента в графе молекулы: (frag_id, kind, cut_label)."""
        out = []
        for c in self.cuts:
            if c.frag1 == frag_id:
                out.append((c.frag2, c.kind, c.label))
            elif c.frag2 == frag_id:
                out.append((c.frag1, c.kind, c.label))
        return out

    def ring_fragments(self) -> list:
        return [f for f in self.fragments if f.is_ring]

    def acyclic_fragments(self) -> list:
        return [f for f in self.fragments if not f.is_ring]


# ----------------------------------------------------------------------------- разбиение

def decompose_molecule(rec: dict) -> MolDecomposition:
    """Разрезает молекулу на модули/фрагменты (см. докстринг модуля)."""
    mol: Chem.Mol = rec["mol"]
    ri = mol.GetRingInfo()

    # 1) кольцевые системы: union-find по связям внутри циклов
    parent = list(range(mol.GetNumAtoms()))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for bond in mol.GetBonds():
        if bond.IsInRing():
            union(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    system_of = {i: (find(i) if ri.NumAtomRings(i) > 0 else -1) for i in range(mol.GetNumAtoms())}

    # 2) кандидаты на разрез
    cuts, cut_label = [], 0
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        r1, r2 = system_of[a1], system_of[a2]
        if r1 != -1 and r2 != -1 and r1 != r2:
            kind = "inter"
        elif (r1 == -1) != (r2 == -1):
            kind = "pendant"
        else:
            continue  # оба конца ациклические — связь остаётся внутри ациклического фрагмента
        cut_label += 1
        cuts.append(Cut(cut_label, a1, a2, kind))

    # 3) RWMol: рвём связи, добавляем парные дамми [*:k], помечаем исходные индексы
    rw = Chem.RWMol(mol)
    for i, a in enumerate(rw.GetAtoms()):
        a.SetIntProp("_orig", i)
    for c in cuts:
        rw.RemoveBond(c.a1, c.a2)
        for at in (c.a1, c.a2):
            d = Chem.Atom(0)
            d.SetProp("molAtomMapNumber", str(c.label))
            di = rw.AddAtom(d)
            rw.AddBond(di, at, Chem.BondType.SINGLE)

    frag_mols = Chem.GetMolFrags(rw.GetMol(), asMols=True, sanitizeFrags=True)

    # 4) собираем структуры фрагментов
    decomp = MolDecomposition(rec["idx"], rec["label"], mol, Chem.MolToSmiles(mol))
    for fid, fm in enumerate(frag_mols):
        orig, attach, dummies = {}, {}, {}
        for ai in range(fm.GetNumAtoms()):
            a = fm.GetAtomWithIdx(ai)
            if a.GetAtomicNum() == 0 and a.HasProp("molAtomMapNumber"):
                dummies[int(a.GetProp("molAtomMapNumber"))] = ai
            elif a.HasProp("_orig"):
                orig[ai] = a.GetIntProp("_orig")
        is_ring = any(fm.GetAtomWithIdx(i).IsInRing() for i in range(fm.GetNumAtoms()))
        frag = Fragment(fid, is_ring, fm, orig_atoms=orig, attach={})
        for lbl, di in dummies.items():
            nb = fm.GetAtomWithIdx(di).GetNeighbors()[0].GetIdx()
            frag.attach[lbl] = nb
        frag.smiles = Chem.MolToSmiles(fm)
        decomp.fragments.append(frag)

    # 5) принадлежность разрезов фрагментам
    frag_of_atom = {}
    for f in decomp.fragments:
        for ai, oi in f.orig_atoms.items():
            frag_of_atom[oi] = f.frag_id
    for c in cuts:
        c.frag1 = frag_of_atom[c.a1]
        c.frag2 = frag_of_atom[c.a2]
    decomp.cuts = cuts
    return decomp


def decompose_all(mols: list) -> list:
    return [decompose_molecule(r) for r in mols]


# ----------------------------------------------------------------------------- семейства и X-переменные

def collect_ring_families(decomps: list) -> dict:
    """Все кольцевые модули, сгруппированные по топологическим семействам.

    Возвращает dict: gen_key -> {
        'members': {exact_key: {'smiles': str, 'mols': [labels], 'mol': Chem.Mol}},
        'rep': exact_key (самый частый),
        'rep_mol': Chem.Mol,
    }
    """
    generic = defaultdict(lambda: {"members": defaultdict(lambda: {"mols": [], "smiles": "", "mol": None})})
    for d in decomps:
        for f in d.ring_fragments():
            gk = family_key(f.mol, generic=True)
            ek = family_key(f.mol, generic=False)
            mem = generic[gk]["members"][ek]
            mem["mols"].append(d.label)
            mem["smiles"] = f.smiles
            if mem["mol"] is None:
                mem["mol"] = _clear_atom_query_props(f.mol)
    for gk, fam in generic.items():
        rep_key = max(fam["members"].items(), key=lambda kv: len(kv[1]["mols"]))[0]
        fam["rep"] = rep_key
        fam["rep_mol"] = fam["members"][rep_key]["mol"]
    return dict(generic)


def _generic_query(frag_mol: Chem.Mol) -> Chem.Mol:
    """Запрос «любой атом / любая связь» по топологии фрагмента (для выравнивания членов семьи)."""
    m = generic_topology(frag_mol)
    qp = Chem.AdjustQueryParameters()
    qp.makeAtomsGeneric = True
    qp.makeBondsGeneric = True
    qp.adjustDegree = False
    qp.adjustRingCount = False
    return Chem.AdjustQueryProperties(m, qp)


def x_variables_of_family(exact_members: list) -> list:
    """X-переменные внутри одного топологического семейства.

    exact_members: [{'key':..., 'mol': Chem.Mol, 'mols': [labels]}]
    Возвращает позиции, на которых элементы атомов различаются между членами:
      [{'position': idx, 'values': {symbol: [mols]}, 'sub_atoms': {symbol: [символы pendant-атомов]}}]
    Позиция — индекс атома в представителе (первом члене).
    """
    if len(exact_members) < 2:
        return []
    rep = exact_members[0]["mol"]
    q = _generic_query(rep)
    per_pos = defaultdict(lambda: {"atoms": defaultdict(list), "pend": defaultdict(list)})
    for mem in exact_members:
        m = _clear_atom_query_props(mem["mol"])
        match = m.GetSubstructMatch(q)
        if not match or len(match) != q.GetNumAtoms():
            return []  # не удалось выровнять — семейство считаем неразложимым на X
        for qi in range(q.GetNumAtoms()):
            ta = m.GetAtomWithIdx(match[qi])
            if ta.GetAtomicNum() == 0:
                continue
            per_pos[qi]["atoms"][ta.GetSymbol()].extend(mem["mols"])
            for nb in ta.GetNeighbors():
                if nb.GetAtomicNum() != 0 and not nb.IsInRing():
                    per_pos[qi]["pend"][nb.GetSymbol()].extend(mem["mols"])
    out = []
    for pos in sorted(per_pos):
        vals = per_pos[pos]["atoms"]
        if len(vals) > 1:
            out.append(
                {
                    "position": pos,
                    "values": {k: sorted(set(v)) for k, v in vals.items()},
                    "sub_atoms": {k: sorted(set(v)) for k, v in per_pos[pos]["pend"].items()},
                }
            )
    return out
