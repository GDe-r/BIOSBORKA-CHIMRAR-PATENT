"""Чтение SDF с сохранением имён и свойств молекул."""

from __future__ import annotations

from rdkit import Chem


def strip_salts(m):
    """Отсоединить противоионы/растворители: оставить самый крупный фрагмент.

    Молекула с солью (напр. '...N1CCCC1.O=C(O)C(F)(F)F') -> только основный
    фрагмент; удалённые фрагменты возвращаются строкой SMILES (для журнала).
    Однофрагментные молекулы не трогаются (возвращаются как есть, '').
    """
    frags = Chem.GetMolFrags(m, asMols=True, sanitizeFrags=True)
    if len(frags) <= 1:
        return m, ""
    main = max(frags, key=lambda x: x.GetNumAtoms())
    removed = ".".join(
        sorted(Chem.MolToSmiles(f) for f in frags if f is not main)
    )
    name = m.GetProp("_Name") if m.HasProp("_Name") else ""
    if name:
        main.SetProp("_Name", name)
    return main, removed


def read_sdf(path: str, limit: int | None = None):
    """Потоковое чтение SDF.

    Возвращает (mols, n_bad): mols — список dict:
      idx, label, name, mol, smiles, props, salt_removed
    label — уникальный человекочитаемый идентификатор (Mol 01, ...).
    Соли/противоионы отсоединяются автоматически (остаётся основной фрагмент),
    состав удалённого — в поле salt_removed (пусто, если соли не было).
    """
    mols, bad = [], 0
    with open(path, "rb") as fh:
        sup = Chem.ForwardSDMolSupplier(fh, removeHs=True)
        for i, m in enumerate(sup):
            if limit is not None and i >= limit:
                break
            if m is None:
                bad += 1
                continue
            raw = m.GetProp("_Name") if m.HasProp("_Name") else ""
            raw = raw.strip()
            # В ISM-файлах имя у всех одинаковое («ISM mols.sdf») — делаем уникальные label
            label = f"Mol {len(mols) + 1:02d}"
            props = {k: m.GetProp(k) for k in m.GetPropNames()}
            m, removed = strip_salts(m)
            mols.append(
                {
                    "idx": len(mols),
                    "label": label,
                    "name": raw if raw else label,
                    "mol": m,
                    "smiles": Chem.MolToSmiles(m),
                    "props": props,
                    "salt_removed": removed,
                }
            )
    return mols, bad
