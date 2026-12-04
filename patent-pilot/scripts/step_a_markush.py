#!/usr/bin/env python3
"""Шаг A: SDF -> Маркуш + иерархия формул (I)…(IIa-1) + фрагменты для словаря.

Использование:
    python scripts/step_a_markush.py --sdf data/ISM_mols.sdf --out out
Опции:
    --anchor N   — номер колонки хребта-ядра (по умолчанию авто: самый крупный модуль)

Выход (в out/):
    markush.json         — полная модель Маркуша (ядро, переменные, фрагменты)
    formulas.json        — иерархия формул: (I) -> 2-я редакция -> (Ia),(Ib).. -> (II') -> (IIa),(IIa-1)
    figs/formulas/*.png  — схема каждой формулы (+ .mol/.cdxml для ChemDraw)
    figs/formula_chain.png — общая PNG со всей цепочкой формул
    figs/*.png|svg       — картинки: молекулы, семейства, ядро, значения слотов
    figs/core_markush.cdxml / .mol — для ChemDraw (когда появится лицензия)
    tables/*.csv         — таблицы молекул/колонок/фрагментов
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rdkit import Chem

from markush_kit.sdf_io import read_sdf
from markush_kit.modules import decompose_all, family_key
from markush_kit.markush import build_markush
from markush_kit.formulas import build_formula_chain, save_chain
from markush_kit import drawing


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf", default="data/ISM_mols.sdf")
    ap.add_argument("--out", default="out")
    ap.add_argument("--anchor", type=int, default=None)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--no-second-edition", action="store_true",
                    help="не генерировать вторую редакцию Formula (I)")
    ap.add_argument("--profile", default="patent-module",
                    help="профиль иерархии формул: patent-module | subgenus-chain | patent-rvar | путь к JSON")
    args = ap.parse_args()

    figs = os.path.join(args.out, "figs")
    tables = os.path.join(args.out, "tables")
    formulas_dir = os.path.join(figs, "formulas")
    os.makedirs(figs, exist_ok=True)
    os.makedirs(tables, exist_ok=True)
    os.makedirs(formulas_dir, exist_ok=True)

    # --- 1. чтение ---
    mols, bad = read_sdf(args.sdf, limit=args.limit)
    print(f"[A] прочитано молекул: {len(mols)}, битых: {bad}")
    if not mols:
        sys.exit("нет молекул")
    salts = [(r["label"], r["salt_removed"]) for r in mols if r.get("salt_removed")]
    if salts:
        print(f"[A] отсоединены соли/противоионы: "
              + ", ".join(f"{l}: {s}" for l, s in salts))
    props = (mols[0].get("props") or {}) if mols else {}
    if props.get("Title"):
        print(f"[A] свойства SDF: {props.get('Title', '')} "
              f"({props.get('Applicant', '?')}, {props.get('Patent', '?')})")

    # --- 2. разбиение + сборка Маркуша ---
    decomps = decompose_all(mols)
    mk = build_markush(decomps, mols, anchor_column=args.anchor)

    rep_label = mk["representative"]["label"]
    print(f"[A] колонок хребта: {mk['n_columns']}, якорь: col {mk['anchor_column']}, представитель: {rep_label}")

    # --- 3. иерархия формул (I)…(IIa-1) ---
    cfg = {"second_edition": not args.no_second_edition, "profile": args.profile}
    chain = build_formula_chain(mk, decomps, mols, cfg)
    print(f"[A] профиль: {chain['profile'].get('id', args.profile)} — {chain['profile'].get('description', '')}")
    slot_style = chain['profile'].get("slot_style", "module")
    print(f"[A] слот в genus: {slot_style}"
          + (" — кружок с буквой (условная фигура) + (R^B)n" if slot_style == "module-circle"
             else (" —C(R8)(R9)— с провизо смыкания" if slot_style == "rvar" else " дамби B# + значения-модули")))
    formula_pngs = []
    for f in chain["formulas"]:
        png = os.path.join(formulas_dir, f"{f['id']}.png")
        drawing.draw_patent_formula(
            f["template"]["mol"], png,
            caption=f["label"],
            modules=f.get("modules") or None,
        )
        drawing.export_molfile(f["template"]["mol"], os.path.join(formulas_dir, f"{f['id']}.mol"))
        drawing.export_cdxml(f["template"]["mol"], os.path.join(formulas_dir, f"{f['id']}.cdxml"),
                             name=f["label"])
        formula_pngs.append(png)
    # подписи «Formula (…)» уже впечатаны в PNG — монтаж без дублирующих заголовков
    drawing.draw_formula_chain(formula_pngs, None,
                               os.path.join(figs, "formula_chain.png"))
    save_chain(chain, os.path.join(args.out, "formulas.json"))
    print(f"[A] формул в цепочке: {len(chain['formulas'])}")
    for f in chain["formulas"]:
        nx = len(f["template"]["x_atom_map"])
        nd = len(f["template"]["dummy_map"])
        nm = ", ".join(f"{k}→{v}" for k, v in (f.get("modules") or {}).items()) or "—"
        print(f"      {f['label']:28s} {f['role']:15s} X/Y-меток: {nx}, дамми B/R: {nd}, кружки: {nm}, молекул: {len(f['mols'])}")

    # --- 4. картинки (обзорные) ---
    drawing.draw_mols_grid(
        [r["mol"] for r in mols],
        [r["label"] for r in mols],
        os.path.join(figs, "molecules_grid.png"),
        mols_per_row=5,
    )

    # семейства модулей: представители с числом молекул
    fam_cards = {}
    for f in mk["fragments"]:
        if f["kind"] == "module":
            col = next((r.split("_col")[1].split("|")[0] for r in f["roles"] if r.startswith("module_col")), "?")
            key = f"col{col}"
            fam_cards.setdefault(key, []).append(f)
    for key, cards in sorted(fam_cards.items()):
        drawing.draw_fragment_cards(
            [{"smiles": c["smiles"], "legend": f"{len(c['mols'])} mol: {', '.join(c['mols'][:4])}{'…' if len(c['mols']) > 4 else ''}"} for c in cards],
            os.path.join(figs, f"modules_{key}.png"),
        )

    # ядро (= Formula (I), оставлено для совместимости)
    tmol = mk["template"]["mol"]
    drawing.draw_core(tmol, os.path.join(figs, "core_markush.png"), os.path.join(figs, "core_markush.svg"))
    drawing.export_cdxml(tmol, os.path.join(figs, "core_markush.cdxml"), name="Markush Formula I")
    drawing.export_molfile(tmol, os.path.join(figs, "core_markush.mol"))

    # значения слотов B/Rb
    for kind in ("B", "Rb"):
        for label, sd in mk["variables"][kind].items():
            if not sd:
                continue
            drawing.draw_fragment_cards(
                [{"smiles": v["smiles"], "legend": f"{label} = {v['smiles'][:40]} ({len(v['mols'])} mol)"} for v in sd["values"]],
                os.path.join(figs, f"slot_{label}.png"),
            )

    # значения R и константы
    sub_cards = []
    for f in mk["fragments"]:
        if f["kind"] == "substituent":
            role = next((r for r in f["roles"] if r.startswith("pendant")), "")
            sub_cards.append({"smiles": f["smiles"], "legend": f"{f['smiles'][:24]}  {role}  ({len(f['mols'])})"})
    if sub_cards:
        drawing.draw_fragment_cards(sub_cards, os.path.join(figs, "substituents.png"))

    # альтернативные ядра
    alt = []
    for c in mk["columns"]:
        for a in c.get("alt_core_modules", []):
            alt.append({"smiles": a["smiles"], "legend": f"alt core ({', '.join(a['mols'])})"})
    if alt:
        drawing.draw_fragment_cards(alt, os.path.join(figs, "alt_cores.png"))

    # члены с подсветкой ядра (по generic-запросу представителя якорной колонки)
    try:
        anchor_col = mk["anchor_column"]
        anchor_family = mk["columns"][anchor_col]["families"][mk["columns"][anchor_col]["majority_gen"]]
        core_q = Chem.MolFromSmarts(anchor_family["rep_smiles"].replace("[*:901]", "*").replace("[*:902]", "*"))
        if core_q is not None:
            drawing.draw_highlighted_members(
                [r["mol"] for r in mols], Chem.MolToSmarts(core_q), [r["label"] for r in mols],
                os.path.join(figs, "members_highlight.png"),
            )
    except Exception as e:
        print(f"[A] подсветка ядра пропущена: {e}")

    # --- 5. таблицы ---
    import pandas as pd

    pd.DataFrame(
        [{"label": r["label"], "smiles": r["smiles"]} for r in mols]
    ).to_csv(os.path.join(tables, "molecules.csv"), index=False)

    rows = []
    for c in mk["columns"]:
        rows.append(
            {
                "column": c["index"],
                "n_mols": c["n_mols"],
                "variable": c["variable"],
                "slot": c.get("slot_label", ""),
                "majority_gen": c["majority_gen"],
                "n_exact_members": len(c["exact_counts"]),
                "n_families": len(c["gen_counts"]),
                "is_anchor": c["index"] == mk["anchor_column"],
            }
        )
    pd.DataFrame(rows).to_csv(os.path.join(tables, "columns.csv"), index=False)

    pd.DataFrame(
        [{"kind": f["kind"], "key": f["key"], "smiles": f["smiles"], "n_mols": len(f["mols"]), "roles": ";".join(f["roles"])} for f in mk["fragments"]]
    ).to_csv(os.path.join(tables, "fragments.csv"), index=False)

    var_rows = []
    for kind in ("X", "R", "B", "Rb"):
        for label, vd in mk["variables"][kind].items():
            if not vd:
                continue
            if kind == "X":
                var_rows.append({"variable": label, "kind": "ring atom", "column": vd["column"],
                                 "values": " or ".join(f"{k} ({len(v)})" for k, v in vd["values"].items())})
            elif kind == "R":
                var_rows.append({"variable": label, "kind": "substituent", "column": vd["column"],
                                 "values": " or ".join(f"{k} ({len(v)})" for k, v in vd["values"].items())})
            else:
                var_rows.append({"variable": label, "kind": "module slot", "column": vd["column"],
                                 "values": " or ".join(f"{v['smiles'][:50]} ({len(v['mols'])})" for v in vd["values"])})
    pd.DataFrame(var_rows).to_csv(os.path.join(tables, "variables.csv"), index=False)

    # --- 6. markush.json ---
    from markush_kit.markush import save_markush
    mk2 = dict(mk)
    mk2["sdf"] = args.sdf
    save_markush(mk2, os.path.join(args.out, "markush.json"))

    # --- итоговый отчёт ---
    print(f"[A] переменные:")
    for kind in ("X", "R", "B", "Rb"):
        for label, vd in mk["variables"][kind].items():
            if not vd:
                continue
            if kind == "X":
                vals = " or ".join(f"{k}×{len(v)}" for k, v in vd["values"].items())
            elif kind == "R":
                vals = " or ".join(f"{k}×{len(v)}" for k, v in vd["values"].items())
            else:
                vals = " or ".join(f"{v['smiles'][:30]}×{len(v['mols'])}" for v in vd["values"])
            print(f"      {label}: {vals}")
    print(f"[A] фрагментов для словаря: {len(mk['fragments'])}")
    print(f"[A] готово: {args.out}/markush.json, formulas.json, figs/formulas/, figs/, tables/")


if __name__ == "__main__":
    main()
