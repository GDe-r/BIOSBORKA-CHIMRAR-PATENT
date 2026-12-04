#!/usr/bin/env python3
"""Шаг F: генерация секции EXAMPLES (химия + биология + PK, по правилам).

Использование:
    python scripts/step_f_examples.py --sdf <SDF> --out results

Читает:  results/manifest.json, manifest_texts.json, rules.json, SDF
Пишет:   results/examples.md, results/figs/examples/*.png
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from markush_kit import examples_gen, project_scan, sdf_io, assay_data
from rdkit import Chem


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    out = args.out
    manifest, texts = project_scan.load_manifest(out)
    with open(os.path.join(out, "rules.json"), encoding="utf-8") as f:
        rules = json.load(f)

    # молекулы SDF в порядке файла: (код, mol)
    supp = Chem.SDMolSupplier(args.sdf)
    sdf_mols = []
    for m in supp:
        if m is None:
            continue
        name = (m.GetProp("_Name") or "").strip()
        sdf_mols.append((name, m))
    print(f"[F] молекул из SDF: {len(sdf_mols)}")

    # IUPAC из свойств SDF (если есть — например, IUPAC_Name)
    iupac_from_sdf = {}
    for name, m in sdf_mols:
        for prop in ("IUPAC_Name", "IUPACname", "IUPAC", "Name"):
            if m.HasProp(prop) and m.GetProp(prop).strip():
                iupac_from_sdf[name] = m.GetProp(prop).strip()
                break

    assays = assay_data.load_all_assays(manifest)
    md = examples_gen.build_examples_section(
        out, manifest, texts, rules, assays, sdf_mols,
        iupac_from_sdf=iupac_from_sdf)

    path = os.path.join(out, "examples.md")
    with open(path, "w", encoding="utf-8") as f:
        f.write(md)
    n_ex = md.count("## Example ")
    print(f"[F] готово: {path} ({n_ex} примеров, {len(md.splitlines())} строк)")


if __name__ == "__main__":
    main()
