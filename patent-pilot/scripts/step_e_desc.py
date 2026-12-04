#!/usr/bin/env python3
"""Шаг E: генерация секции DETAILED DESCRIPTION (поверх SUMMARY).

Использование:
    python scripts/step_e_desc.py --out results

Читает:  results/manifest.json, manifest_texts.json, rules.json,
         summary_section.md, registry.json
Пишет:   results/detailed_description.md
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from markush_kit import desc_gen, assay_data, project_scan
from markush_kit.registry import TerminologyRegistry


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    out = args.out
    manifest, texts = project_scan.load_manifest(out)
    with open(os.path.join(out, "rules.json"), encoding="utf-8") as f:
        rules = json.load(f)
    with open(os.path.join(out, "summary_section.md"), encoding="utf-8") as f:
        summary_md = f.read()
    reg = TerminologyRegistry(os.path.join(out, "registry.json"))

    assays = assay_data.load_all_assays(manifest)
    print(f"[E] тестов найдено: {len(assays)} "
          + (", ".join(f"{a['name']} ({a['kind']})" for a in assays)))

    md = desc_gen.build_detailed_description(
        out, manifest, texts, rules, assays, summary_md, reg)
    path = os.path.join(out, "detailed_description.md")
    with open(path, "w", encoding="utf-8") as f:
        f.write(md)
    n_paras = md.count("[")
    print(f"[E] готово: {path} ({len(md.splitlines())} строк, ~{n_paras} абзацев-меток)")


if __name__ == "__main__":
    main()
