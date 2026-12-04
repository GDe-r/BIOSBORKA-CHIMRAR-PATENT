#!/usr/bin/env python3
"""Шаг G: генерация секции CLAIMS (порт patent_claims_generator на Ollama).

Использование:
    python scripts/step_g_claims.py --out results --llm ollama
    python scripts/step_g_claims.py --out results --llm none    # детерминированно

Читает:  results/summary_section.md, detailed_description.md, examples.md,
         manifest.json, rules.json, markush.json, formulas.json, registry.json
Пишет:   results/claims.md, results/claims_report.json
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from markush_kit import claims_gen, project_scan, assay_data, summary_gen
from markush_kit.registry import TerminologyRegistry
from markush_kit.llm_backend import make_backend
from rdkit import Chem

CORPUS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                      "data", "reference_patents.jsonl")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sdf", required=True, help="SDF со структурами (SMILES/InChI по Example N)")
    ap.add_argument("--llm", default="none", help="none | ollama | openai | zai")
    args = ap.parse_args()

    out = args.out
    manifest, texts = project_scan.load_manifest(out)
    with open(os.path.join(out, "rules.json"), encoding="utf-8") as f:
        rules = json.load(f)
    # для CLAIMS берём resolved-версию SUMMARY (токены уже подставлены):
    # сырой текст с {{ID:field}} сбивает LLM
    filled_path = os.path.join(out, "summary_section_filled.md")
    raw_path = os.path.join(out, "summary_section.md")
    if os.path.exists(filled_path):
        with open(filled_path, encoding="utf-8") as f:
            summary_md = f.read()
    else:
        with open(raw_path, encoding="utf-8") as f:
            summary_md = f.read()
    desc_path = os.path.join(out, "detailed_description.md")
    desc_md = ""
    if os.path.exists(desc_path):
        with open(desc_path, encoding="utf-8") as f:
            desc_md = f.read()
    ex_path = os.path.join(out, "examples.md")
    examples_md = ""
    if os.path.exists(ex_path):
        with open(ex_path, encoding="utf-8") as f:
            examples_md = f.read()

    reg = TerminologyRegistry(os.path.join(out, "registry.json"))

    # структуры: SDF -> [ {name: 'Example N', smiles, inchi, description} ]
    code_map = {}
    supp = Chem.SDMolSupplier(args.sdf)
    codes = []
    for m in supp:
        if m is not None:
            name = (m.GetProp("_Name") or "").strip()
            if name:
                codes.append(name)
    from markush_kit import chem_examples
    example_map = chem_examples.build_example_map(codes)
    structures = []
    for m in supp:
        if m is None:
            continue
        name = (m.GetProp("_Name") or "").strip()
        if not name:
            continue
        pub = example_map.get(name, name)
        try:
            inchi = Chem.MolToInchi(m)
        except Exception:
            inchi = ""
        structures.append({
            "name": pub,
            "smiles": Chem.MolToSmiles(m),
            "inchi": inchi,
            "description": f"{pub} (structure from the source SDF)",
            "markush_description": "",
        })

    # заголовок и мишень
    m_title = re.search(r"^#\s+(.+)$", summary_md, flags=re.M)
    title = (m_title.group(1).strip() if m_title else "Compounds and uses thereof")
    bio_ctx = desc_gen_ctx(manifest, texts)

    assays = assay_data.load_all_assays(manifest)
    patent = claims_gen.build_patent_input(
        title, summary_md, desc_md, examples_md, structures, assays, rules,
        target=bio_ctx.get("target", ""))

    print(f"[G] вход: {len(structures)} структур, {len(assays)} тестов, "
          f"мишень: {bio_ctx.get('target') or '—'}")

    # режим LLM или детерминированный
    if args.llm != "none":
        backend = make_backend(args.llm)
        result = claims_gen.generate_claims_llm(patent, backend, CORPUS)
        claims = result["claims"]
        warnings = result["warnings"]
        report = result
    else:
        # детерминированный клим-сет из формул и реестра
        with open(os.path.join(out, "formulas.json"), encoding="utf-8") as f:
            formulas = json.load(f)
        formula_labels = []
        for fitem in (formulas if isinstance(formulas, list) else formulas.get("formulas", [])):
            lab = fitem.get("label", "")
            m = re.search(r"Formula \((I[a-d]′?|II[a-z-]*′?)\)", lab)
            if m:
                formula_labels.append(m.group(1))
        filled, _ = summary_gen.resolve_tokens(summary_md, reg)
        wherein_text = _extract_wherein(filled)
        var_lines = _extract_var_lines(filled)
        claims = claims_gen.deterministic_claims(patent, formula_labels, wherein_text, var_lines)
        warnings = validate_and_warn(claims)
        report = {"profile": None, "claims": claims, "warnings": warnings,
                  "validation": {"structural_warnings": warnings},
                  "references_used": [], "mode": "deterministic"}

    md = claims_gen.claims_markdown(claims, warnings)
    with open(os.path.join(out, "claims.md"), "w", encoding="utf-8") as f:
        f.write(md)
    with open(os.path.join(out, "claims_report.json"), "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print(f"[G] готово: claims.md ({len(claims)} пунктов, предупреждений: {len(warnings)})")


def desc_gen_ctx(manifest, texts):
    from markush_kit import desc_gen
    return desc_gen._bio_context(manifest, texts)


def _extract_wherein(filled_summary: str) -> str:
    m = re.search(r"wherein,\s*\n(.*?)(?=\n\n)", filled_summary, flags=re.S)
    if not m:
        return "the variables are as defined in the Summary"
    block = re.sub(r"\s+", " ", m.group(1)).strip()
    return block[:1500].rstrip(",;") + ";"


def _extract_var_lines(filled_summary: str) -> list[str]:
    lines = []
    for m in re.finditer(r"^\s{5,}([A-Z]+\d*|B)\s+is\s+(.+?);?\s*$", filled_summary, flags=re.M):
        lines.append(f"{m.group(1)} is {m.group(2).rstrip(';')}")
    return lines


def validate_and_warn(claims):
    from markush_kit.claims_validator import validate_claim_structure
    return validate_claim_structure(claims)


if __name__ == "__main__":
    main()
