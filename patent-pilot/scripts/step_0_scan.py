#!/usr/bin/env python3
"""Шаг 0: скан папки проекта — какие файлы есть и какой секции что отдать.

Использование:
    python scripts/step_0_scan.py --project <папка материалов> --out results
    python scripts/step_0_scan.py ... --llm ollama     # LLM уточняет неоднозначные файлы

Выход:
    results/manifest.json         — карта проекта (роли всех файлов, коды, мишени)
    results/manifest_texts.json   — тексты docx (для генераторов секций)
    results/rules.json            — правила из записки руководителя (если найдена)
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from markush_kit import project_scan, project_rules
from markush_kit.llm_backend import make_backend


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project", required=True, help="папка с материалами проекта")
    ap.add_argument("--out", required=True, help="каталог результатов")
    ap.add_argument("--llm", default="none", help="none | ollama | openai | zai")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    backend = make_backend(args.llm) if args.llm != "none" else None

    print(f"[0] сканирую проект: {args.project}")
    manifest = project_scan.scan_project(args.project, llm_backend=backend)

    by_role = manifest.get("by_role", {})
    for role in sorted(by_role):
        print(f"    {role:14s} {len(by_role[role]):3d} шт: {', '.join(by_role[role][:4])}"
              + (" ..." if len(by_role[role]) > 4 else ""))
    print(f"[0] главный SDF: {manifest.get('main_sdf', '(не найден)')}"
          f" ({len(manifest.get('sdf_codes', []))} кодов, паттерн: "
          f"{manifest.get('internal_code_pattern') or '—'})")

    # правила из записки руководителя
    rules = {}
    texts = manifest.get("_texts", {})
    rules_file = ""
    for f in manifest.get("files", []):
        if f.get("role") == "rules":
            rules_file = f["relpath"]
            break
    if rules_file:
        text = texts.get(rules_file, "")
        rules = project_rules.parse_rules(text)
        print(f"[0] записка руководителя: {rules_file}")
        print(f"[0] правила: {project_rules.summarize_rules(rules)}")
        rules["source_file"] = rules_file
    else:
        print("[0] записка руководителя не найдена — правила не применяются")

    project_scan.save_manifest(manifest, os.path.join(args.out, "manifest.json"))
    with open(os.path.join(args.out, "rules.json"), "w", encoding="utf-8") as f:
        json.dump(rules, f, ensure_ascii=False, indent=2)
    print(f"[0] готово: manifest.json, rules.json -> {args.out}")


if __name__ == "__main__":
    main()
