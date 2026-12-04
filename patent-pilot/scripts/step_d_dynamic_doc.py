#!/usr/bin/env python3
"""Шаг D: docx с динамическими ссылками (закладки + REF-поля) и демонстрация правки.

Использование:
    # собрать документ из summary_section.md + registry.json
    python scripts/step_d_dynamic_doc.py --out out

    # правка термина + пересборка: правка «разлетается» по всем местам документа
    python scripts/step_d_dynamic_doc.py --out out \
        --edit "F-0001.formula_text=-CH2F" --edit "F-0001.name_en=fluoromethyl"

    # вернуть как было
    python scripts/step_d_dynamic_doc.py --out out --revert F-0001

    # проверить целостность ссылок
    python scripts/step_d_dynamic_doc.py --out out --check

Как обновлять в Word: правьте ячейку в Table A -> Ctrl+A -> F9.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from markush_kit.registry import TerminologyRegistry
from markush_kit import summary_gen
from markush_kit.docx_links import build_docx, check_docx


def rebuild(reg, out_dir, note=None):
    md_path = os.path.join(out_dir, "summary_section.md")
    with open(md_path, encoding="utf-8") as f:
        md = f.read()
    docx_path = os.path.join(out_dir, "patent_summary.docx")
    default_note = ("ПИЛОТ ДИНАМИЧЕСКИХ ССЫЛОК. Термин в тексте — поле REF на закладку в Annex A. "
                    "Правка в Annex A -> Ctrl+A -> F9 обновляет все упоминания в документе.")
    build_docx(reg, md, docx_path, title="SUMMARY (draft)", note=note or default_note, base_dir=out_dir)
    # пересобрать и filled-предпросмотр
    filled, unresolved = summary_gen.resolve_tokens(md, reg)
    with open(os.path.join(out_dir, "summary_section_filled.md"), "w", encoding="utf-8") as f:
        f.write(filled)
    return docx_path, unresolved


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="out")
    ap.add_argument("--registry", default=None)
    ap.add_argument("--edit", action="append", default=[], help="ID.field=value — правка с сохранением (manual)")
    ap.add_argument("--revert", action="append", default=[], help="ID — убрать ручные правки записи")
    ap.add_argument("--check", action="store_true", help="проверить ссылки в docx")
    args = ap.parse_args()

    out_dir = args.out
    reg_path = args.registry or os.path.join(out_dir, "registry.json")
    reg = TerminologyRegistry(reg_path)

    # --- правки ---
    changed = False
    for spec in args.edit:
        try:
            eid, rest = spec.split(".", 1)
            field, value = rest.split("=", 1)
            e = reg.set_manual(eid.strip(), field.strip(), value.strip())
            n_uses = count_uses(out_dir, e["id"])
            print(f"[D] правка: {eid}.{field} = {value}  (использований в тексте: ~{n_uses})")
            changed = True
        except Exception as ex:
            print(f"[D] ! не удалось --edit {spec}: {ex}")
    for eid in args.revert:
        e = reg.get_by_id(eid.strip())
        if e and "manual" in e:
            e["manual"] = {}
            print(f"[D] ручные правки {eid} сняты (следующая регенерация шага B вернёт автозначения)")
            changed = True

    if changed:
        reg.save(reg_path)

    # --- пересборка ---
    docx_path, unresolved = rebuild(reg, out_dir)
    print(f"[D] собран: {docx_path} | нерешённых токенов: {len(unresolved)}")

    # --- проверка ---
    chk = check_docx(docx_path, reg)
    print(f"[D] ссылки: закладок={chk['n_bookmarks']}, REF-полей={chk['n_refs']}, битых={len(chk['broken_refs'])}")
    if chk["broken_refs"]:
        print(f"[D] ! битые ссылки: {chk['broken_refs'][:5]}")

    if args.check:
        print(json.dumps(chk, ensure_ascii=False, indent=2))


def count_uses(out_dir, eid):
    try:
        with open(os.path.join(out_dir, "summary_report.json"), encoding="utf-8") as f:
            rep = json.load(f)
        return rep.get("token_usage", {}).get(eid, {}).get("total", 0)
    except Exception:
        return "?"


if __name__ == "__main__":
    main()
