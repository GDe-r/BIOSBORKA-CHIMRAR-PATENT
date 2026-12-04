#!/usr/bin/env python3
"""Шаг B2: проверка фрагментов по молекулам SDF + автоправка сломанных.

Использование:
    python scripts/step_b2_verify.py --sdf data/ISM_mols.sdf --out out
    python scripts/step_b2_verify.py ... --offline          # без PubChem/Cactus
    python scripts/step_b2_verify.py ... --selftest         # + тест правки (ломаем чиним)

Для каждого фрагмента реестра (F-####/MOD-####/LNK-####/ACORE-####):
  * substructure-поиск по всем молекулам, из которых он получен;
  * не нашёлся -> фрагмент записан неверно -> правка: молекула-источник
    растащивается классической декомпозицией RDKit (BRICS/Murcko/spine),
    ищется кусок, отвечающий за сломанный фрагмент (простое пересечение
    атомов), делается SMILES, имя/синонимы берутся в PubChem/Cactus;
  * правка пишется в registry.json (ID стабилен), PNG перерисовывается.

Выход:
    out/fragment_verification.json — отчёт для дашборда
    out/tables/verification.csv    — таблица проверки
    out/registry.json              — обновлённый реестр (+verified/+repair)
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from markush_kit.registry import TerminologyRegistry
from markush_kit.synonyms import NameCache
from markush_kit.verify_fragments import (
    load_sdf_mols,
    selftest,
    verify_registry,
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf", default="data/ISM_mols.sdf")
    ap.add_argument("--markush", default="out/markush.json")
    ap.add_argument("--registry", default="out/registry.json")
    ap.add_argument("--out", default="out")
    ap.add_argument("--offline", action="store_true", help="не ходить в PubChem/Cactus")
    ap.add_argument("--selftest", action="store_true",
                    help="тест контура правки: сломать фрагмент -> поймать -> починить")
    args = ap.parse_args()

    mols = load_sdf_mols(args.sdf)
    print(f"[B2] молекул из SDF: {len(mols)}")

    with open(args.markush, encoding="utf-8") as f:
        markush = json.load(f)
    reg = TerminologyRegistry(args.registry)
    cache = NameCache(os.path.join(args.out, "name_cache.json"))

    from markush_kit import drawing

    def draw_struct(e):
        png = os.path.join("figs", "structures", f"{e['id']}.png")
        if drawing.smiles_png(e["smiles"], os.path.join(args.out, png), size=(280, 230)):
            e["png"] = png

    report = verify_registry(reg, mols, markush, cache,
                             online=not args.offline, draw_struct=draw_struct)

    # --- selftest: доказательство, что контур правки работает ---
    if args.selftest:
        st = selftest(mols, markush, cache, online=not args.offline)
        report["selftest"] = st
        tag = "OK" if st.get("ok") else "FAIL"
        print(f"[B2] selftest [{tag}]: сломан {st.get('corrupted_to')!r} -> "
              f"починен в {st.get('repaired_to')!r} (источник {st.get('source_mol')})")

    reg.save(args.registry)

    # --- таблица ---
    import pandas as pd

    rows = []
    for r in report["fragments"]:
        rows.append({
            "id": r["id"], "kind": r["kind"], "name": r["name"], "key": r["key"],
            "status": r["status"], "matched": f"{r['matched']}/{r['n_mols']}",
            "repair_source_mol": (r.get("repair") or {}).get("source_mol", ""),
            "repair_fixed_key": (r.get("repair") or {}).get("fixed_key", ""),
            "repair_name_source": (r.get("repair") or {}).get("name_source", ""),
        })
    tables = os.path.join(args.out, "tables")
    os.makedirs(tables, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(tables, "verification.csv"), index=False)

    out_path = os.path.join(args.out, "fragment_verification.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)

    s = report["summary"]
    print(f"[B2] фрагментов: {s['total']} | ok: {s['ok']} | починено: {s['repaired']} | сломано: {s['failed']}")
    for rep in report["repairs"]:
        print(f"    {rep['id']}: {rep['broken_key']!r} -> {rep['fixed_key']!r} "
              f"(источник {rep['source_mol']}, имя: {rep.get('name_source')})")
    print(f"[B2] готово: {out_path}")


if __name__ == "__main__":
    main()
