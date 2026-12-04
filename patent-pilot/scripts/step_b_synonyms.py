#!/usr/bin/env python3
"""Шаг B: фрагменты -> словарь синонимов (terminology registry).

Использование:
    python scripts/step_b_synonyms.py --markush out/markush.json --out out [--offline]

Выход:
    out/registry.json          — реестр терминов (единственный источник правды)
    out/figs/structures/*.png  — структура каждого фрагмента
    out/tables/synonyms.csv    — таблица словаря
    out/name_cache.json        — кэш онлайн-имён (PubChem/Cactus)

Важно: ручные правки в registry.json (поле manual) переживают регенерацию.
Имена без лицензии: встроенный словарь -> PubChem -> NCI Cactus -> формула.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from markush_kit.registry import TerminologyRegistry
from markush_kit.synonyms import NameCache, name_fragment, cap_fragment
from markush_kit import drawing


def x_values_text(values: dict, sub_atoms: dict) -> str:
    """{'N': [...], 'C': [...]} -> 'N or CH' (C с pendant -> CR)."""
    parts = []
    for sym in sorted(values, key=lambda s: (s != "N", s)):
        if sym == "C":
            parts.append("CR" if sub_atoms.get("C") or sub_atoms.get("*") else "CH")
        else:
            parts.append(sym)
    return " or ".join(parts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--markush", default="out/markush.json")
    ap.add_argument("--out", default="out")
    ap.add_argument("--offline", action="store_true", help="не ходить в сеть (builtin/формулы)")
    ap.add_argument("--set", action="append", default=[],
                    help="ручная правка реестра: --set F-0001.name_en=methyl_group (переживает регенерацию)")
    args = ap.parse_args()

    with open(args.markush, encoding="utf-8") as f:
        mk = json.load(f)

    reg_path = os.path.join(args.out, "registry.json")
    reg = TerminologyRegistry(reg_path)  # подхватит существующий (stable ID + manual)
    cache = NameCache(os.path.join(args.out, "name_cache.json"))
    structs_dir = os.path.join(args.out, "figs", "structures")
    os.makedirs(structs_dir, exist_ok=True)

    online = not args.offline
    n_online = 0

    def draw_struct(e):
        png = os.path.join("figs", "structures", f"{e['id']}.png")
        path = os.path.join(args.out, png)
        if drawing.smiles_png(e["smiles"], path, size=(280, 230)):
            e["png"] = png

    # --- слоты B/Rb: key -> label ---
    slot_of = {}
    for kind in ("B", "Rb"):
        for label, sd in (mk["variables"].get(kind) or {}).items():
            if not sd:
                continue
            for v in sd["values"]:
                slot_of[v["key"]] = label

    # --- 1. заместители ---
    for f in mk["fragments"]:
        if f["kind"] != "substituent":
            continue
        info = name_fragment(f["smiles"], "substituent", cache, online=online)
        if info["name_source"] in ("pubchem", "cactus"):
            n_online += 1
        var_label = ""
        for r in f["roles"]:
            if r.startswith("pendant") and "|R" in r:
                var_label = r.split("|")[1]
        e = reg.upsert(
            "substituent",
            f["key"],
            smiles=f["smiles"],
            mols=f["mols"],
            roles=f["roles"],
            label=var_label,
            name_en=info["name_en"],
            synonyms=info["synonyms"],
            formula_text=info["formula_text"],
            molecular_formula=info["molecular_formula"],
            iupac=info["iupac"],
            name_source=info["name_source"],
        )
        if e.get("name_en"):
            e["definition"] = f"{e['name_en']}" + (f" ({e['formula_text']})" if e.get("formula_text") else "")
        draw_struct(e)

    # --- 2. модули (в т.ч. значения слотов B/Rb) ---
    for f in mk["fragments"]:
        if f["kind"] != "module":
            continue
        info = name_fragment(f["smiles"], "module", cache, online=online)
        if info["name_source"] in ("pubchem", "cactus"):
            n_online += 1
        e = reg.upsert(
            "module",
            f["key"],
            smiles=f["smiles"],
            mols=f["mols"],
            roles=f["roles"],
            label=slot_of.get(f["key"], ""),
            name_en=info["name_en"],
            synonyms=info["synonyms"],
            formula_text=info["formula_text"],
            molecular_formula=info["molecular_formula"],
            iupac=info["iupac"],
            name_source=info["name_source"],
        )
        if not e.get("name_en") or e["name_source"] == "formula":
            # модуль без имени: маркируем как «Module colN» — пользователь переименует
            col = next((r.split("_col")[1].split("|")[0] for r in f["roles"] if r.startswith("module_col")), "?")
            e["name_en"] = e.get("name_en") or f"ring module (col {col})"
        draw_struct(e)

    # --- 3. линкеры ---
    for f in mk["fragments"]:
        if f["kind"] != "linker":
            continue
        info = name_fragment(f["smiles"], "linker", cache, online=online)
        e = reg.upsert(
            "linker", f["key"], smiles=f["smiles"], mols=f["mols"], roles=f["roles"],
            label="", name_en=info["name_en"], synonyms=info["synonyms"],
            formula_text=info["formula_text"], molecular_formula=info["molecular_formula"],
            iupac=info["iupac"], name_source=info["name_source"],
        )
        draw_struct(e)

    # --- 4. X-переменные ---
    for label, xv in (mk["variables"].get("X") or {}).items():
        key = f"XVAR|{label}"
        vtext = x_values_text(xv["values"], xv.get("sub_atoms") or {})
        counts = {k: len(v) for k, v in xv["values"].items()}
        reg.upsert(
            "atom_value", key, smiles="", mols=[], roles=[f"xvar_col{xv['column']}"],
            label=label, name_en=vtext, values_text=vtext, value_counts=counts,
            synonyms=[f"ring atom position {label}"], formula_text="",
            iupac="", name_source="data", definition=f"{label} is {vtext}",
        )

    # --- 5. R-переменные (описание самой переменной) ---
    for label, rv in (mk["variables"].get("R") or {}).items():
        key = f"RVAR|{label}"
        val_keys = sorted(rv["values"].keys())
        reg.upsert(
            "atom_value", key, smiles="", mols=[], roles=[f"rvar_col{rv['column']}"],
            label=label, name_en=label, values=val_keys,
            synonyms=[f"substituent variable {label}"], formula_text="",
            iupac="", name_source="data", definition=f"{label} is a substituent (see values)",
        )

    # --- 6. альтернативные ядра ---
    for c in mk["columns"]:
        for a in c.get("alt_core_modules", []):
            info = name_fragment(a["smiles"], "alt_core", cache, online=online)
            e = reg.upsert(
                "alt_core", a["key"], smiles=a["smiles"], mols=a["mols"],
                roles=["alternative_core"], label="",
                name_en=info["name_en"] or "alternative core module",
                synonyms=info["synonyms"], formula_text=info["formula_text"],
                molecular_formula=info["molecular_formula"], iupac=info["iupac"],
                name_source=info["name_source"],
            )
            draw_struct(e)

    # --- 7. формулы (FRM-####): схема каждой формулы доступна токенам {{FRM-0001:image}}
    formulas_path = os.path.join(args.out, "formulas.json")
    if os.path.exists(formulas_path):
        with open(formulas_path, encoding="utf-8") as f:
            fj = json.load(f)
        for fr in fj.get("formulas", []):
            e = reg.upsert(
                "formula", f"FORMULA|{fr['num']}",
                smiles=(fr.get("template") or {}).get("smiles", ""),
                mols=fr.get("mols", []), roles=[fr.get("role", "formula")],
                label=fr["label"], name_en=fr["label"],
                png=fr.get("image", ""), name_source="data",
                definition=f"{fr['label']} — {fr.get('role', '')} ({len(fr.get('mols', []))} molecules)",
            )
            if e.get("png") and os.path.exists(os.path.join(args.out, e["png"])):
                pass  # картинка уже на месте (шаг A)
            else:
                e["png"] = fr.get("image", "")
        # Y-переменные отдельного genus
        y_seen = set()
        for fr in fj.get("formulas", []):
            for yv in fr.get("y_vars", []):
                if yv["label"] in y_seen:
                    continue
                y_seen.add(yv["label"])
                reg.upsert(
                    "atom_value", f"YVAR|{yv['label']}", smiles="", mols=[],
                    roles=["yvar"], label=yv["label"],
                    name_en=yv["data_values_text"], values_text=yv["data_values_text"],
                    wide_list=yv.get("wide_list")
                        or (fj.get("config", {}) or {}).get("y_wide_list", ""),
                    synonyms=[f"core ring atom variable {yv['label']}"], formula_text="",
                    iupac="", name_source="data",
                    definition=f"{yv['label']} is {yv['data_values_text']}",
                )
        # R-переменные патентного блока C(R8)(R9) — стиль WO 2023/083285
        rv_seen = set()
        for fr in fj.get("formulas", []):
            rb = fr.get("rvar_block")
            if not rb:
                continue
            for lbl in rb["labels"]:
                if lbl in rv_seen:
                    continue
                rv_seen.add(lbl)
                reg.upsert(
                    "atom_value", f"RVAR|{lbl}", smiles="", mols=[],
                    roles=["rvar_patent_block"], label=lbl,
                    name_en=lbl, values_text="",
                    definition=rb.get("standard_list", ""),
                    synonyms=[f"patent-style ring-closure variable {lbl}"], formula_text="",
                    iupac="", name_source="data",
                )

    # --- 8. молекулы ---
    for row in mk["molecules"]:
        # smiles берём из fragments (kind=compound)
        pass
    for f in mk["fragments"]:
        if f["kind"] != "compound":
            continue
        info = name_fragment(f["smiles"], "compound", cache, online=online)
        if info["name_source"] in ("pubchem", "cactus"):
            n_online += 1
        label = f["mols"][0] if f["mols"] else ""
        reg.upsert(
            "compound", f["key"], smiles=f["smiles"], mols=f["mols"], roles=["input_molecule"],
            label=label, name_en=info["name_en"] or label, synonyms=info["synonyms"],
            formula_text=info["formula_text"], molecular_formula=info["molecular_formula"],
            iupac=info["iupac"], name_source=info["name_source"],
        )

    # --- 8. ядро ---
    tpl = mk["template"]
    reg.upsert(
        "core", "CORE|1", smiles=tpl["smiles"], mols=[mk["representative"]["label"]],
        roles=["markush_core"], label="Formula I",
        name_en="Markush core (Formula I)", synonyms=["core scaffold", "Formula I"],
        formula_text="", iupac="", name_source="data",
        png="figs/core_markush.png",
        definition="the compound having the structure of Formula (I)",
    )

    # --- ручные правки из CLI (переживают регенерацию: пишутся в manual) ---
    for spec in args.set:
        try:
            eid, rest = spec.split(".", 1)
            field, value = rest.split("=", 1)
            reg.set_manual(eid.strip(), field.strip(), value.strip())
            print(f"[B] manual: {eid.strip()}.{field.strip()} = {value.strip()}")
        except Exception as ex:
            print(f"[B] ! не удалось применить --set {spec}: {ex}")

    reg.save(reg_path)

    # --- таблицы ---
    import pandas as pd

    df = reg.to_dataframe()
    tables = os.path.join(args.out, "tables")
    os.makedirs(tables, exist_ok=True)
    df.to_csv(os.path.join(tables, "synonyms.csv"), index=False)
    df[df["kind"].isin(["substituent", "linker"])].to_csv(os.path.join(tables, "substituent_dictionary.csv"), index=False)
    df[df["kind"] == "module"].to_csv(os.path.join(tables, "module_dictionary.csv"), index=False)

    print(f"[B] записей в реестре: {len(reg.entries)}")
    print(f"[B] имён из онлайн-сервисов: {n_online} (кэш: {args.out}/name_cache.json)")
    for e in reg.entries:
        if e["kind"] in ("substituent", "module", "alt_core"):
            print(f"    {e['id']:9s} {e.get('label',''):3s} {str(e.get('name_en'))[:45]:45s} {e.get('formula_text',''):10s} [{e.get('name_source','')}]")
    print(f"[B] готово: {reg_path}")


if __name__ == "__main__":
    main()
