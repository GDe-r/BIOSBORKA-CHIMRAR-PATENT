#!/usr/bin/env python3
"""Шаг C: генерация секции SUMMARY.

Использование:
    python scripts/step_c_summary.py --markush out/markush.json --registry out/registry.json --out out
    python scripts/step_c_summary.py ... --llm ollama          # LLM-шлифовка через Ollama
    python scripts/step_c_summary.py ... --llm zai             # LLM через z-ai CLI (песочница)
    python scripts/step_c_summary.py ... --llm openai         # OpenAI-совместимый endpoint
    python scripts/step_c_summary.py ... --notes "Записка Биолога.docx"  # записка биолога -> контекст

Выход:
    out/summary_section.md          — текст с плейсхолдерами {{id:field}} (источник для шага D)
    out/summary_section_filled.md   — предпросмотр с подставленными значениями
    out/summary_report.json         — отчёт валидации + карта использования токенов
    out/summary_config.json         — редактируемые настройки (мишень, заболевания...)

LLM без лицензии: --llm ollama (локально, ollama pull llama3.1) или --llm openai
(любой OpenAI-совместимый сервер: LM Studio, vLLM, llama.cpp). По умолчанию —
детерминированный режим (без LLM, максимальная точность).
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from markush_kit.registry import TerminologyRegistry
from markush_kit import summary_gen
from markush_kit.llm_backend import make_backend, LLMError


# элементы структуры SUMMARY патента-образца WO 2023/083285 (в образце —
# ингибиторы USP1; описания относятся к СТРУКТУРЕ образца, а не к текущему
# проекту — текущий проект может иметь другую мишень/направленность)
PATENT_REFERENCE_ELEMENTS = [
    ("intro", "вводный абзац: потребность + преимущества", "[0003]"),
    ("formula_genus", "Formula (I): широкий genus + полный wherein", "[0004]"),
    ("formula_second", "Formula (I): вторая редакция (соль, сужение)", "[0005]"),
    ("subgenus", "Formula (Ia)/(Ib)...: subgenus с зафиксированным модулем", "[0006]-[0007]"),
    ("separate_genus", "Formula (II'): отдельный genus, другое ядро + провизо", "[0008]"),
    ("narrow_chain", "лестница узких формул IIa, IIa-1, ...", "[0011]-[0022]"),
    ("composition", "фармацевтическая композиция", "[0024]"),
    ("method_modulating", "метод модуляции мишени (в образце: USP1)", "[0025]"),
    ("method_inhibiting", "метод ингибирования мишени (в образце: USP1)", "[0026]"),
    ("method_dna_repair", "метод ингибирования/снижения репарации ДНК (биология образца; у нас — только при репарационном контексте проекта)", "[0027]"),
    ("method_treating", "метод лечения заболевания, связанного с мишенью", "[0028]-[0029]"),
    ("method_cancer_list", "метод лечения главного заболевания + список (в образце: рак)", "[0030]"),
    ("cancer_embodiments", "embodiments по подтипам заболевания (в образце: BRCA1/2, дефицит репарации)", "[0031]"),
]

_PATENT_MD_CHECKS = {
    "intro": lambda md: "unmet need" in md and "advantages" in md,
    "formula_genus": lambda md: "structure of Formula (I)" in md and "wherein" in md,
    "formula_second": lambda md: "second aspect" in md or "remaining variables are as defined above" in md,
    "subgenus": lambda md: "having the structure of Formula (Ia)" in md,
    "separate_genus": lambda md: "Formula (II\u2032" in md,
    "narrow_chain": lambda md: "Formula (IIa-1" in md or "Formula (IIb" in md,
    "composition": lambda md: "pharmaceutical composition comprising" in md,
    "method_modulating": lambda md: "method of modulating" in md,
    "method_inhibiting": lambda md: "method of inhibiting" in md,
    "method_dna_repair": lambda md: "DNA repair activity" in md,
    "method_treating": lambda md: "method of treating" in md,
    "method_cancer_list": lambda md: ("selected from the group consisting of" in md)
                                      or ("In some embodiments, the cancer is" in md),
    "cancer_embodiments": lambda md: "BRCA" in md,
}


def build_patent_comparison(md: str, formulas, bio: dict) -> dict:
    """Чек-лист соответствия структуры SUMMARY патенту-образцу."""
    rows = []
    for key, desc, ref in PATENT_REFERENCE_ELEMENTS:
        check = _PATENT_MD_CHECKS.get(key)
        present = bool(check and check(md))
        rows.append({"element": key, "description": desc, "patent_ref": ref, "present": present})
    n_formulas = len((formulas or {}).get("formulas", []))
    bio_used = bool(bio and bio.get("has_bio_data"))
    n_match = sum(1 for r in rows if r["present"])
    md_table = [
        "# Сравнение с патентом-образцом WO 2023/083285 (SUMMARY)",
        "",
        f"Соответствие структуре: **{n_match}/{len(rows)}** элементов патента присутствуют.",
        "",
        f"- Формул в лестнице (из данных): {n_formulas} — в патенте-образце 19 + (VI) "
        "(у патента свои данные; у нас своя лестница, построенная по SDF).",
        f"- Био-контекст из записки биолога: {'используется' if bio_used else 'нет'}.",
        "",
        "| Элемент | Патент-образец | В нашем SUMMARY |",
        "|---|---|---|",
    ]
    for r in rows:
        md_table.append(f"| {r['description']} | {r['patent_ref']} | {'да' if r['present'] else 'НЕТ'} |")
    md_out = "\n".join(md_table) + "\n"
    return {
        "reference": "WO 2023/083285 (SMALL MOLECULE INHIBITORS OF USP1 AND USES THEREOF), SUMMARY pp. 2-19",
        "n_elements": len(rows),
        "n_present": n_match,
        "elements": rows,
        "n_formulas_ours": n_formulas,
        "n_formulas_patent": 20,
        "bio_notes_used": bio_used,
        "md": md_out,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--markush", default="out/markush.json")
    ap.add_argument("--registry", default="out/registry.json")
    ap.add_argument("--formulas", default="out/formulas.json")
    ap.add_argument("--out", default="out")
    ap.add_argument("--llm", default="none", help="none | ollama | zai | openai "
                    "(ollama/zai/openai: LLM пишет био-блок [0024]-[0031] из записки "
                    "биолога + шлифует вводный абзац; валидатор сверяет с белым списком)")
    ap.add_argument("--notes", default="",
                    help="записка биолога (.docx/.txt/.md): факты о тестах -> вводный абзац и методы")
    args = ap.parse_args()

    with open(args.markush, encoding="utf-8") as f:
        mk = json.load(f)
    reg = TerminologyRegistry(args.registry)
    formulas = None
    if os.path.exists(args.formulas):
        with open(args.formulas, encoding="utf-8") as f:
            formulas = json.load(f)

    # конфиг (сохраняем/читаем)
    cfg_path = os.path.join(args.out, "summary_config.json")
    config = dict(summary_gen.DEFAULT_CONFIG)
    if os.path.exists(cfg_path):
        with open(cfg_path, encoding="utf-8") as f:
            config.update(json.load(f))
    else:
        with open(cfg_path, "w", encoding="utf-8") as f:
            json.dump(config, f, ensure_ascii=False, indent=2)

    # --- записка биолога: факты о тестах -> вводный абзац, методы, embodiments ---
    bio = {}
    if args.notes:
        from markush_kit import bio_notes

        try:
            bio = bio_notes.parse_notes(args.notes)
            config["bio"] = {k: v for k, v in bio.items() if k != "text"}
            # распознанная мишень/направленность — в конфиг (summary_config.json
            # информативен; зашитых значений нет)
            if bio.get("target"):
                config["target"] = bio["target"]
            if bio.get("disease_focus"):
                config["disease_focus"] = bio["disease_focus"]
            print(f"[C] записка биолога: {bio['source_file']} | линии: {bio['cell_lines']} | "
                  f"референс: {bio['reference_inhibitor'] or '-'}")
        except Exception as e:
            print(f"[C] ! не удалось прочитать записку ({e}); SUMMARY без био-контекста")
    elif "bio" in config:
        bio = config["bio"]  # уже сохранённый контекст

    # --- свойства SDF -> направленность (универсально, пересчитываем всегда):
    # «Nitrile-containing antiviral compounds» -> лечение вирусных инфекций.
    # Мишень при этом НЕ выдумывается. Если есть записка с заболеваниями,
    # её заболевания главнее; SDF-фокус остаётся fallback'ом метода лечения.
    props = (mk or {}).get("sdf_props") or {}
    if props:
        from markush_kit.bio_notes import focus_from_sdf_props

        focus = focus_from_sdf_props(props)
        if focus:
            config["sdf_focus"] = focus
            if bio and bio.get("has_bio_data"):
                print(f"[C] био-контекст из свойств SDF: {props.get('Title', '')!r} -> "
                      f"фокус: {focus['disease']} (записка биолога главнее)")
            else:
                print(f"[C] био-контекст из свойств SDF: {props.get('Title', '')!r} -> "
                      f"лечение: {focus['disease']} (мишень не указана — не выдумываем)")
    if "sdf_focus" not in config and not (bio and bio.get("has_bio_data")):
        print("[C] био-контекст не передан (нет --notes, свойства SDF молчат) — "
              "нейтральные методы лечения без названия мишени")

    # конфиг (включая bio-контекст) сохраняем: ноутбуки и повторные запуски
    # получают ту же фактуру без явного --notes
    with open(cfg_path, "w", encoding="utf-8") as f:
        json.dump(config, f, ensure_ascii=False, indent=2)

    # --- детерминированный черновик ---
    result = summary_gen.build_summary(mk, reg, config, formulas=formulas)
    md = result["md"]

    # обязательные записи: все переменные + формулы
    required = [e["id"] for e in reg.entries if e["kind"] in ("atom_value",)]

    report = {"deterministic": summary_gen.validate_summary(md, reg, required)}

    # --- LLM: сначала ГЕНЕРАЦИЯ био-блока [0024]-[0031] из записки биолога,
    # затем шлифовка вводного абзаца (полируется только проза; wherein-определения
    # и таблицы остаются строго детерминированными)
    llm_used = False
    if args.llm and args.llm not in ("none", "offline"):
        try:
            from markush_kit.bio_notes import notes_for_llm

            notes_block = notes_for_llm(bio) if bio else ""
            backend = make_backend(args.llm)

            # 1) био-аспекты [0024]-[0031]: модель ПИШЕТ блок по фактам записки
            #    (белый список: клеточные линии, ракки, биомаркеры; ML-323 запрещён)
            aspects_generated = False
            if bio and bio.get("has_bio_data"):
                md, asp_report = summary_gen.llm_write_aspects(backend, md, bio, config)
                report["llm_aspects"] = {
                    k: v for k, v in asp_report.items() if k != "backend_paragraphs"}
                if asp_report.get("status") == "generated":
                    aspects_generated = True
                    llm_used = True
                    print(f"[C] LLM-аспекты [0024]-[0031]: сгенерированы из записки биолога "
                          f"({asp_report.get('n_paragraphs')} параграфов, валидатор ОК)")
                else:
                    print(f"[C] LLM-аспекты: {asp_report.get('status')}"
                          + (f" ({'; '.join(asp_report.get('problems', [])[:2])})" if asp_report.get('problems') else "")
                          + " — оставлен детерминированный блок")

            # 2) шлифовка вводного абзаца (+ методов, если аспекты не генерировались)
            polished, sec_report = summary_gen.llm_polish_sections(
                backend, md, notes_block=notes_block, polish_methods=not aspects_generated)
            changed = polished != md
            check = summary_gen.validate_llm_output(md, polished, reg) if changed else {"ok": True}
            if changed and check["ok"]:
                md = polished
                llm_used = True
                report["llm"] = {"backend": args.llm, "ok": True, "sections": sec_report}
            else:
                report["llm"] = {"backend": args.llm, "ok": False,
                                 "sections": sec_report,
                                 "problems": check.get("problems", [])}
                print(f"[C] ! LLM-блоки отбракованы валидатором, использую детерминированный черновик")
        except LLMError as e:
            report["llm"] = {"backend": args.llm, "ok": False, "error": str(e)}
            print(f"[C] ! LLM недоступна: {e}")

    # --- выходы ---
    with open(os.path.join(args.out, "summary_section.md"), "w", encoding="utf-8") as f:
        f.write(md)
    filled, unresolved = summary_gen.resolve_tokens(md, reg)
    with open(os.path.join(args.out, "summary_section_filled.md"), "w", encoding="utf-8") as f:
        f.write(filled)
    report["unresolved_tokens"] = unresolved
    report["llm_used"] = llm_used

    # карта использования токенов (для динамических ссылок шага D)
    usage = {}
    for tok, n in result["tokens"].items():
        eid = tok[2:].split(":", 1)[0]
        usage.setdefault(eid, {"tokens": [], "total": 0})
        usage[eid]["tokens"].append(tok)
        usage[eid]["total"] += n
    report["token_usage"] = usage

    # цепочка формул в отчёт (для дашборда/проверки)
    if formulas:
        report["formulas"] = [
            {"id": fr["id"], "label": fr["label"], "role": fr.get("role", ""),
             "variables": fr.get("variables", []), "n_mols": len(fr.get("mols", []))}
            for fr in formulas.get("formulas", [])
        ]

    # --- сравнение с патентом-образцом WO 2023/083285 (структура SUMMARY) ---
    report["patent_reference"] = build_patent_comparison(md, formulas, bio)
    with open(os.path.join(args.out, "patent_comparison.md"), "w", encoding="utf-8") as f:
        f.write(report["patent_reference"]["md"])
    report["patent_reference"] = {k: v for k, v in report["patent_reference"].items() if k != "md"}
    if bio:
        report["bio_notes"] = {k: v for k, v in bio.items() if k != "text"}

    with open(os.path.join(args.out, "summary_report.json"), "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)

    n_tok = sum(result["tokens"].values())
    print(f"[C] параграфов: {md.count('['):04d} | токенов: {n_tok} | уникальных записей: {len(usage)}")
    print(f"[C] валидация: ok={report['deterministic']['ok']} problems={report['deterministic']['problems'][:3]}")
    print(f"[C] LLM: {'использована (' + args.llm + ')' if llm_used else 'не использована (детерминированный режим)'}")
    print(f"[C] готово: out/summary_section.md (+ _filled.md, summary_report.json)")


if __name__ == "__main__":
    main()
