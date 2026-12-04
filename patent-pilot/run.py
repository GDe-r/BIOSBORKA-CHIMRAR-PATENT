#!/usr/bin/env python3
"""Patent Pilot v3 — одна команда: папка проекта -> 4 секции патента.

    python run.py --project <папка материалов> --out results
    python run.py --project <папка> --out results --llm ollama
    python run.py --sdf data/ISM_mols.sdf --notes "data/Записка_биолога.docx" --out results
        (легаси-режим v2: SDF + записка биолога)

Что получается в results/ (см. README.md):

    patent_summary.docx                секция SUMMARY (формулы картинками)
    patent_detailed_description.docx   секция DETAILED DESCRIPTION
    patent_examples.docx               секция EXAMPLES (синтезы+бионика+PK)
    patent_claims.docx                 секция CLAIMS (с валидацией и аудитом)
    patent_summary_linked.docx         SUMMARY с REF-ссылками (пилот динамич. ссылок)
    fragment_registry.docx / terms_registry.csv   реестр терминов
    manifest.json / rules.json         карта проекта + правила руководителя
    claims_report.json                 отчёт по пунктам (evidence, аудит, варнинги)
    dashboard/index.html               статический дашборд всего прогона
    + figs/, tables/, *.md, *.json     все промежуточные артефакты шагов

Порядок секций — как в ТЗ: Summary -> Detailed Description -> Examples ->
Claims, каждая следующая может использовать предыдущие. Внутренние коды
проекта (напр. ISM0247) в публичные тексты не выводятся (если правила
руководителя это требуют) — вместо них «Example N».

Опции:
    --project DIR       папка материалов (SDF + docx + xlsx; см. README)
    --sdf / --notes     легаси-режим v2 без сканирования папки
    --out DIR           каталог результатов (по умолчанию results)
    --llm none|ollama|openai|zai   LLM для скана/климов/шлифовки
    --offline           без PubChem/NCI Cactus
    --skip-dashboard    не собирать dashboard/index.html
    --sections LIST     какие секции собирать: summary,desc,examples,claims
                        (по умолчанию все; A/B/B2 всегда)
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import re
import shutil
import subprocess
import sys
import time

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable


class Tee:
    def __init__(self, log_path: str):
        self.log = open(log_path, "w", encoding="utf-8")

    def say(self, msg: str = ""):
        print(msg, flush=True)
        self.log.write(msg + "\n")
        self.log.flush()

    def close(self):
        self.log.close()


def run_step(tee: Tee, title: str, script: str, args: list[str],
             log_to: str | None = None) -> str:
    tee.say("")
    tee.say("=" * 78)
    tee.say(f"[{title}] python scripts/{os.path.basename(script)} {' '.join(args)}")
    tee.say("=" * 78)
    t0 = time.time()
    proc = subprocess.run(
        [PY, script] + args,
        cwd=REPO_ROOT, capture_output=True, text=True,
        encoding="utf-8", errors="replace",
    )
    out = (proc.stdout or "") + (("\n[stderr]\n" + proc.stderr) if proc.stderr.strip() else "")
    tee.say(out.rstrip())
    dt = time.time() - t0
    if proc.returncode != 0:
        tee.say(f"[{title}] ОШИБКА (код {proc.returncode}, {dt:.1f} c) — конвейер остановлен")
        raise SystemExit(proc.returncode)
    tee.say(f"[{title}] ok ({dt:.1f} c)")
    if log_to:
        with open(log_to, "w", encoding="utf-8") as f:
            f.write(f"# {title} — {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write(f"# команда: python scripts/{os.path.basename(script)} {' '.join(args)}\n\n")
            f.write(out)
    return out


# --------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project", default="", help="папка материалов проекта (SDF+docx+xlsx)")
    ap.add_argument("--sdf", default="", help="легаси: SDF с молекулами")
    ap.add_argument("--notes", default="", help="легаси: записка биолога .docx/.txt/.md")
    ap.add_argument("--out", default="results", help="каталог результатов")
    ap.add_argument("--llm", default="none", help="none | ollama | openai | zai")
    ap.add_argument("--offline", action="store_true")
    ap.add_argument("--profile", default="patent-module")
    ap.add_argument("--anchor", type=int, default=None)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--edit", action="append", default=[])
    ap.add_argument("--skip-dashboard", action="store_true")
    ap.add_argument("--sections", default="summary,desc,examples,claims",
                    help="секции через запятую: summary,desc,examples,claims")
    args = ap.parse_args()

    # --- режим: проект или легаси
    if args.project:
        project_dir = os.path.abspath(args.project)
        if not os.path.isdir(project_dir):
            raise SystemExit(f"не найден каталог проекта: {project_dir}")
        mode = "project"
    elif args.sdf:
        mode = "legacy"
    else:
        raise SystemExit("укажите --project <папка> или --sdf <файл> (см. --help)")

    out_dir = os.path.abspath(args.out)
    os.makedirs(out_dir, exist_ok=True)
    tee = Tee(os.path.join(out_dir, "run.log"))
    t_start = time.time()
    sections = [s.strip() for s in args.sections.split(",") if s.strip()]

    tee.say("Patent Pilot v3 — полный прогон конвейера (4 секции патента)")
    tee.say(f"дата:     {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    tee.say(f"режим:    {mode}" + (f" ({args.project})" if mode == "project" else ""))
    tee.say(f"каталог:  {out_dir}")
    tee.say(f"python:   {PY}")
    tee.say(f"LLM:      {args.llm}, секции: {', '.join(sections)}")

    scripts = os.path.join(REPO_ROOT, "scripts")
    offline = ["--offline"] if args.offline else []
    llm = args.llm if args.llm != "none" else "none"

    # ================================================= 0. скан проекта
    sdf = ""
    notes = ""
    manifest = {}
    if mode == "project":
        run_step(tee, "0. Скан проекта", os.path.join(scripts, "step_0_scan.py"),
                 ["--project", project_dir, "--out", out_dir] +
                 (["--llm", llm] if llm != "none" else []))
        with open(os.path.join(out_dir, "manifest.json"), encoding="utf-8") as f:
            manifest = json.load(f)
        sdf = manifest.get("main_sdf", "")
        if not sdf or not os.path.exists(sdf):
            raise SystemExit("в папке проекта не найден SDF — конвейер не может продолжить")
        tee.say(f"[0] используем SDF: {sdf} ({len(manifest.get('sdf_codes', []))} кодов)")
        # собранная «записка биолога» из био-файлов проекта -> для шага C
        notes = _synthesize_notes(out_dir, manifest)
        if notes:
            tee.say(f"[0] био-контекст для SUMMARY: {os.path.basename(notes)}")
    else:
        sdf = os.path.abspath(args.sdf)
        notes = os.path.abspath(args.notes) if args.notes else ""

    if not os.path.exists(sdf):
        raise SystemExit(f"не найден SDF: {sdf}")
    if notes and not os.path.exists(notes):
        raise SystemExit(f"не найдена записка биолога: {notes}")

    # ================================================= A. Маркуш + формулы
    a_args = ["--sdf", sdf, "--out", out_dir, "--profile", args.profile]
    if args.anchor is not None:
        a_args += ["--anchor", str(args.anchor)]
    run_step(tee, "A. Маркуш + формулы", os.path.join(scripts, "step_a_markush.py"), a_args)

    # ================================================= B. Словарь синонимов
    run_step(tee, "B. Словарь синонимов", os.path.join(scripts, "step_b_synonyms.py"),
             ["--markush", os.path.join(out_dir, "markush.json"), "--out", out_dir] + offline)

    # ================================================= B2. Проверка фрагментов
    b2_args = ["--sdf", sdf, "--markush", os.path.join(out_dir, "markush.json"),
               "--registry", os.path.join(out_dir, "registry.json"), "--out", out_dir] + offline
    if args.selftest:
        b2_args.append("--selftest")
    b2_log = os.path.join(out_dir, "fragment_check.log")
    run_step(tee, "B2. Проверка фрагментов", os.path.join(scripts, "step_b2_verify.py"),
             b2_args, log_to=b2_log)

    fv_path = os.path.join(out_dir, "fragment_verification.json")
    if os.path.exists(fv_path):
        with open(fv_path, encoding="utf-8") as f:
            fv = json.load(f)
        with open(b2_log, "a", encoding="utf-8") as f:
            f.write("\n" + "=" * 78 + "\n")
            f.write("ДЕТАЛИ ПО КАЖДОМУ ФРАГМЕНТУ (substructure-поиск в молекулах SDF)\n")
            f.write("=" * 78 + "\n")
            for r in fv.get("fragments", []):
                f.write(f"{r.get('id', ''):10s} {r.get('status', ''):9s} "
                        f"{str(r.get('matched', '')) + '/' + str(r.get('n_mols', '')):9s} "
                        f"{str(r.get('name', ''))[:44]}\n")
        tee.say(f"[B2] детали проверки фрагментов дописаны в fragment_check.log")

    # ================================================= C. SUMMARY
    if "summary" in sections:
        c_args = ["--markush", os.path.join(out_dir, "markush.json"),
                  "--registry", os.path.join(out_dir, "registry.json"),
                  "--formulas", os.path.join(out_dir, "formulas.json"),
                  "--out", out_dir]
        if notes:
            c_args += ["--notes", notes]
        if llm != "none":
            c_args += ["--llm", llm]
        run_step(tee, "C. SUMMARY", os.path.join(scripts, "step_c_summary.py"), c_args)

    # ================================================= D. Word с динамическими ссылками (SUMMARY)
    d_args = ["--out", out_dir]
    for e in args.edit:
        d_args += ["--edit", e]
    run_step(tee, "D. Word с REF-ссылками (SUMMARY)", os.path.join(scripts, "step_d_dynamic_doc.py"), d_args)
    linked = os.path.join(out_dir, "patent_summary_linked.docx")
    shutil.move(os.path.join(out_dir, "patent_summary.docx"), linked)
    tee.say(f"[+] patent_summary_linked.docx — SUMMARY с REF-полями + Annex A/B")

    # ================================================= E. DETAILED DESCRIPTION
    if "desc" in sections:
        run_step(tee, "E. DETAILED DESCRIPTION", os.path.join(scripts, "step_e_desc.py"),
                 ["--out", out_dir])

    # ================================================= F. EXAMPLES
    if "examples" in sections:
        run_step(tee, "F. EXAMPLES", os.path.join(scripts, "step_f_examples.py"),
                 ["--sdf", sdf, "--out", out_dir])

    # ================================================= G. CLAIMS
    if "claims" in sections:
        g_args = ["--sdf", sdf, "--out", out_dir, "--llm", llm]
        run_step(tee, "G. CLAIMS", os.path.join(scripts, "step_g_claims.py"), g_args)

    # ================================================= финальные документы
    sys.path.insert(0, REPO_ROOT)
    from markush_kit.registry import TerminologyRegistry
    from markush_kit.docx_links import build_docx, build_registry_docx, check_docx
    from markush_kit import summary_gen

    reg = TerminologyRegistry(os.path.join(out_dir, "registry.json"))
    with open(os.path.join(out_dir, "summary_section.md"), encoding="utf-8") as f:
        md = f.read()

    section_docs = []
    # 1) чистый SUMMARY
    clean_docx = os.path.join(out_dir, "patent_summary.docx")
    build_docx(reg, md, clean_docx, title="SUMMARY",
               note=None, base_dir=out_dir,
               annex_a=False, annex_b=False, ref_fields=False)
    filled, unresolved = summary_gen.resolve_tokens(md, reg)
    with open(os.path.join(out_dir, "summary_section_filled.md"), "w", encoding="utf-8") as f:
        f.write(filled)
    chk = check_docx(linked, reg)
    section_docs.append(("patent_summary.docx", "SUMMARY", clean_docx))
    tee.say(f"[+] patent_summary.docx — SUMMARY (нерешённых токенов: {len(unresolved)})")

    # 2) DETAILED DESCRIPTION
    desc_md_path = os.path.join(out_dir, "detailed_description.md")
    if os.path.exists(desc_md_path):
        with open(desc_md_path, encoding="utf-8") as f:
            desc_md = f.read()
        desc_docx = os.path.join(out_dir, "patent_detailed_description.docx")
        build_docx(reg, desc_md, desc_docx, title="DETAILED DESCRIPTION",
                   note=None, base_dir=out_dir,
                   annex_a=False, annex_b=False, ref_fields=True)
        section_docs.append(("patent_detailed_description.docx", "DETAILED DESCRIPTION", desc_docx))
        tee.say("[+] patent_detailed_description.docx — DETAILED DESCRIPTION (с REF-ссылками)")

    # 3) EXAMPLES
    ex_md_path = os.path.join(out_dir, "examples.md")
    if os.path.exists(ex_md_path):
        with open(ex_md_path, encoding="utf-8") as f:
            ex_md = f.read()
        ex_docx = os.path.join(out_dir, "patent_examples.docx")
        build_docx(reg, ex_md, ex_docx, title="EXAMPLES",
                   note=None, base_dir=out_dir,
                   annex_a=False, annex_b=False, ref_fields=True)
        section_docs.append(("patent_examples.docx", "EXAMPLES", ex_docx))
        # проверка: внутренние коды ПРОЕКТА не должны остаться в публичном тексте
        # (IC50, ML-323, MDA-MB-436 и т.п. — не внутренние коды, их не трогаем)
        from markush_kit import project_scan as _ps
        internal = set(manifest.get("sdf_codes") or []) if mode == "project" else set()
        pattern = (manifest.get("internal_code_pattern") or "") if mode == "project" else ""
        codes_left = [c for c in _ps.find_codes(ex_md)
                      if c in internal or (pattern and c.startswith(pattern)
                                           and re.fullmatch(rf"{pattern}-?\d+", c))]
        if codes_left:
            tee.say(f"[!] ВНИМАНИЕ: в EXAMPLES остались внутренние коды: "
                    f"{sorted(set(codes_left))[:8]}")
        else:
            tee.say("[+] patent_examples.docx — EXAMPLES (внутренних кодов нет)")

    # 4) CLAIMS
    cl_md_path = os.path.join(out_dir, "claims.md")
    if os.path.exists(cl_md_path):
        with open(cl_md_path, encoding="utf-8") as f:
            cl_md = f.read()
        cl_docx = os.path.join(out_dir, "patent_claims.docx")
        build_docx(reg, cl_md, cl_docx, title="CLAIMS",
                   note=None, base_dir=out_dir,
                   annex_a=False, annex_b=False, ref_fields=True)
        section_docs.append(("patent_claims.docx", "CLAIMS", cl_docx))
        tee.say("[+] patent_claims.docx — CLAIMS")

    # 5) реестры
    reg_docx = os.path.join(out_dir, "fragment_registry.docx")
    build_registry_docx(reg, reg_docx, base_dir=out_dir, meta={
        "sdf": os.path.basename(sdf),
        "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
    })
    reg.to_dataframe().to_csv(os.path.join(out_dir, "terms_registry.csv"),
                              index=False, encoding="utf-8-sig")
    tee.say(f"[+] fragment_registry.docx + terms_registry.csv ({len(reg.entries)} записей)")

    # 6) дашборд
    if not args.skip_dashboard:
        from markush_kit.dashboard_gen import build_dashboard
        dashboard_path = build_dashboard(out_dir, meta={
            "sdf": sdf, "notes": notes, "llm": args.llm,
            "docx_check": chk,
            "docx_clean": clean_docx, "docx_linked": linked, "registry_docx": reg_docx,
            "sections": [s[1] for s in section_docs],
        })
        tee.say(f"[+] {os.path.relpath(dashboard_path, out_dir)} — статический дашборд")

    # ================================================= итог
    dt = time.time() - t_start
    tee.say("")
    tee.say("=" * 78)
    tee.say(f"ГОТОВО за {dt:.0f} c — результаты в {out_dir}")
    tee.say("=" * 78)
    main_files = [
        ("patent_summary.docx", "SUMMARY — секция"),
        ("patent_detailed_description.docx", "DETAILED DESCRIPTION — секция"),
        ("patent_examples.docx", "EXAMPLES — секция (химия+бионика+PK)"),
        ("patent_claims.docx", "CLAIMS — секция (+ claims_report.json)"),
        ("patent_summary_linked.docx", "SUMMARY с REF-полями (пилот ссылок)"),
        ("fragment_registry.docx", "реестр фрагментов"),
        ("terms_registry.csv", "реестр терминов (CSV)"),
        ("manifest.json", "карта проекта (какой секции что отдано)"),
        ("rules.json", "правила руководителя (диапазоны, скрытие кодов)"),
        ("run.log", "полный лог запуска"),
        ("dashboard/index.html", "дашборд — открыть в браузере"),
    ]
    for name, descr in main_files:
        p = os.path.join(out_dir, name)
        if os.path.exists(p):
            tee.say(f"  {name:36s} {descr}")
    tee.close()


def _synthesize_notes(out_dir: str, manifest: dict) -> str:
    """Собрать «записку биолога» из био-файлов проекта -> notes.txt для шага C."""
    lines = []
    for f in manifest.get("files", []):
        if f.get("role") in ("notes",):
            lines.append(f.get("text") or "")
        if f.get("role") in ("assay_results", "pk_results"):
            for row in f.get("method_rows") or []:
                vals = [str(v) for v in row if v]
                if len(vals) >= 2:
                    lines.append(f"{vals[0]}: {' '.join(vals[1:])}")
        if f.get("role") == "methods":
            # полный текст методики из manifest_texts
            pass
    # методы из manifest_texts.json
    texts_path = os.path.join(out_dir, "manifest_texts.json")
    if os.path.exists(texts_path):
        with open(texts_path, encoding="utf-8") as f:
            texts = json.load(f)
        for f2 in manifest.get("files", []):
            if f2.get("role") == "methods" and f2.get("method_kind") in ("biology", "preclinical", "other"):
                lines.append(texts.get(f2.get("relpath", ""), ""))
    blob = "\n\n".join(x for x in lines if x and x.strip())
    if not blob.strip():
        return ""
    path = os.path.join(out_dir, "notes_synthesized.txt")
    with open(path, "w", encoding="utf-8") as f:
        f.write(blob)
    return path


if __name__ == "__main__":
    main()
