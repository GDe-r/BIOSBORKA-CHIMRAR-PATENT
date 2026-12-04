"""Генератор секции CLAIMS (шаг G).

Порт архитектуры patent_claims_generator (автор: коллега пользователя,
Grok/Groq) на универсальный LLM-бэкенд patent-pilot:
  * Ollama (локально, по умолчанию — как просил ТЗ);
  * любой OpenAI-совместимый endpoint;
  * z-ai CLI; offline (none).

Сохранена 5-стадийная схема оригинала:
  1) CHUNK — извлечение фактов из кусков описания (длинный текст не
     молча режется, а обрабатывается по частям);
  2) PROFILE — консолидированный профиль изобретения + реестр
     свидетельств (evidence_id -> факт -> цитата);
  3) RETRIEVER — TF-IDF поиск похожих патентов-образцов (только стиль!);
  4) DRAFT — драфт пунктов притязаний со ссылками на evidence_id;
  5) AUDIT — независимая проверка поддержки каждого пункта.
Плюс всегда — структурный валидатор (нумерация, зависимости).

Вход для генератора собирается из ПРЕДЫДУЩИХ секций (Summary, Detailed
Description, Examples — принцип ТЗ «по порядку, используя предыдущие»)
и структурных данных (SDF: SMILES/InChI по Example N), а также правил
(например «внутренние коды не выводить» — коды заменяются на Example N).

Режим none: детерминированный набор пунктов из формул и реестра —
без LLM, каждый пункт тоже с evidence_id.
"""

from __future__ import annotations

import json
import os
import re

from . import claims_prompts as prompts
from .claims_retriever import build_retriever
from .claims_validator import validate_claim_structure, merge_validation
from .llm_backend import chat_json

CHUNK_CHARS = 30000   # крупные куски: меньше вызовов LLM (современные модели держат контекст)
CHUNK_OVERLAP = 1200
MAX_CLAIM_COUNT = 25
MAX_REFERENCE_CHARS = 18000


def split_text(text: str, chunk_chars: int = CHUNK_CHARS, overlap: int = CHUNK_OVERLAP) -> list[str]:
    if chunk_chars <= overlap:
        raise ValueError("chunk_chars must be greater than overlap")
    if len(text) <= chunk_chars:
        return [text]
    chunks = []
    start = 0
    while start < len(text):
        end = min(start + chunk_chars, len(text))
        if end < len(text):
            boundary = text.rfind("\n\n", start + chunk_chars // 2, end)
            if boundary > start:
                end = boundary
        chunks.append(text[start:end].strip())
        if end >= len(text):
            break
        start = max(end - overlap, start + 1)
    return [c for c in chunks if c]


# --------------------------------------------------------------------- вход для генератора

def build_patent_input(title: str, summary_md: str, desc_md: str, examples_md: str,
                       structures: list[dict], assays: list[dict],
                       rules: dict, target: str = "") -> dict:
    """Собрать «патент» во входном формате генератора из предыдущих секций."""
    filled_examples = []
    for m in re.finditer(r"^## Example (\d+)", examples_md or "", flags=re.M):
        filled_examples.append(f"Example {m.group(1)}")
    evidence: list[dict] = []
    eid = 1

    def ev(feature: str, section: str, excerpt: str, kind: str = "explicit") -> str:
        nonlocal eid
        i = f"E{eid}"
        eid += 1
        evidence.append({"evidence_id": i, "feature": feature,
                         "source_section": section, "source_excerpt": excerpt[:250],
                         "evidence_kind": kind})
        return i

    e_formula = ev("Compounds of Formula (I) and embodiment formulas with variable definitions",
                   "summary", "compound having the structure of Formula (I)")
    e_subgenus = ev("Subgenus/embodiment formulas (Ia)-(IIa-1)", "summary",
                    "having the structure of Formula (Ia)")
    e_examples = ev(f"Synthetic examples 1..{len(filled_examples)} with structures and analytics",
                    "examples", "Example 1: preparation and analytical data")
    e_comp = ev("Pharmaceutical composition with pharmaceutically acceptable carrier",
                "summary/description", "pharmaceutical composition comprising a compound")
    method_evidence = ""
    if target:
        method_evidence = ev(f"Method of inhibiting {target}; method of treating diseases "
                             f"associated with {target}", "description",
                             f"method of inhibiting {target}")
    assay_evidence = ""
    for a in assays:
        kind = a.get("kind")
        if kind in ("enzymatic", "cell_viability", "herg"):
            assay_evidence = ev(f"Activity of examples in {a.get('name')} (categorized values)",
                                "examples", f"{a.get('name')} results table")
            break
    pk_evidence = ""
    for a in assays:
        if a.get("kind") == "pk":
            pk_evidence = ev("Pharmacokinetic parameters in rats (PO) for representative examples",
                             "examples", "PK table Cmax T1/2 AUC")
            break

    return {
        "patent_id": "CURRENT_PROJECT",
        "title": title,
        "abstract": (summary_md or "")[:2000],
        "description": (desc_md or ""),
        "examples": [examples_md or ""],
        "structures": structures,
        "claims": [],
        "source": "patent-pilot project materials",
        "metadata": {
            "target": target,
            "rules": {k: v for k, v in (rules or {}).items() if k != "notes"},
            "evidence_pack": evidence,
            "evidence_ids": {
                "formula": e_formula, "subgenus": e_subgenus, "examples": e_examples,
                "composition": e_comp, "method": method_evidence,
                "assay": assay_evidence, "pk": pk_evidence,
            },
        },
    }


def _structure_material(patent: dict) -> str:
    rows = []
    for i, s in enumerate(patent.get("structures", []), 1):
        rows.append(
            f"Structure {i}\nName: {s.get('name', '')}\nSMILES: {s.get('smiles')}\n"
            f"InChI: {s.get('inchi')}\nDescription: {s.get('description', '')}")
    return "\n\n".join(rows)


def _build_material(patent: dict) -> str:
    return (
        f"PATENT ID: {patent.get('patent_id')}\n"
        f"TITLE: {patent.get('title')}\n"
        f"ABSTRACT:\n{patent.get('abstract')}\n\n"
        f"DESCRIPTION:\n{patent.get('description')}\n\n"
        f"EXAMPLES:\n" + "\n\n".join(patent.get("examples") or []) +
        f"\n\nSTRUCTURES:\n{_structure_material(patent)}"
    )


# --------------------------------------------------------------------- детерминированный режим

def deterministic_claims(patent: dict, formula_labels: list[str],
                         wherein_text: str, var_lines: list[str]) -> list[dict]:
    """Клим-сет без LLM: genus -> subgenus -> переменные -> примеры ->
    композиция -> метод лечения. Всё из реестра/формул, evidence_id обязательны."""
    ev = patent.get("metadata", {}).get("evidence_ids", {})
    target = patent.get("metadata", {}).get("target", "")
    n_examples = len(re.findall(r"^## Example (\d+)", " ".join(patent.get("examples") or []), flags=re.M))
    claims: list[dict] = []

    def add(text: str, ctype: str, deps: list[int], eids: list[str]) -> None:
        claims.append({"number": len(claims) + 1, "text": text,
                       "claim_type": ctype, "depends_on": deps,
                       "evidence_ids": [e for e in eids if e],
                       "support_notes": ""})

    # 1. genus
    add(f"A compound having the structure of Formula (I), or a pharmaceutically acceptable "
        f"salt or solvate thereof, wherein: {wherein_text}",
        "independent", [], [ev.get("formula")])

    # 2. subgenus-формулы
    for lab in formula_labels:
        add(f"The compound of claim 1, or a pharmaceutically acceptable salt or solvate "
            f"thereof, wherein the compound has the structure of Formula ({lab}).",
            "dependent", [1], [ev.get("formula"), ev.get("subgenus")])

    # 3. переменные (первые 6, чтобы не раздувать)
    for line in var_lines[:6]:
        add(f"The compound of any one of claims 1 to {len(claims)}, or a pharmaceutically "
            f"acceptable salt or solvate thereof, wherein {line}",
            "dependent", [1], [ev.get("formula")])

    # 4. выбор из примеров
    if n_examples:
        add(f"The compound of any one of claims 1 to {len(claims)}, or a pharmaceutically "
            f"acceptable salt or solvate thereof, wherein the compound is any one of "
            f"Examples 1 to {n_examples}.",
            "dependent", [1], [ev.get("examples")])

    # 5. композиция
    add("A pharmaceutical composition comprising a compound of any one of the preceding "
        "claims, or a pharmaceutically acceptable salt or solvate thereof, and a "
        "pharmaceutically acceptable carrier, excipient, or diluent.",
        "independent", [], [ev.get("composition")])

    # 6. метод лечения (если известна мишень)
    if target:
        add(f"A method of inhibiting {target} in a subject, the method comprising "
            f"administering to the subject a therapeutically effective amount of a compound "
            f"or pharmaceutical composition of any one of the preceding claims.",
            "independent", [], [ev.get("method")])
        add(f"The method of the preceding claim, wherein the disease or disorder treated is "
            f"one in which inhibition of {target} is beneficial.",
            "dependent", [len(claims)], [ev.get("method"), ev.get("assay")])

    return claims[:MAX_CLAIM_COUNT]


# --------------------------------------------------------------------- LLM-конвейер

def _prepare_references(refs: list[dict]) -> list[dict]:
    out = []
    for ref in refs:
        claim_text = "\n".join(str(c) for c in ref.get("claims", []))
        if len(claim_text) > MAX_REFERENCE_CHARS:
            claim_text = claim_text[:MAX_REFERENCE_CHARS] + "\n[TRUNCATED]"
        out.append({"patent_id": ref.get("patent_id"), "title": ref.get("title"),
                    "similarity": round(ref.get("similarity", 0), 4), "claims": claim_text})
    return out


def generate_claims_llm(patent: dict, backend, corpus_path: str, log=print) -> dict:
    """5 стадий оригинального генератора (LLM-режим)."""
    warnings: list[str] = []

    # --- стадия 1: чанки -> факты
    material = _build_material(patent)
    chunks = split_text(material)
    log(f"    [claims] стадия 1/5: извлечение фактов из {len(chunks)} кусков...")
    extracts = []
    for i, chunk in enumerate(chunks, 1):
        try:
            ex = chat_json(backend, prompts.CHUNK_SYSTEM,
                           prompts.CHUNK_USER.format(chunk=chunk), label=f"chunk{i}", log=log)
            extracts.append(ex)
        except Exception as e:
            log(f"    [claims] чанк {i} не разобран ({e}); пропускаю")
    merged: dict = {}
    for item in extracts:
        for k, v in item.items():
            if isinstance(v, list):
                merged.setdefault(k, []).extend(v)
            elif v and k not in merged:
                merged[k] = v

    # --- стадия 2: профиль изобретения
    log("    [claims] стадия 2/5: профиль изобретения...")
    synthesis_material = (
        f"PATENT ID: {patent.get('patent_id')}\nTITLE: {patent.get('title')}\n"
        f"ABSTRACT:\n{patent.get('abstract')}\n\n"
        "STRUCTURED IDENTIFIERS PROVIDED BY THE PARSER:\n" + _structure_material(patent) +
        "\n\nCHUNK-LEVEL FACT EXTRACTIONS WITH SOURCE EXCERPTS:\n" +
        json.dumps(merged, ensure_ascii=False) +
        "\n\nPRE-BUILT EVIDENCE REGISTER (authoritative):\n" +
        json.dumps(patent.get("metadata", {}).get("evidence_pack", []), ensure_ascii=False))
    profile_raw = chat_json(backend, prompts.PROFILE_SYSTEM,
                            prompts.PROFILE_USER.format(material=synthesis_material),
                            label="profile", log=log)
    profile = _normalize_profile(profile_raw)
    if not profile.get("evidence_items"):
        profile["evidence_items"] = patent.get("metadata", {}).get("evidence_pack", [])

    # --- стадия 3: ретривер патентов-образцов
    log("    [claims] стадия 3/5: поиск патентов-образцов (стиль)...")
    refs = []
    try:
        retriever = build_retriever(corpus_path)
        refs = retriever.find_similar(_build_material(patent), top_k=3)
    except Exception as e:
        warnings.append(f"Retriever unavailable: {e}")
    references = _prepare_references(refs)
    if not references:
        warnings.append("No reference patents found; drafting without style examples.")

    # --- стадия 4: драфт пунктов
    log("    [claims] стадия 4/5: драфт пунктов притязаний...")
    draft = chat_json(backend, prompts.CLAIMS_SYSTEM,
                      prompts.CLAIMS_USER.format(
                          profile=json.dumps(profile, ensure_ascii=False),
                          evidence=json.dumps(profile.get("evidence_items", []), ensure_ascii=False),
                          references=json.dumps(references, ensure_ascii=False)),
                      label="draft", log=log)
    raw_claims = draft.get("claims", [])
    if len(raw_claims) > MAX_CLAIM_COUNT:
        raw_claims = raw_claims[:MAX_CLAIM_COUNT]
        warnings.append(f"Claims were capped at {MAX_CLAIM_COUNT}.")
    claims = [_normalize_claim(c) for c in raw_claims]
    warnings.extend(draft.get("warnings", []) or [])

    # --- стадия 5: аудит
    log("    [claims] стадия 5/5: аудит поддержки пунктов...")
    audit = {}
    try:
        audit = chat_json(backend, prompts.VALIDATION_SYSTEM,
                          prompts.VALIDATION_USER.format(
                              profile=json.dumps(profile, ensure_ascii=False),
                              evidence=json.dumps(profile.get("evidence_items", []), ensure_ascii=False),
                              claims=json.dumps(claims, ensure_ascii=False)),
                          label="audit", log=log)
    except Exception as e:
        warnings.append(f"LLM audit failed: {e}")

    validation = merge_validation(claims, audit)
    warnings.extend(validation.get("structural_warnings", []))
    warnings.extend(audit.get("overall_warnings", []) or [])
    return {"profile": profile, "claims": claims, "warnings": warnings,
            "validation": validation, "references_used": [r["patent_id"] for r in references]}


def _normalize_profile(raw: dict) -> dict:
    keys = ["title", "technical_field", "problem_to_solve", "proposed_solution",
            "essential_features", "compounds_and_structures", "markush_scope",
            "compositions", "methods_of_treatment_or_use", "preparation_methods",
            "experimental_evidence", "explicit_limitations", "evidence_items",
            "unresolved_questions"]
    return {k: (raw.get(k) if raw.get(k) is not None else ([] if k != "title" else ""))
            for k in keys}


def _normalize_claim(c: dict) -> dict:
    num = c.get("number")
    try:
        num = int(num)
    except (TypeError, ValueError):
        num = None
    deps = c.get("depends_on") or []
    if not isinstance(deps, list):
        deps = [deps]
    return {
        "number": num,
        "text": str(c.get("text", "")).strip(),
        "claim_type": str(c.get("claim_type", "dependent")).strip().lower(),
        "depends_on": [int(d) for d in deps if str(d).isdigit()],
        "evidence_ids": [str(e) for e in (c.get("evidence_ids") or [])],
        "support_notes": str(c.get("support_notes", "")),
    }


# --------------------------------------------------------------------- markdown

def claims_markdown(claims: list[dict], warnings: list[str]) -> str:
    parts = ["# CLAIMS", ""]
    for c in claims:
        parts.append(f"{c['number']}. {c['text']}")
        parts.append("")
    if warnings:
        parts.append("---")
        parts.append("*Drafting notes (not part of claims):*")
        parts.append("")
        for w in warnings:
            parts.append(f"- {w}")
    return "\n".join(parts)
