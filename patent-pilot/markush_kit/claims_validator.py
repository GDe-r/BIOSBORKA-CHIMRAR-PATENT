"""Структурный валидатор набора пунктов притязаний (порт из
patent_claims_generator/src/validator.py, Grok -> универсальный бэкенд).

Проверяет БЕЗ LLM: нумерация 1..N без дыр и дублей, зависимые пункты
ссылаются только назад, у независимых нет ссылок, у каждого пункта есть
evidence_ids. Результат — список предупреждений.
"""

from __future__ import annotations


def validate_claim_structure(claims: list[dict]) -> list[str]:
    warnings = []
    numbers = [c.get("number") for c in claims]

    if len(numbers) != len(set(numbers)):
        warnings.append("Duplicate claim numbers detected.")
    if numbers and sorted(numbers) != list(range(1, len(numbers) + 1)):
        warnings.append("Claim numbering is not continuous from 1.")

    known = set()
    for claim in claims:
        number = claim.get("number")
        kind = (claim.get("claim_type") or "").lower()
        deps = claim.get("depends_on") or []

        if kind == "independent" and deps:
            warnings.append(f"Claim {number}: independent claim has dependencies.")
        if kind == "dependent" and not deps:
            warnings.append(f"Claim {number}: dependent claim has no dependency.")
        for dep in deps:
            if dep not in known:
                warnings.append(
                    f"Claim {number}: dependency {dep} is not an earlier claim.")
        known.add(number)

        if not claim.get("evidence_ids"):
            warnings.append(f"Claim {number}: no evidence IDs supplied.")

    return warnings


def merge_validation(claims: list[dict], audit: dict) -> dict:
    """Структурные предупреждения + аудит LLM -> единый отчёт."""
    by_number = {}
    for item in audit.get("claims_audit", audit.get("claim_audits", [])) or []:
        num = item.get("claim_number")
        if num is not None:
            by_number[num] = item
    return {
        "structural_warnings": validate_claim_structure(claims),
        "llm_audit": audit,
        "claims_audit_by_number": by_number,
    }
