"""Локальный TF-IDF ретривер патентов-образцов (стиль притязаний).

Порт идеи patent_claims_generator (sklearn+joblib) на ЧИСТЫЙ Python:
нулевые зависимости, тот же интерфейс «train / find_similar». Косинусная
близость по уни-/биграммам со стоп-словами. Корпус маленький (десятки
патентов), поэтому линейный поиск по предвычисленным векторам достаточен.

Формат корпуса: JSONL, одна запись на строку — как в оригинале
(patent_id, title, abstract, description, examples, structures, claims).
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

STOP_WORDS = {
    "the", "a", "an", "of", "or", "and", "to", "in", "is", "are", "for", "on",
    "with", "as", "by", "at", "be", "was", "were", "that", "this", "which",
    "from", "it", "its", "into", "can", "may", "not", "any", "each", "other",
    "than", "then", "when", "wherein", "thereof", "comprising", "comprises",
    "selected", "consisting", "desired", "some", "such", "said", "herein",
}


def _tokens(text: str) -> list[str]:
    words = re.findall(r"[a-z0-9\-\[\]\(\)]+", (text or "").lower())
    out = []
    for w in words:
        if w in STOP_WORDS or len(w) < 2:
            continue
        out.append(w)
    return out


def _ngrams(tokens: list[str]) -> list[str]:
    out = list(tokens)
    out += [f"{a} {b}" for a, b in zip(tokens, tokens[1:])]
    return out


def patent_to_text(p: dict) -> str:
    parts = [p.get("title", ""), p.get("abstract", ""), p.get("description", "")]
    parts += list(p.get("examples") or [])
    for s in p.get("structures") or []:
        parts.append(" | ".join(v for v in [s.get("name"), s.get("description"),
                                            s.get("markush_description"),
                                            f"SMILES: {s.get('smiles')}" if s.get("smiles") else "",
                                            f"InChI: {s.get('inchi')}" if s.get("inchi") else ""] if v))
    parts += list(p.get("claims") or [])
    return "\n\n".join(x for x in parts if x and x.strip())


class TfidfRetriever:
    """Мини-TF-IDF + косинусная близость (чистый Python)."""

    def __init__(self):
        self.docs: list[dict] = []
        self.tf: list[dict] = []
        self.df: dict[str, int] = {}
        self.n_docs = 0

    # ---------------- обучение

    def fit(self, patents: list[dict]) -> None:
        self.docs, self.tf, self.df = [], [], {}
        for p in patents:
            if not (p.get("claims") or []):
                continue
            toks = _ngrams(_tokens(patent_to_text(p)))
            tf: dict[str, int] = {}
            for t in toks:
                tf[t] = tf.get(t, 0) + 1
            self.tf.append(tf)
            self.docs.append(p)
            for term in tf:
                self.df[term] = self.df.get(term, 0) + 1
        self.n_docs = len(self.docs)

    def _idf(self, term: str) -> float:
        n = self.df.get(term, 0)
        if n == 0:
            return 0.0
        return math.log((1 + self.n_docs) / (1 + n)) + 1.0

    def _vec(self, tf: dict[str, int]) -> dict[str, float]:
        total = sum(tf.values()) or 1
        return {t: (1 + math.log(c)) * self._idf(t) / total for t, c in tf.items()}

    # ---------------- поиск

    def find_similar(self, query_text: str, top_k: int = 3) -> list[dict]:
        if not self.n_docs:
            return []
        q = self._vec({t: 1 for t in _ngrams(_tokens(query_text))})
        q_norm = math.sqrt(sum(v * v for v in q.values())) or 1.0
        scored = []
        for p, tf in zip(self.docs, self.tf):
            d = self._vec(tf)
            d_norm = math.sqrt(sum(v * v for v in d.values())) or 1.0
            dot = sum(w * d.get(t, 0.0) for t, w in q.items())
            sim = dot / (q_norm * d_norm)
            scored.append((sim, p))
        scored.sort(key=lambda sp: -sp[0])
        out = []
        for sim, p in scored[:top_k]:
            if sim <= 0:
                continue
            out.append({
                "patent_id": p.get("patent_id", ""),
                "title": p.get("title", ""),
                "similarity": round(float(sim), 4),
                "claims": p.get("claims", []),
                "abstract": p.get("abstract", ""),
            })
        return out


def load_reference_patents(path: str) -> list[dict]:
    """JSONL-корпус -> список патентов (с валидацией)."""
    patents = []
    path = Path(path)
    if not path.exists():
        return patents
    with path.open(encoding="utf-8") as f:
        for line_no, line in enumerate(f, 1):
            if not line.strip():
                continue
            try:
                p = json.loads(line)
                if p.get("patent_id") and (p.get("claims") or p.get("description")):
                    patents.append(p)
            except json.JSONDecodeError as e:
                raise ValueError(f"битая строка {line_no} в {path}: {e}") from e
    return patents


def build_retriever(corpus_path: str) -> TfidfRetriever:
    r = TfidfRetriever()
    r.fit(load_reference_patents(corpus_path))
    return r
