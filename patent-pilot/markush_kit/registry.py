"""Реестр терминов (terminology registry) — единственный источник правды для шагов C и D.

Ключ записи = канонический SMILES фрагмента (с дамми), поэтому:
  * повторные запуски не плодят дубликаты;
  * ручные правки (manual) переживают регенерацию;
  * ID (F-0001, MOD-0002, ...) стабильны, пока ключи не меняются.

Именно на записи реестра ссылаются динамические ссылки в Word (шаг D)
и плейсхолдеры {{id:field}} в тексте Summary (шаг C).
"""

from __future__ import annotations

import json
import os

KIND_PREFIX = {
    "substituent": "F",
    "module": "MOD",
    "linker": "LNK",
    "compound": "CPD",
    "atom_value": "VAR",
    "core": "CORE",
    "alt_core": "ACORE",
    "formula": "FRM",
}

# поля, которые пользователь может править вручную (переживают регенерацию)
MANUAL_FIELDS = ["name_en", "synonyms", "formula_text", "iupac", "definition", "label"]


# соответствие полей токенов полям записи реестра
TOKEN_FIELD_MAP = {"name": "name_en", "image": "png"}


class TerminologyRegistry:
    def __init__(self, path: str | None = None):
        self.path = path
        self.entries: list[dict] = []
        self.by_key: dict[str, dict] = {}
        self.by_id: dict[str, dict] = {}
        self._counters: dict[str, int] = {}
        if path and os.path.exists(path):
            self.load(path)

    # -------------------------------------------------------------- загрузка/сохранение

    def load(self, path: str):
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        self.entries = data.get("entries", [])
        self.path = path
        self.by_key = {e["key"]: e for e in self.entries}
        self.by_id = {e["id"]: e for e in self.entries}
        for e in self.entries:
            pref = KIND_PREFIX.get(e["kind"], "X")
            try:
                num = int(e["id"].split("-")[-1])
            except ValueError:
                num = 0
            self._counters[pref] = max(self._counters.get(pref, 0), num)

    def save(self, path: str | None = None):
        path = path or self.path
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        with open(path, "w", encoding="utf-8") as f:
            json.dump({"entries": self.entries}, f, ensure_ascii=False, indent=2)
        return path

    # -------------------------------------------------------------- операции

    def _next_id(self, kind: str) -> str:
        pref = KIND_PREFIX.get(kind, "X")
        self._counters[pref] = self._counters.get(pref, 0) + 1
        return f"{pref}-{self._counters[pref]:04d}"

    def upsert(self, kind: str, key: str, **fields) -> dict:
        """Добавить/обновить запись. Ручные правки (manual) имеют приоритет."""
        if key in self.by_key:
            e = self.by_key[key]
            if kind != e["kind"]:
                e.setdefault("aliases", []).append(kind)
            for k, v in fields.items():
                if k in e.get("manual", {}):
                    continue  # ручное правим только вручную
                e[k] = v
            e["mols"] = sorted(set(e.get("mols", [])) | set(fields.get("mols", [])))
            for r in fields.get("roles", []):
                if r not in e["roles"]:
                    e["roles"].append(r)
            return e
        e = {"id": self._next_id(kind), "kind": kind, "key": key, "mols": [], "roles": [], "manual": {}}
        e.update(fields)
        self.entries.append(e)
        self.by_key[key] = e
        self.by_id[e["id"]] = e
        return e

    def get(self, key: str) -> dict | None:
        return self.by_key.get(key)

    def get_by_id(self, eid: str) -> dict | None:
        return self.by_id.get(eid)

    def set_manual(self, eid: str, field: str, value):
        """Ручная правка: фиксирует поле и записывает его в manual (защита от регенерации)."""
        e = self.by_id.get(eid)
        if e is None:
            raise KeyError(eid)
        if field not in MANUAL_FIELDS:
            raise ValueError(f"поле {field} нельзя править вручную")
        e[field] = value
        e["manual"][field] = value
        return e

    def entries_of_kind(self, kind: str) -> list[dict]:
        return [e for e in self.entries if e["kind"] == kind]

    def to_dataframe(self):
        import pandas as pd

        rows = []
        for e in self.entries:
            rows.append(
                {
                    "id": e["id"],
                    "kind": e["kind"],
                    "label": e.get("label", ""),
                    "name_en": e.get("name_en", ""),
                    "formula_text": e.get("formula_text", ""),
                    "iupac": e.get("iupac", ""),
                    "synonyms": "; ".join(e.get("synonyms", [])),
                    "smiles": e.get("smiles", ""),
                    "n_mols": len(e.get("mols", [])),
                    "name_source": e.get("name_source", ""),
                    "png": e.get("png", ""),
                    "manual": ",".join(e.get("manual", {}).keys()),
                }
            )
        return pd.DataFrame(rows)

    def digest_for_llm(self) -> str:
        """Компактная выжимка для LLM: id -> доступные поля (для системного промпта)."""
        lines = []
        for e in self.entries:
            parts = [f"id={e['id']}", f"kind={e['kind']}"]
            if e.get("label"):
                parts.append(f"label={e['label']}")
            if e.get("name_en"):
                parts.append(f"name={e['name_en']}")
            if e.get("formula_text"):
                parts.append(f"formula={e['formula_text']}")
            if e.get("values_text"):
                parts.append(f"values={e['values_text']}")
            lines.append("  ".join(parts))
        return "\n".join(lines)

    def resolve(self, token: str) -> str | None:
        """{{id:field}} -> текущее значение поля."""
        eid, field = token.split(":", 1)
        e = self.by_id.get(eid)
        if e is None:
            return None
        if field == "image":
            return e.get("png", "") or None
        v = e.get(TOKEN_FIELD_MAP.get(field, field))
        return str(v) if v not in (None, "") else None
