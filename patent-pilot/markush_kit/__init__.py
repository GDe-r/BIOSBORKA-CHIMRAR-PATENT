"""markush_kit — пилотный конвейер «SDF → Маркуш → формулы (I)…(IIa-1) → словарь синонимов → Summary → docx с живыми ссылками».

Модули:
  sdf_io      — чтение SDF
  modules     — разбиение молекулы на модули (кольцевые системы) и фрагменты
  markush     — выравнивание молекул, слоты переменных (B/R/Rb/X), сборка ядра Маркуша
  formulas    — иерархия формул Summary: (I) -> 2-я редакция -> (Ia).. -> (II') -> (IIa) -> (IIa-1)
  drawing     — отрисовка (RDKit, без лицензии) + экспорт CDXML для ChemDraw
  registry    — реестр терминов (единственный источник правды, JSON)
  synonyms    — генерация имён/синонимов (встроенный словарь + бесплатные сервисы)
  summary_gen — детерминированный генератор текста Summary с токенами {{id:field}}
  llm_backend — LLM без лицензии: Ollama / любой OpenAI-совместимый API / offline
  docx_links  — Word: закладки + REF-поля (динамические ссылки)
"""

__version__ = "0.2.0"

from .sdf_io import read_sdf  # noqa: F401
