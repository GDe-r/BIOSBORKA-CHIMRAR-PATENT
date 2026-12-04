"""LLM-бэкенды без лицензии: Ollama (локально), любой OpenAI-совместимый API, offline.

Единый интерфейс: chat(system, user, temperature, json_mode) -> str.
Зависимостей нет — только стандартная библиотека (urllib).

v3: chat(..., json_mode=True) — просит модель вернуть строго JSON
(Ollama format:"json", OpenAI-совместимые response_format; для CLI —
промпт-инструкция + надёжный разбор ответа). Плюс chat_json() с
повторами: модели иногда забывают закрывающие скобки — пробуем
дочинить JSON, прежде чем сдаться.
"""

from __future__ import annotations

import json
import os
import re
import time
import urllib.request


class LLMError(Exception):
    pass


# --------------------------------------------------------------------- JSON-утилиты

def extract_json(text: str):
    """Достать первый полный JSON-объект/массив из ответа LLM.

    Снимает ```json-заборы, ищет сбалансированные скобки (учитывая
    вложенность {}/[]), чинит обрезанный хвост. None, если не вышло.
    """
    if not text:
        return None
    # 1) заборы ```json ... ```
    fence = re.search(r"```(?:json)?\s*(.*?)```", text, flags=re.DOTALL)
    if fence and fence.group(1).strip().startswith(("{", "[")):
        text = fence.group(1)
    start = -1
    for opener in ("{", "["):
        idx = text.find(opener)
        if idx >= 0 and (start < 0 or idx < start):
            start = idx
    if start < 0:
        return None
    # 2) сканируем со стеком всех типов скобок
    pairs = {"{": "}", "[": "]"}
    stack: list[str] = []
    in_str, esc = False, False
    for i in range(start, len(text)):
        ch = text[i]
        if in_str:
            if esc:
                esc = False
            elif ch == "\\":
                esc = True
            elif ch == '"':
                in_str = False
            continue
        if ch == '"':
            in_str = True
        elif ch in pairs:
            stack.append(ch)
        elif ch in pairs.values():
            if not stack:
                continue
            stack.pop()
            if not stack:
                # сбалансировано — кандидат
                cand = text[start:i + 1]
                try:
                    return json.loads(cand)
                except json.JSONDecodeError:
                    break
    # 3) обрезанный ответ: дочинить хвост и попробовать снова
    cand = text[start:].strip()
    fixed = _close_json(cand)
    if fixed is not None:
        try:
            return json.loads(fixed)
        except json.JSONDecodeError:
            pass
    return None


def _close_json(cand: str) -> str | None:
    """Дописать недостающие кавычки/скобки в обрезанном JSON (стек скобок)."""
    pairs = {"{": "}", "[": "]"}
    stack: list[str] = []
    in_str, esc = False, False
    for ch in cand:
        if in_str:
            if esc:
                esc = False
            elif ch == "\\":
                esc = True
            elif ch == '"':
                in_str = False
            continue
        if ch == '"':
            in_str = True
        elif ch in pairs:
            stack.append(ch)
        elif ch in pairs.values():
            if stack:
                stack.pop()
    out = cand
    if in_str:
        out += '"'
    for opener in reversed(stack):
        out += pairs[opener]
    return out


def _post_json(url: str, payload: dict, headers: dict | None = None, timeout: float = 120.0) -> dict:
    req = urllib.request.Request(
        url,
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json", **(headers or {})},
    )
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


class OllamaLLM:
    """Локальная LLM через Ollama (https://ollama.com, бесплатно, без лицензии).

    ollama pull llama3.1   # или qwen2.5:7b
    """

    def __init__(self, model: str | None = None, host: str | None = None):
        self.model = model or os.environ.get("OLLAMA_MODEL", "llama3.1")
        self.host = (host or os.environ.get("OLLAMA_HOST", "http://localhost:11434")).rstrip("/")

    def chat(self, system: str, user: str, temperature: float = 0.2,
             json_mode: bool = False, max_tokens: int | None = None) -> str:
        payload = {
            "model": self.model,
            "messages": [
                {"role": "system", "content": system},
                {"role": "user", "content": user},
            ],
            "stream": False,
            "options": {"temperature": temperature},
        }
        if json_mode:
            payload["format"] = "json"
        if max_tokens:
            payload["options"]["num_predict"] = max_tokens
        try:
            out = _post_json(f"{self.host}/api/chat", payload, timeout=600)
            return out.get("message", {}).get("content", "")
        except Exception as e:
            raise LLMError(f"Ollama недоступна ({self.host}): {e}. Запустите `ollama serve` и `ollama pull {self.model}`.")


class OpenAICompatibleLLM:
    """Любой OpenAI-совместимый endpoint (vLLM, LM Studio, llama.cpp server, прокси...).

    Переменные окружения: OPENAI_BASE_URL (напр. http://localhost:1234/v1), OPENAI_API_KEY, LLM_MODEL.
    """

    def __init__(self, model: str | None = None, base_url: str | None = None, api_key: str | None = None):
        self.model = model or os.environ.get("LLM_MODEL", "gpt-4o-mini")
        self.base = (base_url or os.environ.get("OPENAI_BASE_URL", "")).rstrip("/")
        self.key = api_key or os.environ.get("OPENAI_API_KEY", "EMPTY")
        if not self.base:
            raise LLMError("OPENAI_BASE_URL не задан")

    def chat(self, system: str, user: str, temperature: float = 0.2,
             json_mode: bool = False, max_tokens: int | None = None) -> str:
        payload = {
            "model": self.model,
            "temperature": temperature,
            "messages": [
                {"role": "system", "content": system},
                {"role": "user", "content": user},
            ],
        }
        if json_mode:
            payload["response_format"] = {"type": "json_object"}
        if max_tokens:
            payload["max_tokens"] = max_tokens
        try:
            out = _post_json(
                f"{self.base}/chat/completions", payload,
                headers={"Authorization": f"Bearer {self.key}"},
            )
            return out["choices"][0]["message"]["content"]
        except LLMError:
            raise
        except Exception as e:
            raise LLMError(f"OpenAI-совместимый endpoint недоступен ({self.base}): {e}")


class ZaiCLILLM:
    """LLM через CLI `z-ai chat` (доступен в песочнице; backend-only SDK).

    Медленнее прямого API, но не требует локального сервера: CLI сам
    разбирается с аутентификацией. Вывод читается из JSON (-o файл).
    """

    def __init__(self, model: str | None = None):
        self.model = model or os.environ.get("ZAI_MODEL", "")

    def chat(self, system: str, user: str, temperature: float = 0.2,
             json_mode: bool = False, max_tokens: int | None = None) -> str:
        import subprocess
        import tempfile

        if json_mode:
            system = (system or "") + ("\n[FORMAT] Reply with a single valid JSON object. "
                                        "No markdown fences, no text outside JSON.")
        with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
            out_path = tf.name
        try:
            cmd = ["z-ai", "chat", "-p", user, "-o", out_path]
            if system:
                cmd += ["-s", system]
            if self.model:
                cmd += ["-m", self.model]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
            if proc.returncode != 0:
                raise LLMError(f"z-ai chat завершился с кодом {proc.returncode}: "
                               f"{(proc.stderr or proc.stdout)[-300:]}")
            with open(out_path, encoding="utf-8") as f:
                data = json.load(f)
            # формат: {"choices": [{"message": {"content": ...}}]}
            return data["choices"][0]["message"]["content"]
        except LLMError:
            raise
        except Exception as e:
            raise LLMError(f"z-ai chat недоступен: {e}")
        finally:
            try:
                os.unlink(out_path)
            except Exception:
                pass


class DeterministicLLM:
    """Offline: возвращает вход без изменений (LLM выключена)."""

    is_offline = True

    def chat(self, system: str, user: str, temperature: float = 0.0,
             json_mode: bool = False, max_tokens: int | None = None) -> str:
        return user


def make_backend(name: str):
    name = (name or "none").lower()
    if name in ("none", "offline", "deterministic"):
        return DeterministicLLM()
    if name == "ollama":
        return OllamaLLM()
    if name in ("zai", "z-ai", "zaicli"):
        return ZaiCLILLM()
    if name in ("openai", "openai-compatible"):
        return OpenAICompatibleLLM()
    raise LLMError(f"неизвестный бэкенд: {name} (none | ollama | zai | openai)")


# --------------------------------------------------------------------- chat_json с повторами

def chat_json(backend, system: str, user: str, temperature: float = 0.1,
              retries: int = 2, label: str = "", log=print):
    """Спросить LLM и получить строго dict/list. Повторы при битом JSON."""
    last_err = ""
    for attempt in range(1, retries + 2):
        raw = backend.chat(system, user, temperature=temperature, json_mode=True)
        data = extract_json(raw)
        if isinstance(data, (dict, list)):
            return data
        last_err = (raw or "")[:300].replace("\n", " ")
        log(f"    [llm:{label}] попытка {attempt}: JSON не разобран, повтор...")
        # подсказка модели, что именно сломалось
        user = (user + "\n\n[REMEMBER] Your previous reply was not valid JSON "
                "(it started with: " + last_err[:120] + "). Return ONLY a valid JSON object.")
    raise LLMError(f"LLM не вернула валидный JSON ({label}): {last_err}")
