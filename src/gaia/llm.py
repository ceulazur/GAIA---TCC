"""Cliente de LLM com cache em disco.

Backends:
    gemini: API remota.
    ollama: modelo local.
    llamacpp: modelo local servido por ``llama-server`` (llama.cpp).
    mock: testes automatizados.
"""

import hashlib
import json
import os
import re
import time
from pathlib import Path

import requests


class LLMError(Exception):
    pass


def parse_json_loose(text):
    """Extrai JSON de uma resposta do modelo."""

    if text is None:
        return None

    t = text.strip()
    t = re.sub(r"^```(?:json)?", "", t).strip()
    t = re.sub(r"```$", "", t).strip()

    try:
        return json.loads(t)

    except Exception:
        pass

    m = re.search(r"(\{.*\}|\[.*\])", t, re.S)

    if m:
        try:
            return json.loads(m.group(1))

        except Exception:
            return None

    return None


class LLM:

    def __init__(
        self,
        backend=None,
        cache_dir="cache/llm",
        min_interval=None,
        mock_fn=None,
    ):

        self.backend = (
            backend or os.environ.get("LLM_BACKEND", "gemini")
        ).lower()

        self.cache_dir = Path(cache_dir)

        self.cache_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.min_interval = (
            float(os.environ.get("LLM_MIN_INTERVAL_S", "4"))
            if min_interval is None
            else min_interval
        )

        # Um modelo local em CPU pode levar minutos por lote.
        self.timeout = float(
            os.environ.get(
                "LLM_TIMEOUT_S",
                "180" if self.backend == "gemini" else "1800",
            )
        )

        self.mock_fn = mock_fn

        self.batch_size = int(
            os.environ.get("LLM_BATCH_SIZE", "25")
        )

        self.stats = {
            "calls": 0,
            "cache_hits": 0,
            "tokens": 0,
            "seconds": 0.0,
            "parse_failures": 0,
            "failed_calls": 0,
            "http_attempts": 0,
            "http_errors": 0,
            "http_status_counts": {},
            "failed_seconds": 0.0,
        }

        self._last_call = 0.0

        if self.backend == "gemini":

            self.model = os.environ.get(
                "GEMINI_MODEL",
                "",
            )

        elif self.backend == "ollama":

            self.model = os.environ.get(
                "OLLAMA_MODEL",
                "",
            )

        elif self.backend == "llamacpp":

            # Entra na chave do cache: troque-o junto com o modelo servido.
            self.model = os.environ.get(
                "LLAMACPP_MODEL",
                "",
            )

        else:

            self.model = "mock"

    # ========================================================
    # API pública
    # ========================================================

    def complete_json(self, prompt, system=""):
        """Devolve o JSON da resposta ou None."""

        key = hashlib.sha256(
            json.dumps(
                [
                    self.backend,
                    self.model,
                    system,
                    prompt,
                ],
                ensure_ascii=False,
            ).encode()
        ).hexdigest()

        path = self.cache_dir / f"{key}.json"

        if path.exists():

            self.stats["cache_hits"] += 1

            text = json.loads(
                path.read_text(encoding="utf-8")
            )["text"]

        else:

            t0 = time.time()

            try:

                text, tokens = self._call(
                    prompt,
                    system,
                )

            except Exception:

                self.stats["failed_calls"] += 1

                self.stats["failed_seconds"] += (
                    time.time() - t0
                )

                raise

            self.stats["calls"] += 1
            self.stats["tokens"] += tokens

            self.stats["seconds"] += (
                time.time() - t0
            )

            path.write_text(
                json.dumps(
                    {
                        "text": text,
                        "model": self.model,
                        "backend": self.backend,
                    },
                    ensure_ascii=False,
                ),
                encoding="utf-8",
            )

        data = parse_json_loose(text)

        if data is None:

            self.stats["parse_failures"] += 1

        return data

    # ========================================================
    # Controle de intervalo entre chamadas
    # ========================================================

    def _wait(self):

        gap = self.min_interval - (
            time.time() - self._last_call
        )

        if gap > 0:

            time.sleep(gap)

        self._last_call = time.time()

    # ========================================================
    # Seleção do backend
    # ========================================================

    def _call(self, prompt, system):

        if self.backend == "mock":

            if self.mock_fn is None:

                return '{"results": []}', 0

            return self.mock_fn(prompt), 0

        if self.backend == "gemini":

            return self._gemini(prompt, system)

        if self.backend == "ollama":

            return self._ollama(prompt, system)

        if self.backend == "llamacpp":

            return self._llamacpp(prompt, system)

        raise LLMError(
            f"Backend desconhecido: {self.backend}"
        )

    # ========================================================
    # Requisições HTTP e tratamento de falhas
    # ========================================================

    def _post(self, url, headers, body):

        last = None

        for attempt in range(5):

            self._wait()

            self.stats["http_attempts"] += 1

            try:

                r = requests.post(
                    url,
                    headers=headers,
                    json=body,
                    timeout=self.timeout,
                )

                status = str(r.status_code)

                counts = self.stats["http_status_counts"]

                counts[status] = (
                    counts.get(status, 0) + 1
                )

                if r.status_code == 200:

                    return r.json()

                self.stats["http_errors"] += 1

                last = f"HTTP {r.status_code}"

                print(
                    f"[GAIA][LLM] {last} "
                    f"| tentativa {attempt + 1}/5",
                    flush=True,
                )

                if r.status_code in (
                    429,
                    500,
                    502,
                    503,
                    504,
                ):

                    if attempt < 4:

                        time.sleep(
                            min(60, 5 * 2 ** attempt)
                        )

                    continue

                break

            except requests.RequestException as e:

                self.stats["http_errors"] += 1

                last = type(e).__name__

                print(
                    f"[GAIA][LLM] {last} "
                    f"| tentativa {attempt + 1}/5",
                    flush=True,
                )

                if attempt < 4:

                    time.sleep(
                        min(60, 5 * 2 ** attempt)
                    )

        raise LLMError(
            f"Falha ao chamar o LLM: {last}"
        )

    # ========================================================
    # Backend Gemini
    # ========================================================

    def _gemini(self, prompt, system):

        key = os.environ.get("GEMINI_API_KEY")

        if not key or not self.model:

            raise LLMError(
                "Defina GEMINI_API_KEY e GEMINI_MODEL "
                "no arquivo .env"
            )

        url = (
            "https://generativelanguage.googleapis.com/"
            f"v1beta/models/{self.model}:generateContent"
        )

        body = {
            "contents": [
                {
                    "role": "user",
                    "parts": [
                        {"text": prompt}
                    ],
                }
            ],
            "generationConfig": {
                "temperature": 0,
                "responseMimeType": "application/json",
            },
        }

        if system:

            body["systemInstruction"] = {
                "parts": [
                    {"text": system}
                ]
            }

        data = self._post(
            url,
            {
                "x-goog-api-key": key,
                "Content-Type": "application/json",
            },
            body,
        )

        try:

            parts = data["candidates"][0]["content"]["parts"]

            text = "".join(
                p.get("text", "")
                for p in parts
                if not p.get("thought")
            )

        except (KeyError, IndexError):

            text = ""

        tokens = int(
            data.get(
                "usageMetadata",
                {},
            ).get(
                "totalTokenCount",
                0,
            )
        )

        return text, tokens

    # ========================================================
    # Backend Ollama
    # ========================================================

    def _ollama(self, prompt, system):

        if not self.model:

            raise LLMError(
                "Defina OLLAMA_MODEL no arquivo .env"
            )

        host = os.environ.get(
            "OLLAMA_HOST",
            "http://localhost:11434",
        )

        msgs = (
            [
                {
                    "role": "system",
                    "content": system,
                }
            ]
            if system
            else []
        )

        msgs.append(
            {
                "role": "user",
                "content": prompt,
            }
        )

        body = {
            "model": self.model,
            "messages": msgs,
            "stream": False,
            "format": "json",
            "options": {
                "temperature": 0,
                "seed": 42,
            },
        }

        data = self._post(
            f"{host}/api/chat",
            {
                "Content-Type": "application/json",
            },
            body,
        )

        text = data.get(
            "message",
            {},
        ).get(
            "content",
            "",
        )

        tokens = (
            int(data.get("prompt_eval_count", 0))
            + int(data.get("eval_count", 0))
        )

        return text, tokens

    # ========================================================
    # Backend llama.cpp (llama-server)
    # ========================================================

    def _llamacpp(self, prompt, system):

        if not self.model:

            raise LLMError(
                "Defina LLAMACPP_MODEL no arquivo .env"
            )

        host = os.environ.get(
            "LLAMACPP_HOST",
            "http://127.0.0.1:8080",
        )

        msgs = [{"role": "system", "content": system}] if system else []
        msgs.append({"role": "user", "content": prompt})

        data = self._post(
            f"{host}/v1/chat/completions",
            {"Content-Type": "application/json"},
            {
                "model": self.model,
                "messages": msgs,
                "stream": False,
                "temperature": 0,
                "seed": 42,
                "max_tokens": 4096,
                "response_format": {"type": "json_object"},
                "chat_template_kwargs": {"enable_thinking": False},
            },
        )

        usage = data.get("usage") or {}
        tokens = int(usage.get("prompt_tokens", 0)) + int(usage.get("completion_tokens", 0))

        return data["choices"][0]["message"].get("content") or "", tokens
