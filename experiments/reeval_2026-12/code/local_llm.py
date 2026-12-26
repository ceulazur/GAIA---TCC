"""GAIA LLM subclass: same prompts/system/cache/stats; HTTP goes to a local llama.cpp server."""
import os
from gaia.llm import LLM

class LocalLLM(LLM):
    def __init__(self, model_tag, cache_dir, url=None):
        super().__init__(backend='ollama', cache_dir=cache_dir, min_interval=0)
        self.model = model_tag
        self.url = url or os.environ.get('LOCAL_LLM_URL', 'http://127.0.0.1:8089')

    def _ollama(self, prompt, system):  # mirrors gaia.llm.LLM._ollama request semantics
        msgs = ([{'role': 'system', 'content': system}] if system else []) + [{'role': 'user', 'content': prompt}]
        body = {'messages': msgs, 'temperature': 0, 'seed': 42, 'stream': False,
                'response_format': {'type': 'json_object'},
                'chat_template_kwargs': {'enable_thinking': False}, 'max_tokens': 4096}
        data = self._post_local(f'{self.url}/v1/chat/completions', body)
        text = data['choices'][0]['message'].get('content', '') or ''
        u = data.get('usage', {})
        return text, int(u.get('prompt_tokens', 0)) + int(u.get('completion_tokens', 0))

    def _post_local(self, url, body, timeout=1800, attempts=3):
        """As gaia.llm.LLM._post (attempt/status bookkeeping) but with a CPU-appropriate timeout."""
        import requests, time
        from gaia.llm import LLMError
        sess = requests.Session(); sess.trust_env = False
        last = None
        for attempt in range(attempts):
            self.stats['http_attempts'] += 1
            try:
                r = sess.post(url, json=body, timeout=timeout)
                c = self.stats['http_status_counts']; c[str(r.status_code)] = c.get(str(r.status_code), 0) + 1
                if r.status_code == 200: return r.json()
                self.stats['http_errors'] += 1; last = f'HTTP {r.status_code}'
            except requests.RequestException as e:
                self.stats['http_errors'] += 1; last = type(e).__name__
            time.sleep(5)
        raise LLMError(f'Falha ao chamar o LLM: {last}')
