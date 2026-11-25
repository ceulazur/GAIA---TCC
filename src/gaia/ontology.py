"""Leitura local de um arquivo OBO (ex.: Uberon) e busca de termos. Não precisa de internet."""
import difflib
import re
from collections import defaultdict
from pathlib import Path

from .textutil import norm_key

_STOP = {"of", "the", "and", "a", "in"}


class Ontology:
    def __init__(self, prefix="UBERON:"):
        self.prefix = prefix
        self.labels = {}                # id -> rótulo principal
        self.index = {}                 # chave normalizada -> id (rótulo ou sinônimo EXACT)
        self._tokens = defaultdict(set)  # token -> conjunto de chaves

    # --- construção ---
    def add(self, term_id, label, synonyms=()):
        self.labels[term_id] = label
        for text in (label, *synonyms):
            k = norm_key(text)
            if not k or k in self.index:
                continue
            self.index[k] = term_id
            for tok in k.split():
                if tok not in _STOP:
                    self._tokens[tok].add(k)

    # --- consulta ---
    def has(self, term_id) -> bool:
        return term_id in self.labels

    def label(self, term_id) -> str:
        return self.labels.get(term_id, "")

    def exact(self, text):
        """ID se o texto for exatamente um rótulo ou sinônimo exato; senão None."""
        return self.index.get(norm_key(text))

    def candidates(self, text, k=8):
        """Lista [(id, rótulo, pontuação)] dos termos mais parecidos com `text`."""
        q = norm_key(text)
        if not q:
            return []
        keys = set()
        for tok in q.split():
            keys |= self._tokens.get(tok, set())
        if not keys:
            keys = set(difflib.get_close_matches(q, list(self.index), n=30, cutoff=0.6))
        scored = {}
        for key in keys:
            score = difflib.SequenceMatcher(None, q, key).ratio()
            tid = self.index[key]
            if score > scored.get(tid, 0):
                scored[tid] = score
        ranked = sorted(scored.items(), key=lambda kv: -kv[1])[:k]
        return [(tid, self.labels[tid], round(sc, 3)) for tid, sc in ranked]


def load_obo(path, prefix="UBERON:") -> Ontology:
    onto = Ontology(prefix)
    cur = None
    in_term = False

    def flush():
        if cur and cur.get("id", "").startswith(prefix) and cur.get("name") and not cur.get("obsolete"):
            onto.add(cur["id"], cur["name"], cur.get("syn", []))

    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if line.startswith("["):
            if in_term:
                flush()
            in_term = line == "[Term]"
            cur = {"syn": []} if in_term else None
            continue
        if not in_term or not line:
            continue
        if line.startswith("id: "):
            cur["id"] = line[4:].strip()
        elif line.startswith("name: "):
            cur["name"] = line[6:].strip()
        elif line.startswith("is_obsolete: true"):
            cur["obsolete"] = True
        elif line.startswith("synonym: "):
            m = re.match(r'synonym:\s+"(.*?)"\s+(EXACT|RELATED|NARROW|BROAD)', line)
            if m and m.group(2) == "EXACT":
                cur["syn"].append(m.group(1))
    if in_term:
        flush()
    return onto
