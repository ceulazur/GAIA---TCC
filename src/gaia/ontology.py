"""Leitura e consulta local de ontologias no formato OBO."""

import difflib
import re

from collections import defaultdict
from pathlib import Path

from .textutil import norm_key


_STOP = {"of", "the", "and", "a", "in"}


class Ontology:

    def __init__(self, prefix="UBERON:"):

        self.prefix = prefix

        # Identificador -> rótulo principal
        self.labels = {}

        # Texto normalizado -> conjunto de identificadores
        self.index = defaultdict(set)

        # Token -> conjunto de textos normalizados
        self._tokens = defaultdict(set)

    def add(self, term_id, label, synonyms=()):
        """Adiciona um conceito e seus sinônimos exatos."""

        self.labels[term_id] = label

        for text in (label, *synonyms):

            key = norm_key(text)

            if not key:
                continue

            self.index[key].add(term_id)

            for token in key.split():

                if token not in _STOP:
                    self._tokens[token].add(key)

    def has(self, term_id) -> bool:
        """Verifica se o identificador existe na ontologia."""

        return term_id in self.labels

    def label(self, term_id) -> str:
        """Retorna o rótulo principal do conceito."""

        return self.labels.get(term_id, "")

    def exact_matches(self, text):
        """Retorna todos os conceitos com correspondência exata."""

        key = norm_key(text)

        return sorted(self.index.get(key, set()))

    def is_ambiguous(self, text) -> bool:
        """Verifica se o texto corresponde a vários conceitos."""

        return len(self.exact_matches(text)) > 1

    def exact(self, text):
        """Retorna um identificador apenas se a associação for única."""

        matches = self.exact_matches(text)

        if len(matches) == 1:
            return matches[0]

        return None

    def candidates(self, text, k=8):
        """Retorna candidatos ordenados por similaridade textual.

        A similaridade não constitui confirmação semântica.
        """

        query = norm_key(text)

        if not query or k <= 0:
            return []

        keys = set()

        for token in query.split():
            keys.update(self._tokens.get(token, set()))

        if query in self.index:
            keys.add(query)

        if not keys:

            keys = set(
                difflib.get_close_matches(
                    query,
                    list(self.index),
                    n=30,
                    cutoff=0.6,
                )
            )

        scored = {}

        for key in keys:

            score = difflib.SequenceMatcher(
                None,
                query,
                key,
            ).ratio()

            for term_id in self.index[key]:

                if score > scored.get(term_id, 0):
                    scored[term_id] = score

        ranked = sorted(
            scored.items(),
            key=lambda item: (-item[1], item[0]),
        )[:k]

        return [
            (
                term_id,
                self.labels[term_id],
                round(score, 3),
            )
            for term_id, score in ranked
        ]


def load_obo(path, prefix="UBERON:") -> Ontology:
    """Carrega conceitos ativos e sinônimos EXACT de um OBO."""

    onto = Ontology(prefix)

    current = None
    in_term = False

    def flush():

        if (
            current
            and current.get("id", "").startswith(prefix)
            and current.get("name")
            and not current.get("obsolete")
        ):

            onto.add(
                current["id"],
                current["name"],
                current.get("syn", []),
            )

    with Path(path).open(encoding="utf-8") as file:

        for line in file:

            line = line.strip()

            if line.startswith("["):

                if in_term:
                    flush()

                in_term = line == "[Term]"

                current = (
                    {"syn": []}
                    if in_term
                    else None
                )

                continue

            if not in_term or not line:
                continue

            if line.startswith("id: "):

                current["id"] = line[4:].strip()

            elif line.startswith("name: "):

                current["name"] = line[6:].strip()

            elif line.startswith("is_obsolete: true"):

                current["obsolete"] = True

            elif line.startswith("synonym: "):

                match = re.match(
                    r'synonym:\s+"((?:\\.|[^"\\])*)"\s+'
                    r'(EXACT|RELATED|NARROW|BROAD)',
                    line,
                )

                if match and match.group(2) == "EXACT":

                    synonym = match.group(1)
                    synonym = synonym.replace(r'\"', '"')
                    synonym = synonym.replace(r"\\", "\\")

                    current["syn"].append(synonym)

    if in_term:
        flush()

    return onto