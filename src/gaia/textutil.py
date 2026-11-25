
"""Funções de tratamento e classificação textual do GAIA."""

import re
import unicodedata


BLANKS = {"", "..", "n/a", "na", "nan", "none", "null", "?"}


def clean(value) -> str:
    """Remove espaços extras e caracteres invisíveis."""

    if value is None:
        return ""

    s = str(value)

    for bad in (
        "\u00a0",
        "\u200b",
        "\u200c",
        "\u200d",
        "\ufeff"
    ):
        s = s.replace(
            bad,
            " " if bad == "\u00a0" else ""
        )

    return re.sub(r"\s+", " ", s).strip()


def strip_accents(s: str) -> str:
    return "".join(
        c for c in unicodedata.normalize("NFKD", s)
        if not unicodedata.combining(c)
    )


def norm_key(value) -> str:
    """Gera uma chave textual para comparação."""

    s = strip_accents(clean(value)).lower()

    s = re.sub(r"[^a-z0-9]+", " ", s).strip()

    if s.startswith("the "):
        s = s[4:]

    return s


def classify_value(value, field_name=""):
    """Classifica a disponibilidade de um metadado."""

    text = clean(value).casefold()

    if text in {"", "..", "null", "none", "nan"}:
        return "MISSING"

    if field_name == "Genetic_Sex" and text == "u":
        return "UNKNOWN"

    if text in {"unknown", "desconhecido", "?"}:
        return "UNKNOWN"

    if re.match(r"^n/a\s*\(", text):
        return "CONTEXT_DEPENDENT"

    if text in {"n/a", "na"}:
        return "UNAVAILABLE"

    return "PRESENT"


def is_blank(value) -> bool:
    """Identifica marcadores sem conteúdo disponível."""

    return classify_value(value) in {
        "MISSING",
        "UNAVAILABLE",
        "CONTEXT_DEPENDENT"
    } or clean(value) == "?"
