
"""Identificação de formatos tabulares e codificação."""

import csv
from pathlib import Path


FORMATS = {
    ".csv": "csv",
    ".tsv": "tsv",
    ".janno": "tsv",
    ".xlsx": "xlsx",
    ".xls": "xls",
    ".json": "json",
    ".xml": "xml",
}


def detect_format(path):
    """Identifica o formato pela extensão do arquivo."""

    suffix = Path(path).suffix.lower()

    if suffix not in FORMATS:
        raise ValueError(
            f"Formato não suportado: {suffix}"
        )

    return FORMATS[suffix]


def detect_encoding(path):
    """Identifica a codificação de um arquivo textual."""

    raw = Path(path).read_bytes()

    if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
        return "utf-16"

    try:
        raw.decode("utf-8-sig")
        return "utf-8-sig"

    except UnicodeDecodeError:
        raw.decode("cp1252")
        return "cp1252"


def detect_delimiter(path, encoding):
    """Identifica o delimitador de um arquivo tabular."""

    if detect_format(path) == "tsv":
        return "\t"

    with open(
        path,
        encoding=encoding,
        newline="",
    ) as stream:

        sample = stream.read(65536)

    try:
        return csv.Sniffer().sniff(
            sample,
            delimiters=",;\t|",
        ).delimiter

    except csv.Error:
        return ","
