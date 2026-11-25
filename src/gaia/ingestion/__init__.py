
"""Camada de ingestão multiformato de metadados do GAIA."""

from .detector import (
    detect_format,
    detect_encoding,
    detect_delimiter,
)

from .readers import read_table
from .writers import write_table


__all__ = [
    "detect_format",
    "detect_encoding",
    "detect_delimiter",
    "read_table",
    "write_table",
]
