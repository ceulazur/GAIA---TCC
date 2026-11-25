
"""Interface de leitura e escrita de metadados tabulares.

Mantém a compatibilidade com os componentes existentes
e delega as operações à camada de ingestão multiformato.
"""

import pandas as pd

from .ingestion import (
    read_table as ingestion_read_table,
    write_table as ingestion_write_table,
)


def read_table(
    path,
    encoding=None,
    delimiter=None,
    sheet_name=0,
) -> pd.DataFrame:
    """Lê metadados utilizando a camada de ingestão."""

    return ingestion_read_table(
        path,
        encoding=encoding,
        delimiter=delimiter,
        sheet_name=sheet_name,
    )


def write_table(
    df: pd.DataFrame,
    path,
    encoding="utf-8",
    delimiter=None,
    sheet_name="Metadata",
    overwrite=True,
) -> None:
    """Exporta metadados utilizando a camada de ingestão."""

    ingestion_write_table(
        df,
        path,
        encoding=encoding,
        delimiter=delimiter,
        sheet_name=sheet_name,
        overwrite=overwrite,
    )
