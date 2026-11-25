
"""Exportação multiformato de metadados tabulares."""

import csv
import json

from pathlib import Path

from .detector import detect_format
from .readers import normalize_dataframe


# ============================================================
# CSV, TSV E JANNO
# ============================================================

def write_delimited(df, path, encoding="utf-8", delimiter=None):
    """Exporta metadados para arquivos delimitados."""

    file_format = detect_format(path)

    if delimiter is None:
        delimiter = "," if file_format == "csv" else "\t"

    df.to_csv(
        path,
        sep=delimiter,
        index=False,
        encoding=encoding,
        quoting=csv.QUOTE_MINIMAL,
    )


# ============================================================
# EXCEL
# ============================================================

def write_excel(df, path, sheet_name="Metadata"):
    """Exporta metadados para uma planilha Excel."""

    from openpyxl import Workbook

    workbook = Workbook()

    worksheet = workbook.active
    worksheet.title = sheet_name

    worksheet.append(list(df.columns))

    for row in df.itertuples(index=False, name=None):
        worksheet.append(list(row))

    # Preserva os valores como texto e impede que
    # expressões iniciadas por "=" sejam gravadas
    # como fórmulas do Excel.

    for row in worksheet.iter_rows():
        for cell in row:
            cell.data_type = "s"
            cell.number_format = "@"

    workbook.save(path)


# ============================================================
# JSON
# ============================================================

def write_json(df, path, encoding="utf-8"):
    """Exporta metadados como uma lista de registros JSON."""

    records = df.to_dict(orient="records")

    with open(path, "w", encoding=encoding) as stream:

        json.dump(
            records,
            stream,
            ensure_ascii=False,
            indent=2,
        )


# ============================================================
# INTERFACE PRINCIPAL DE EXPORTAÇÃO
# ============================================================

def write_table(
    df,
    path,
    encoding="utf-8",
    delimiter=None,
    sheet_name="Metadata",
    overwrite=False,
):
    """Exporta uma tabela para um formato suportado."""

    path = Path(path)

    file_format = detect_format(path)

    supported = {"csv", "tsv", "xlsx", "json"}

    if file_format not in supported:
        raise ValueError(
            f"Formato de exportação não suportado: "
            f"{path.suffix}"
        )

    if path.exists() and not overwrite:
        raise FileExistsError(
            f"O arquivo já existe: {path}. "
            "Utilize overwrite=True para substituí-lo."
        )

    result = normalize_dataframe(df)

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    if file_format in {"csv", "tsv"}:

        write_delimited(
            result,
            path,
            encoding=encoding,
            delimiter=delimiter,
        )

    elif file_format == "xlsx":

        write_excel(
            result,
            path,
            sheet_name=sheet_name,
        )

    elif file_format == "json":

        write_json(
            result,
            path,
            encoding=encoding,
        )
