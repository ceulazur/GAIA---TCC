
"""Leitura multiformato de metadados para representação tabular."""

import csv
import json

from pathlib import Path

import pandas as pd
from defusedxml import ElementTree

from .detector import (
    detect_format,
    detect_encoding,
    detect_delimiter,
)


def validate_columns(columns):
    """Valida os nomes das colunas."""

    names = [str(column) for column in columns]

    if any(not name.strip() for name in names):
        raise ValueError("Existem colunas sem identificação.")

    if len(names) != len(set(names)):
        raise ValueError("Existem nomes de colunas duplicados.")


def to_text(value):
    """Converte valores escalares em texto, preservando ausências."""

    if value is None:
        return ""

    if isinstance(value, (dict, list)):
        raise ValueError(
            "Estruturas hierárquicas não são suportadas."
        )

    if pd.isna(value):
        return ""

    return str(value)


def normalize_dataframe(df):
    """Padroniza a representação interna, não o conteúdo científico."""

    validate_columns(df.columns)

    result = df.copy()

    result.columns = [
        str(column) for column in result.columns
    ]

    for column in result.columns:
        result[column] = result[column].map(to_text)

    return result


# ============================================================
# CSV, TSV E JANNO
# ============================================================

def read_delimited(path, encoding=None, delimiter=None):
    """Lê arquivos delimitados preservando os valores textuais."""

    encoding = encoding or detect_encoding(path)

    delimiter = delimiter or detect_delimiter(
        path,
        encoding,
    )

    with open(
        path,
        encoding=encoding,
        newline="",
    ) as stream:

        reader = csv.reader(
            stream,
            delimiter=delimiter,
            strict=True,
        )

        header = next(reader, None)

        if not header:
            raise ValueError("Arquivo vazio ou sem cabeçalho.")

        validate_columns(header)

        records = []

        for row in reader:

            if len(row) != len(header):
                raise ValueError(
                    f"Linha {reader.line_num}: "
                    "quantidade de campos incompatível "
                    "com o cabeçalho."
                )

            records.append(row)

    return pd.DataFrame(
        records,
        columns=header,
        dtype=str,
    )


# ============================================================
# EXCEL
# ============================================================

def read_excel(path, sheet_name=0):
    """Lê uma aba de uma planilha Excel."""

    file_format = detect_format(path)

    engine = (
        "openpyxl"
        if file_format == "xlsx"
        else "xlrd"
    )

    raw = pd.read_excel(
        path,
        sheet_name=sheet_name,
        engine=engine,
        header=None,
        dtype=str,
        keep_default_na=False,
        na_filter=False,
    )

    if not isinstance(raw, pd.DataFrame):
        raise ValueError(
            "Selecione apenas uma aba por leitura."
        )

    if raw.empty:
        raise ValueError("A planilha está vazia.")

    header = raw.iloc[0].tolist()

    validate_columns(header)

    df = raw.iloc[1:].copy()

    df.columns = header

    return normalize_dataframe(
        df.reset_index(drop=True)
    )


# ============================================================
# JSON
# ============================================================

def unique_json_object(pairs):
    """Impede a perda silenciosa de chaves JSON duplicadas."""

    result = {}

    for key, value in pairs:

        if key in result:
            raise ValueError(
                f"Chave JSON duplicada: {key}"
            )

        result[key] = value

    return result


def read_json(path, encoding=None):
    """Lê uma lista de registros JSON planos."""

    encoding = encoding or detect_encoding(path)

    with open(path, encoding=encoding) as stream:

        data = json.load(
            stream,
            object_pairs_hook=unique_json_object,
            parse_int=str,
            parse_float=str,
        )

    # Aceita uma lista direta ou um objeto
    # contendo exclusivamente a chave "records".

    if isinstance(data, dict):

        if set(data) == {"records"}:
            data = data["records"]

        else:
            raise ValueError(
                "Estrutura JSON não reconhecida. "
                "Utilize uma lista de registros ou "
                "um objeto contendo apenas 'records'."
            )

    if not isinstance(data, list) or not data:
        raise ValueError(
            "O JSON deve conter uma lista não vazia."
        )

    records = []

    for record in data:

        if not isinstance(record, dict):
            raise ValueError(
                "Cada registro JSON deve ser um objeto."
            )

        records.append({
            key: to_text(value)
            for key, value in record.items()
        })

    df = pd.DataFrame(records).fillna("")

    return normalize_dataframe(df)


# ============================================================
# XML
# ============================================================

def read_xml(path):
    """Lê documentos XML com registros planos e repetidos."""

    root = ElementTree.parse(path).getroot()

    elements = list(root)

    if not elements:
        raise ValueError(
            "O XML não contém registros."
        )

    if root.attrib or (root.text or "").strip():
        raise ValueError(
            "Atributos ou conteúdo adicional na raiz "
            "não são suportados."
        )

    record_tags = {
        element.tag for element in elements
    }

    if len(record_tags) != 1:
        raise ValueError(
            "O XML deve possuir elementos de registro "
            "com a mesma identificação."
        )

    records = []

    for element in elements:

        record = dict(element.attrib)

        if (
            (element.text or "").strip()
            or (element.tail or "").strip()
        ):
            raise ValueError(
                "Conteúdo XML misto não suportado."
            )

        for child in element:

            if (
                len(child)
                or child.attrib
                or (child.tail or "").strip()
            ):
                raise ValueError(
                    "Estrutura XML hierárquica "
                    "ou complexa não suportada."
                )

            if child.tag in record:
                raise ValueError(
                    f"Campo XML duplicado: {child.tag}"
                )

            record[child.tag] = child.text or ""

        if not record:
            raise ValueError(
                "Registro XML sem campos."
            )

        records.append(record)

    df = pd.DataFrame(records).fillna("")

    return normalize_dataframe(df)


# ============================================================
# INTERFACE PRINCIPAL DE LEITURA
# ============================================================

def read_table(
    path,
    encoding=None,
    delimiter=None,
    sheet_name=0,
):
    """Identifica e lê um formato de metadados suportado."""

    path = Path(path)

    if not path.is_file():
        raise FileNotFoundError(
            f"Arquivo não encontrado: {path}"
        )

    file_format = detect_format(path)

    if file_format in {"csv", "tsv"}:

        return read_delimited(
            path,
            encoding=encoding,
            delimiter=delimiter,
        )

    if file_format in {"xlsx", "xls"}:

        return read_excel(
            path,
            sheet_name=sheet_name,
        )

    if file_format == "json":

        return read_json(
            path,
            encoding=encoding,
        )

    if file_format == "xml":

        return read_xml(path)

    raise ValueError(
        f"Formato não suportado: {file_format}"
    )
