
"""Testes da camada de ingestão multiformato do GAIA."""

import json

import pandas as pd
import pytest

from gaia.ingestion import (
    detect_format,
    read_table,
    write_table,
)


@pytest.fixture
def metadata():
    """Metadados fictícios para testes de ingestão."""

    return pd.DataFrame({
        "sample_id": ["001", "002", "002", "004"],
        "sexo": ["M", "F", "F", "U"],
        "material": ["Dente", "Fêmur", "Fêmur", ".."],
        "pais": ["Brasil", "NA", "NA", ""],
    })


# ============================================================
# IDENTIFICAÇÃO DOS FORMATOS
# ============================================================

@pytest.mark.parametrize(
    "extension,expected",
    [
        (".csv", "csv"),
        (".tsv", "tsv"),
        (".janno", "tsv"),
        (".xlsx", "xlsx"),
        (".xls", "xls"),
        (".json", "json"),
        (".xml", "xml"),
    ],
)
def test_detect_format(extension, expected):

    assert detect_format(
        f"metadata{extension}"
    ) == expected


def test_unsupported_format():

    with pytest.raises(ValueError):
        detect_format("metadata.pdf")


# ============================================================
# LEITURA DE ARQUIVOS DELIMITADOS
# ============================================================

@pytest.mark.parametrize("delimiter", [",", ";"])
def test_read_csv(tmp_path, delimiter):

    path = tmp_path / "metadata.csv"

    path.write_text(
        f"id{delimiter}material\n"
        f"001{delimiter}Dente\n"
        f"002{delimiter}Fêmur\n",
        encoding="utf-8",
    )

    df = read_table(path)

    assert len(df) == 2
    assert df.loc[0, "id"] == "001"
    assert df.loc[1, "material"] == "Fêmur"


def test_read_cp1252(tmp_path):

    path = tmp_path / "metadata.csv"

    path.write_text(
        "id,material\n001,Fêmur\n",
        encoding="cp1252",
    )

    df = read_table(path)

    assert df.loc[0, "material"] == "Fêmur"


@pytest.mark.parametrize("extension", [".tsv", ".janno"])
def test_read_tabular(tmp_path, extension):

    path = tmp_path / f"metadata{extension}"

    path.write_text(
        "id\tmaterial\n001\tDente\n",
        encoding="utf-8",
    )

    df = read_table(path)

    assert df.loc[0, "id"] == "001"
    assert df.loc[0, "material"] == "Dente"


# ============================================================
# LEITURA E ESCRITA
# ============================================================

@pytest.mark.parametrize(
    "extension",
    [".csv", ".tsv", ".janno", ".xlsx", ".json"],
)
def test_roundtrip(tmp_path, metadata, extension):
    """Verifica se os dados permanecem iguais após exportação."""

    path = tmp_path / f"metadata{extension}"

    write_table(metadata, path)

    result = read_table(path)

    pd.testing.assert_frame_equal(
        metadata,
        result,
        check_dtype=False,
    )


def test_preserve_missing_markers(tmp_path):

    path = tmp_path / "metadata.csv"

    path.write_text(
        "id,value\n"
        "001,NA\n"
        "002,..\n"
        "003,n/a\n"
        "004,\n"
        "005,unknown\n",
        encoding="utf-8",
    )

    df = read_table(path)

    assert df["value"].tolist() == [
        "NA",
        "..",
        "n/a",
        "",
        "unknown",
    ]


def test_preserve_duplicate_records(tmp_path, metadata):

    path = tmp_path / "metadata.csv"

    write_table(metadata, path)

    df = read_table(path)

    assert len(df) == 4
    assert df["sample_id"].tolist() == [
        "001",
        "002",
        "002",
        "004",
    ]

    assert df.duplicated().sum() == 1


# ============================================================
# JSON
# ============================================================

def test_read_json_records(tmp_path):

    path = tmp_path / "metadata.json"

    data = [
        {"id": "001", "material": "Dente"},
        {"id": "002", "material": "Fêmur"},
    ]

    path.write_text(
        json.dumps(data, ensure_ascii=False),
        encoding="utf-8",
    )

    df = read_table(path)

    assert len(df) == 2
    assert df.loc[0, "id"] == "001"


def test_read_json_wrapper(tmp_path):

    path = tmp_path / "metadata.json"

    data = {
        "records": [
            {"id": "001", "material": "Dente"}
        ]
    }

    path.write_text(
        json.dumps(data),
        encoding="utf-8",
    )

    df = read_table(path)

    assert df.loc[0, "material"] == "Dente"


def test_reject_nested_json(tmp_path):

    path = tmp_path / "metadata.json"

    path.write_text(
        '[{"id": "001", "material": {"name": "Dente"}}]',
        encoding="utf-8",
    )

    with pytest.raises(ValueError):
        read_table(path)


def test_reject_duplicate_json_keys(tmp_path):

    path = tmp_path / "metadata.json"

    path.write_text(
        '[{"id": "001", "id": "002"}]',
        encoding="utf-8",
    )

    with pytest.raises(ValueError):
        read_table(path)


# ============================================================
# XML
# ============================================================

def test_read_xml(tmp_path):

    path = tmp_path / "metadata.xml"

    path.write_text(
        """
        <samples>
            <sample>
                <id>001</id>
                <material>Dente</material>
            </sample>
            <sample>
                <id>002</id>
                <material>Fêmur</material>
            </sample>
        </samples>
        """,
        encoding="utf-8",
    )

    df = read_table(path)

    assert len(df) == 2
    assert df.loc[0, "id"] == "001"
    assert df.loc[1, "material"] == "Fêmur"


def test_reject_nested_xml(tmp_path):

    path = tmp_path / "metadata.xml"

    path.write_text(
        """
        <samples>
            <sample>
                <id>001</id>
                <material>
                    <name>Dente</name>
                </material>
            </sample>
        </samples>
        """,
        encoding="utf-8",
    )

    with pytest.raises(ValueError):
        read_table(path)


# ============================================================
# SEGURANÇA E INTEGRIDADE
# ============================================================

def test_reject_duplicate_columns(tmp_path):

    path = tmp_path / "metadata.csv"

    path.write_text(
        "id,id\n001,002\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError):
        read_table(path)


def test_reject_empty_columns(tmp_path):

    path = tmp_path / "metadata.csv"

    path.write_text(
        "id,\n001,Dente\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError):
        read_table(path)


def test_reject_inconsistent_rows(tmp_path):

    path = tmp_path / "metadata.csv"

    path.write_text(
        "id,material\n001,Dente,Extra\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError):
        read_table(path, delimiter=",")


def test_prevent_overwrite(tmp_path, metadata):

    path = tmp_path / "metadata.csv"

    write_table(metadata, path)

    with pytest.raises(FileExistsError):
        write_table(metadata, path)


def test_allow_explicit_overwrite(tmp_path, metadata):

    path = tmp_path / "metadata.csv"

    write_table(metadata, path)

    updated = metadata.copy()
    updated.loc[0, "material"] = "Molar"

    write_table(
        updated,
        path,
        overwrite=True,
    )

    df = read_table(path)

    assert df.loc[0, "material"] == "Molar"


def test_excel_preserves_text(tmp_path):

    from openpyxl import load_workbook

    path = tmp_path / "metadata.xlsx"

    df = pd.DataFrame({
        "id": ["000123"],
        "value": ["=1+1"],
    })

    write_table(df, path)

    workbook = load_workbook(path)

    worksheet = workbook.active

    assert worksheet["A2"].value == "000123"
    assert worksheet["B2"].value == "=1+1"
    assert worksheet["B2"].data_type == "s"

    workbook.close()