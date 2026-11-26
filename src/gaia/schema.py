"""Catálogo de capacidades e resolução do esquema operacional do GAIA."""

from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Optional

import yaml


# Marcadores de ausência de informação.
MISSING_VALUES = {
    "", "..", "na", "n/a", "nan", "none", "null",
    "unknown", "not provided", "not applicable",
    "missing", "unspecified",
}


# Conceitos que podem representar identificadores de registros.
# A ordem representa preferência, não equivalência semântica.
IDENTIFIER_CONCEPTS = (
    "Run_ID",
    "Poseidon_ID",
    "Experiment_ID",
    "Sample_ID",
    "Individual_ID",
    "Record_ID",
)


@dataclass(frozen=True)
class Field:
    name: str
    kind: str
    values: tuple = ()
    min: Optional[float] = None
    max: Optional[float] = None
    ontology: Optional[str] = None

    @property
    def target_col(self) -> str:
        """Coluna de destino da operação de curadoria."""
        if self.kind == "ontology":
            return f"{self.name}_ID"

        return self.name


@dataclass
class Schema:
    id_column: str
    fields: list = field(default_factory=list)

    def get(self, name: str) -> Field:
        for f in self.fields:
            if f.name == name:
                return f

        raise KeyError(name)

    def names(self) -> list:
        return [f.name for f in self.fields]

    def ontology_fields(self) -> list:
        return [
            f for f in self.fields
            if f.kind == "ontology"
        ]

    def plain_fields(self) -> list:
        return [
            f for f in self.fields
            if f.kind != "ontology"
        ]

    def to_dict(self) -> dict:
        """Representação serializável do esquema."""
        return {
            "id_column": self.id_column,
            "fields": {
                f.name: {
                    key: value
                    for key, value in asdict(f).items()
                    if key != "name"
                }
                for f in self.fields
            },
        }


@dataclass
class SchemaResolution:
    """Resultado da resolução do esquema para um dataset."""

    schema: Schema

    identifier_candidates: list = field(
        default_factory=list
    )

    inactive_fields: list = field(
        default_factory=list
    )

    identifier_method: str = ""

    warnings: list = field(
        default_factory=list
    )

    def to_dict(self) -> dict:
        return {
            "schema": self.schema.to_dict(),
            "identifier_candidates": (
                self.identifier_candidates
            ),
            "inactive_fields": self.inactive_fields,
            "identifier_method": self.identifier_method,
            "warnings": self.warnings,
        }


def load_schema(path="config/fields.yaml") -> Schema:
    """Carrega o catálogo de capacidades configurado."""

    cfg = yaml.safe_load(
        Path(path).read_text(encoding="utf-8")
    )

    fields = []

    for name, spec in cfg["fields"].items():

        fields.append(
            Field(
                name=name,
                kind=spec["kind"],
                values=tuple(spec.get("values", [])),
                min=spec.get("min"),
                max=spec.get("max"),
                ontology=spec.get("ontology"),
            )
        )

    return Schema(
        id_column=cfg["id_column"],
        fields=fields,
    )


def profile_identifier(df, column) -> dict:
    """Avalia a completude e unicidade de um identificador."""

    if column not in df.columns:
        raise ValueError(
            f"Coluna inexistente: {column}"
        )

    values = (
        df[column]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    missing_mask = (
        values.str.casefold().isin(MISSING_VALUES)
    )

    present = values[~missing_mask]

    total = len(values)
    missing = int(missing_mask.sum())
    distinct = int(present.nunique())

    duplicates = int(
        present.duplicated(keep=False).sum()
    )

    return {
        "column": column,
        "records": total,
        "present": len(present),
        "missing": missing,
        "distinct": distinct,
        "duplicate_records": duplicates,
        "complete": total > 0 and missing == 0,
        "unique": (
            total > 0
            and missing == 0
            and distinct == total
        ),
        "eligible": (
            total > 0
            and missing == 0
            and distinct == total
        ),
    }


def find_identifier_candidates(
    df,
    catalog,
    blocked_fields=None,
) -> list:
    """Investiga identificadores semanticamente conhecidos."""

    blocked = set(blocked_fields or [])

    preferred = list(
        dict.fromkeys([
            *IDENTIFIER_CONCEPTS,
            catalog.id_column,
        ])
    )

    candidates = []

    for column in preferred:

        if column not in df.columns:
            continue

        if column in blocked:
            continue

        candidates.append(
            profile_identifier(df, column)
        )

    return candidates


def resolve_schema(
    df,
    catalog,
    *,
    blocked_fields=None,
    id_column=None,
) -> SchemaResolution:
    """Resolve as capacidades aplicáveis à tabela recebida.

    A função não altera os dados e não cria identificadores.

    Parâmetros
    ----------
    df:
        Tabela após o mapeamento semântico.

    catalog:
        Catálogo de capacidades carregado de fields.yaml.

    blocked_fields:
        Campos cuja interpretação não foi aprovada.

    id_column:
        Identificador explicitamente selecionado pelo usuário.
    """

    blocked = set(blocked_fields or [])

    warnings = []
    active_fields = []
    inactive_fields = []

    # --------------------------------------------------------
    # 1. Seleção das capacidades aplicáveis
    # --------------------------------------------------------

    for capability in catalog.fields:

        name = capability.name

        if name in blocked:

            inactive_fields.append({
                "field": name,
                "reason": "MAPPING_BLOCKED",
            })

        elif name not in df.columns:

            inactive_fields.append({
                "field": name,
                "reason": "NOT_PRESENT",
            })

        elif capability.target_col in blocked:

            inactive_fields.append({
                "field": name,
                "reason": "TARGET_BLOCKED",
            })

        else:

            active_fields.append(capability)

    # --------------------------------------------------------
    # 2. Identificadores candidatos
    # --------------------------------------------------------

    candidates = find_identifier_candidates(
        df,
        catalog,
        blocked_fields=blocked,
    )

    selected = ""
    method = ""

    # --------------------------------------------------------
    # 3. Seleção explícita pelo pesquisador
    # --------------------------------------------------------

    if id_column is not None:

        if id_column not in df.columns:

            raise ValueError(
                f"Identificador inexistente: {id_column}"
            )

        if id_column in blocked:

            raise ValueError(
                f"Identificador bloqueado: {id_column}"
            )

        profile = profile_identifier(
            df,
            id_column,
        )

        if not profile["eligible"]:

            raise ValueError(
                "O identificador selecionado contém "
                "valores ausentes ou repetidos."
            )

        selected = id_column
        method = "HUMAN_SELECTED"

        if not any(
            c["column"] == id_column
            for c in candidates
        ):
            candidates.append(profile)

    # --------------------------------------------------------
    # 4. Seleção automática conservadora
    # --------------------------------------------------------

    else:

        eligible = [
            candidate
            for candidate in candidates
            if candidate["eligible"]
        ]

        if eligible:

            selected = eligible[0]["column"]
            method = "AUTOMATIC_CANDIDATE"

            warnings.append(
                "Identificador selecionado por conceito, "
                "completude e unicidade. Sua granularidade "
                "científica deve ser confirmada."
            )

            if len(eligible) > 1:

                warnings.append(
                    "Mais de um identificador elegível foi "
                    "encontrado. Confirme a unidade "
                    "de representação dos registros."
                )

        else:

            method = "NOT_IDENTIFIED"

            warnings.append(
                "Nenhum identificador elegível foi encontrado. "
                "A posição original da linha deverá ser "
                "utilizada para rastreabilidade."
            )

    # --------------------------------------------------------
    # 5. Proteção do identificador selecionado
    # --------------------------------------------------------

    protected_fields = []

    for capability in active_fields:

        if (
            capability.name == selected
            or capability.target_col == selected
        ):

            inactive_fields.append({
                "field": capability.name,
                "reason": "PROTECTED_IDENTIFIER",
            })

        else:

            protected_fields.append(capability)

    active_fields = protected_fields

    if not active_fields:

        warnings.append(
            "Nenhuma capacidade de curadoria ativa "
            "é aplicável aos campos reconhecidos."
        )

    # --------------------------------------------------------
    # 6. Construção do esquema operacional
    # --------------------------------------------------------

    operational_schema = Schema(
        id_column=selected,
        fields=active_fields,
    )

    return SchemaResolution(
        schema=operational_schema,
        identifier_candidates=candidates,
        inactive_fields=inactive_fields,
        identifier_method=method,
        warnings=warnings,
    )