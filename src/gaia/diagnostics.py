"""Diagnóstico da qualidade dos metadados do GAIA.

O diagnóstico é não destrutivo: identifica ocorrências,
classifica problemas e apresenta recomendações sem alterar
os metadados originais.
"""

from collections import Counter
from dataclasses import dataclass, asdict

from . import rules
from .textutil import classify_value, clean


# ============================================================
# Modelo de diagnóstico
# ============================================================

@dataclass
class Diagnostic:

    code: str
    category: str
    field: str
    description: str
    scientific_impact: str
    capability: str
    recommendation: str

    record_id: str = ""
    source_row: int | None = None
    original_value: str = ""
    severity: str = "INFO"
    status: str = "DETECTED"
    suggested_value: str | None = None

    def to_dict(self):
        return asdict(self)


# ============================================================
# Diagnóstico estrutural
# ============================================================

def diagnose_structure(df, schema):
    """Identifica campos esperados ausentes."""

    diagnostics = []

    expected_fields = list(dict.fromkeys([
        schema.id_column,
        *schema.names(),
    ]))

    for field_name in expected_fields:

        if field_name not in df.columns:

            diagnostics.append(
                Diagnostic(
                    code="D01",
                    category="STRUCTURE",
                    field=field_name,
                    description="Coluna esperada ausente.",
                    scientific_impact=(
                        "Limita as verificações relacionadas "
                        "a este metadado."
                    ),
                    capability="DETECT_ONLY",
                    recommendation=(
                        "Verificar o mapeamento das colunas "
                        "ou consultar a fonte original."
                    ),
                    severity="WARNING",
                    status="REVIEW_REQUIRED",
                )
            )

    return diagnostics


# ============================================================
# Perfil de disponibilidade
# ============================================================

def profile_completeness(df, fields):
    """Calcula a disponibilidade dos campos selecionados."""

    profiles = []

    for field_name in fields:

        if field_name not in df.columns:
            continue

        classifications = [
            classify_value(value, field_name)
            for value in df[field_name]
        ]

        counts = Counter(classifications)

        total = len(df)
        present = counts.get("PRESENT", 0)

        profiles.append({
            "field": field_name,
            "total": total,
            "present": present,
            "missing": counts.get("MISSING", 0),
            "unknown": counts.get("UNKNOWN", 0),
            "unavailable": counts.get("UNAVAILABLE", 0),
            "context_dependent": counts.get(
                "CONTEXT_DEPENDENT", 0
            ),
            "classification_counts": dict(counts),
            "availability_pct": round(
                present / total * 100, 2
            ) if total else None,
        })

    return profiles


# ============================================================
# Diagnóstico de identificadores
# ============================================================

def diagnose_identifiers(df, id_column):
    """Identifica IDs ausentes e repetidos.

    Nenhum identificador é criado e nenhum registro é removido.
    """

    diagnostics = []

    if id_column not in df.columns:
        return diagnostics

    identifiers = [
        clean(value)
        for value in df[id_column]
    ]

    counts = Counter(
        value
        for value in identifiers
        if classify_value(value, id_column) == "PRESENT"
    )

    for position, (raw, identifier) in enumerate(
        zip(df[id_column], identifiers),
        start=1,
    ):

        classification = classify_value(
            identifier,
            id_column,
        )

        if classification != "PRESENT":

            diagnostics.append(
                Diagnostic(
                    code="D02",
                    category="IDENTIFICATION",
                    field=id_column,
                    source_row=position,
                    original_value=str(raw),
                    description=(
                        "Identificador ausente ou indisponível."
                    ),
                    scientific_impact=(
                        "Dificulta a identificação e a "
                        "rastreabilidade do registro."
                    ),
                    capability="DETECT_ONLY",
                    recommendation=(
                        "Consultar a fonte original. "
                        "Não inventar identificadores."
                    ),
                    severity="WARNING",
                    status="REVIEW_REQUIRED",
                )
            )

        elif counts[identifier] > 1:

            diagnostics.append(
                Diagnostic(
                    code="D03",
                    category="IDENTIFICATION",
                    field=id_column,
                    record_id=identifier,
                    source_row=position,
                    original_value=str(raw),
                    description=(
                        "Identificador associado a "
                        "mais de um registro."
                    ),
                    scientific_impact=(
                        "Pode dificultar a identificação "
                        "inequívoca dos registros."
                    ),
                    capability="DETECT_ONLY",
                    recommendation=(
                        "Verificar a granularidade dos dados "
                        "e a origem dos registros. "
                        "Não remover duplicatas automaticamente."
                    ),
                    severity="WARNING",
                    status="REVIEW_REQUIRED",
                )
            )

    return diagnostics


# ============================================================
# Diagnóstico de disponibilidade
# ============================================================

def diagnose_missing_values(df, schema):
    """Identifica indisponibilidade sem presumir erro científico."""

    diagnostics = []

    descriptions = {
        "MISSING": "Valor ausente.",
        "UNKNOWN": "Valor explicitamente desconhecido.",
        "UNAVAILABLE": "Valor indisponível.",
        "CONTEXT_DEPENDENT": (
            "Disponibilidade dependente do contexto."
        ),
    }

    for field_name in schema.names():

        if field_name not in df.columns:
            continue

        identifiers = (
            df[schema.id_column]
            if schema.id_column in df.columns
            else [""] * len(df)
        )

        for position, (raw, identifier) in enumerate(
            zip(df[field_name], identifiers),
            start=1,
        ):

            classification = classify_value(
                raw,
                field_name,
            )

            if classification not in descriptions:
                continue

            diagnostics.append(
                Diagnostic(
                    code="D09",
                    category="AVAILABILITY",
                    field=field_name,
                    record_id=str(identifier),
                    source_row=position,
                    original_value=str(raw),
                    description=descriptions[classification],
                    scientific_impact=(
                        "Pode limitar determinadas análises, "
                        "dependendo da finalidade do metadado."
                    ),
                    capability="DETECT_ONLY",
                    recommendation=(
                        "Preservar o marcador original e "
                        "avaliar sua interpretação contextual."
                    ),
                    severity="INFO",
                    status="DETECTED",
                )
            )

    return diagnostics


# ============================================================
# Diagnóstico de formatos
# ============================================================

def diagnose_formats(df, schema):
    """Verifica conformidade com os formatos-alvo do GAIA."""

    diagnostics = []

    for field in schema.plain_fields():

        if field.name not in df.columns:
            continue

        identifiers = (
            df[schema.id_column]
            if schema.id_column in df.columns
            else [""] * len(df)
        )

        for position, (raw, identifier) in enumerate(
            zip(df[field.name], identifiers),
            start=1,
        ):

            if classify_value(raw, field.name) != "PRESENT":
                continue

            if rules.is_valid_target(field, raw):
                continue

            candidate = rules.normalize_value(field, raw)

            recoverable = (
                candidate is not None
                and rules.is_valid_target(field, candidate)
            )

            diagnostics.append(
                Diagnostic(
                    code="D04",
                    category="FORMAT",
                    field=field.name,
                    record_id=str(identifier),
                    source_row=position,
                    original_value=str(raw),
                    description=(
                        "Valor fora do formato-alvo do GAIA."
                    ),
                    scientific_impact=(
                        "Pode dificultar a integração, "
                        "comparação ou interpretação dos dados."
                    ),
                    capability=(
                        "AUTO_CORRECTABLE"
                        if recoverable
                        else "REVIEW_REQUIRED"
                    ),
                    recommendation=(
                        "Avaliar a normalização determinística."
                        if recoverable
                        else "Consultar a fonte original "
                             "ou solicitar revisão especializada."
                    ),
                    suggested_value=(
                        candidate if recoverable else None
                    ),
                    severity=(
                        "INFO" if recoverable else "WARNING"
                    ),
                    status=(
                        "DETECTED"
                        if recoverable
                        else "REVIEW_REQUIRED"
                    ),
                )
            )

    return diagnostics


# ============================================================
# Diagnóstico geográfico
# ============================================================

def diagnose_coordinates(df, id_column="Poseidon_ID"):
    """Identifica possíveis inversões de latitude e longitude."""

    diagnostics = []

    if not {"Latitude", "Longitude"}.issubset(df.columns):
        return diagnostics

    for position, (_, row) in enumerate(
        df.iterrows(),
        start=1,
    ):

        latitude = row["Latitude"]
        longitude = row["Longitude"]

        if not rules.is_swapped(latitude, longitude):
            continue

        diagnostics.append(
            Diagnostic(
                code="D05",
                category="GEOGRAPHY",
                field="Latitude;Longitude",
                record_id=str(row.get(id_column, "")),
                source_row=position,
                original_value=f"{latitude};{longitude}",
                description=(
                    "Possível inversão de latitude e longitude."
                ),
                scientific_impact=(
                    "Pode comprometer a localização geográfica "
                    "e as análises espaciais da amostra."
                ),
                capability="DETECT_ONLY",
                recommendation=(
                    "Conferir as coordenadas na fonte original. "
                    "Não realizar inversão automática."
                ),
                severity="WARNING",
                status="REVIEW_REQUIRED",
            )
        )

    return diagnostics


# ============================================================
# Diagnóstico cronológico
# ============================================================

def diagnose_chronology(df, id_column="Poseidon_ID"):
    """Verifica a ordenação dos intervalos calendários."""

    diagnostics = []

    fields = [
        "Date_BC_AD_Start",
        "Date_BC_AD_Median",
        "Date_BC_AD_Stop",
    ]

    if not all(field in df.columns for field in fields):
        return diagnostics

    for position, (_, row) in enumerate(
        df.iterrows(),
        start=1,
    ):

        raw = [str(row[field]) for field in fields]

        try:
            start, median, stop = map(int, raw)

        except (ValueError, TypeError):
            continue

        if not start <= median <= stop:

            diagnostics.append(
                Diagnostic(
                    code="D06",
                    category="CHRONOLOGY",
                    field=";".join(fields),
                    record_id=str(row.get(id_column, "")),
                    source_row=position,
                    original_value=";".join(raw),
                    description=(
                        "Intervalo cronológico potencialmente "
                        "inconsistente."
                    ),
                    scientific_impact=(
                        "Pode comprometer a contextualização "
                        "temporal do registro."
                    ),
                    capability="DETECT_ONLY",
                    recommendation=(
                        "Verificar a convenção cronológica "
                        "e consultar a fonte original. "
                        "Não alterar automaticamente."
                    ),
                    severity="WARNING",
                    status="REVIEW_REQUIRED",
                )
            )

    return diagnostics


# ============================================================
# Diagnóstico ontológico
# ============================================================

def diagnose_ontology(df, schema, onto):
    """Avalia correspondências exatas na ontologia local."""

    diagnostics = []

    if onto is None:
        return diagnostics

    for field in schema.ontology_fields():

        if field.name not in df.columns:
            continue

        identifiers = (
            df[schema.id_column]
            if schema.id_column in df.columns
            else [""] * len(df)
        )

        # Evita repetir consultas para valores iguais.
        cache = {}

        for position, (raw, identifier) in enumerate(
            zip(df[field.name], identifiers),
            start=1,
        ):

            if classify_value(raw, field.name) != "PRESENT":
                continue

            value = clean(raw)

            if value not in cache:

                if onto.has(value):
                    cache[value] = [value]
                else:
                    cache[value] = onto.exact_matches(value)

            matches = cache[value]

            if len(matches) == 1:
                continue

            ambiguous = len(matches) > 1

            diagnostics.append(
                Diagnostic(
                    code="D08" if ambiguous else "D07",
                    category="ONTOLOGY",
                    field=field.name,
                    record_id=str(identifier),
                    source_row=position,
                    original_value=str(raw),
                    description=(
                        "Correspondência ontológica ambígua."
                        if ambiguous
                        else "Nenhuma correspondência ontológica "
                             "exata encontrada."
                    ),
                    scientific_impact=(
                        "Limita a padronização semântica "
                        "e a interoperabilidade dos metadados."
                    ),
                    capability=(
                        "DETECT_ONLY"
                        if ambiguous
                        else "SUGGEST_ONLY"
                    ),
                    recommendation=(
                        "Revisar os conceitos candidatos: "
                        + ", ".join(matches)
                        if ambiguous
                        else "Investigar sinônimos, traduções "
                             "ou conceitos anatômicos candidatos."
                    ),
                    severity="WARNING",
                    status="REVIEW_REQUIRED",
                )
            )

    return diagnostics


# ============================================================
# Diagnóstico do mapeamento semântico
# ============================================================

def diagnose_mapping(matches, conflicts=None):
    """Transforma resultados do mapeamento em diagnósticos."""

    diagnostics = []

    configurations = {
        "CONFLICT": {
            "code": "D10",
            "description": (
                "Conflito de correspondência entre campos."
            ),
            "impact": (
                "Pode comprometer a interpretação "
                "dos metadados."
            ),
            "capability": "DETECT_ONLY",
            "recommendation": (
                "Revisar as colunas antes da curadoria."
            ),
            "severity": "WARNING",
            "status": "REVIEW_REQUIRED",
        },
        "REDUNDANT": {
            "code": "D11",
            "description": (
                "Redundância observada entre colunas."
            ),
            "impact": (
                "Pode gerar representações redundantes "
                "da mesma informação."
            ),
            "capability": "DETECT_ONLY",
            "recommendation": (
                "Preservar as colunas originais e registrar "
                "a equivalência observada."
            ),
            "severity": "INFO",
            "status": "DETECTED",
        },
        "REVIEW_REQUIRED": {
            "code": "D12",
            "description": (
                "Correspondência semântica não confirmada."
            ),
            "impact": (
                "Uma associação incorreta pode modificar "
                "a interpretação do campo."
            ),
            "capability": "SUGGEST_ONLY",
            "recommendation": (
                "Confirmar a correspondência antes de aplicá-la."
            ),
            "severity": "WARNING",
            "status": "REVIEW_REQUIRED",
        },
        "UNMAPPED": {
            "code": "D13",
            "description": (
                "Campo sem correspondência no vocabulário."
            ),
            "impact": (
                "O campo permanece fora das verificações "
                "semânticas especializadas do GAIA."
            ),
            "capability": "DETECT_ONLY",
            "recommendation": (
                "Preservar o campo original. Avaliar sua "
                "relevância para o escopo da curadoria."
            ),
            "severity": "INFO",
            "status": "DETECTED",
        },
    }

    for match in matches:

        config = configurations.get(match.get("status"))

        if config is None:
            continue

        diagnostics.append(
            Diagnostic(
                code=config["code"],
                category="SEMANTIC_MAPPING",
                field=match["source"],
                original_value=match["source"],
                suggested_value=match.get("target"),
                description=config["description"],
                scientific_impact=config["impact"],
                capability=config["capability"],
                recommendation=config["recommendation"],
                severity=config["severity"],
                status=config["status"],
            )
        )

    return diagnostics


# ============================================================
# Resumo dos diagnósticos
# ============================================================

def summarize_diagnostics(diagnostics):
    """Agrupa as ocorrências para relatórios e visualizações."""

    affected_rows = {
        diagnostic.source_row
        for diagnostic in diagnostics
        if diagnostic.source_row is not None
    }

    return {
        "total_diagnostics": len(diagnostics),
        "review_required": sum(d.status == "REVIEW_REQUIRED" for d in diagnostics),
        "informational": sum(d.severity == "INFO" for d in diagnostics),
        "unmapped_columns": sum(d.code == "D13" for d in diagnostics),
        "affected_records": len(affected_rows),
        "by_code": dict(Counter(
            diagnostic.code
            for diagnostic in diagnostics
        )),
        "by_category": dict(Counter(
            diagnostic.category
            for diagnostic in diagnostics
        )),
        "by_severity": dict(Counter(
            diagnostic.severity
            for diagnostic in diagnostics
        )),
        "by_capability": dict(Counter(
            diagnostic.capability
            for diagnostic in diagnostics
        )),
        "by_status": dict(Counter(
            diagnostic.status
            for diagnostic in diagnostics
        )),
        "by_field": dict(Counter(
            diagnostic.field
            for diagnostic in diagnostics
        )),
    }


# ============================================================
# Execução integrada do diagnóstico
# ============================================================

def run_diagnostics(
    df,
    schema,
    onto=None,
    mapping_matches=None,
    mapping_conflicts=None,
    include_missing=True,
):
    """Executa o diagnóstico integrado sem modificar os dados."""

    diagnostics = []

    # 1. Estrutura
    diagnostics.extend(
        diagnose_structure(df, schema)
    )

    # 2. Identificação
    diagnostics.extend(
        diagnose_identifiers(df, schema.id_column)
    )

    # 3. Disponibilidade
    if include_missing:

        diagnostics.extend(
            diagnose_missing_values(df, schema)
        )

    # 4. Formatos
    diagnostics.extend(
        diagnose_formats(df, schema)
    )

    # 5. Geografia
    diagnostics.extend(
        diagnose_coordinates(df, schema.id_column)
    )

    # 6. Cronologia
    diagnostics.extend(
        diagnose_chronology(df, schema.id_column)
    )

    # 7. Ontologia
    if onto is not None:

        diagnostics.extend(
            diagnose_ontology(df, schema, onto)
        )

    # 8. Mapeamento semântico
    if mapping_matches is not None:

        diagnostics.extend(
            diagnose_mapping(
                mapping_matches,
                mapping_conflicts,
            )
        )

    # 9. Perfil de disponibilidade
    fields = list(dict.fromkeys([
        schema.id_column,
        *schema.names(),
    ]))

    completeness = profile_completeness(df, fields)

    # 10. Resumo
    summary = summarize_diagnostics(diagnostics)

    return {
        "records": len(df),
        "columns": len(df.columns),
        "summary": summary,
        "completeness": completeness,
        "scope": {
            "identifier": schema.id_column,
            "configured_fields": schema.names(),
            "present_fields": [name for name in schema.names() if name in df.columns],
            "absent_fields": [name for name in schema.names() if name not in df.columns],
        },
        "checks": {
            "structure": "EXECUTED",
            "identification": (
                "EXECUTED"
                if schema.id_column in df.columns
                else "SKIPPED"
            ),
            "availability": (
                "EXECUTED" if include_missing and any(
                    name in df.columns for name in schema.names()
                ) else "SKIPPED"
            ),
            "format": (
                "EXECUTED" if any(
                    field.name in df.columns for field in schema.plain_fields()
                ) else "SKIPPED"
            ),
            "geography": (
                "EXECUTED"
                if {"Latitude", "Longitude"}.issubset(df.columns)
                else "SKIPPED"
            ),
            "chronology": (
                "EXECUTED"
                if {
                    "Date_BC_AD_Start",
                    "Date_BC_AD_Median",
                    "Date_BC_AD_Stop",
                }.issubset(df.columns)
                else "SKIPPED"
            ),
            "ontology": (
                "EXECUTED" if onto is not None and any(
                    field.name in df.columns
                    for field in schema.ontology_fields()
                ) else "SKIPPED"
            ),
            "semantic_mapping": (
                "EXECUTED"
                if mapping_matches is not None
                else "SKIPPED"
            ),
        },
        "diagnostics": [
            diagnostic.to_dict()
            for diagnostic in diagnostics
        ],
    }
