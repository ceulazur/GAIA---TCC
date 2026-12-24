"""Orquestração central do GAIA.

Integra mapeamento semântico, diagnóstico, agentes especializados
e proveniência.

A execução de curadoria não depende de um conjunto GOLD.
"""

import json

from dataclasses import dataclass, field
from datetime import datetime, timezone
from time import perf_counter

import pandas as pd

from . import rules
from .schema import Schema

from .agents import (
    SYSTEM,
    SPECS,
    Change,
    Ctx,
    NormalizadorAgent,
    OntologicoAgent,
    OntologicoOriginalAgent,
    _chunks,
    _complex_anatomy,
)

from .textutil import clean, classify_value

from .diagnostics import run_diagnostics, Diagnostic

from .mapping import (
    match_columns,
    confirm_mapping,
    apply_mapping,
    diagnose_mapping_conflicts,
    resolve_mapping_conflicts,
    validate_mapping,
)


# ============================================================
# Configuração experimental
# ============================================================

@dataclass
class PipelineConfig:

    mode: str = "gaia"

    llm_normalizer: bool = True

    llm_ontology: bool = True

    # "revised" (padrão) ou "original" (TCC, para a ablação).
    ontology_mapper: str = "revised"


CONDITIONS = {

    "B0": PipelineConfig(
        mode="rules",
        llm_normalizer=False,
        llm_ontology=False,
    ),

    "B1": PipelineConfig(
        mode="single_llm",
    ),

    "B2": PipelineConfig(
        mode="gaia",
    ),

    # B2 com o mapeador ontológico original. A condição A1 (sem Curador)
    # deixou de existir: as verificações dele agora são regras.
    "B2O": PipelineConfig(
        mode="gaia",
        ontology_mapper="original",
    ),

    "A2": PipelineConfig(
        mode="gaia",
        llm_normalizer=False,
    ),

    "A3": PipelineConfig(
        mode="gaia",
        llm_ontology=False,
    ),
}


# ============================================================
# Resultado completo da execução
# ============================================================

@dataclass
class PipelineResult:

    original: pd.DataFrame

    mapped: pd.DataFrame

    curated: pd.DataFrame

    changes: list[Change] = field(
        default_factory=list
    )

    suggestions: list = field(
        default_factory=list
    )

    diagnostics_before: dict = field(
        default_factory=dict
    )

    diagnostics_after: dict = field(
        default_factory=dict
    )

    mapping_matches: list = field(
        default_factory=list
    )

    mapping_conflicts: list = field(
        default_factory=list
    )

    blocked_fields: list = field(
        default_factory=list
    )

    mapping_validation: dict = field(
        default_factory=dict
    )

    metadata: dict = field(
        default_factory=dict
    )

    operational_schema: Schema | None = None

    schema_resolution: dict = field(default_factory=dict)


# ============================================================
# Funções auxiliares
# ============================================================

def _utc_now():

    return datetime.now(
        timezone.utc
    ).isoformat()


def _validate_input(df):

    if not isinstance(df, pd.DataFrame):

        raise TypeError(
            "A entrada deve ser um DataFrame."
        )

    if df.empty:

        raise ValueError(
            "A tabela de metadados está vazia."
        )

    if not df.columns.is_unique:

        raise ValueError(
            "A tabela contém colunas duplicadas."
        )

    if not all(
        isinstance(column, str)
        for column in df.columns
    ):

        raise ValueError(
            "Os nomes das colunas devem ser strings."
        )


def _validate_config(cfg):

    if cfg.mode not in {
        "rules",
        "single_llm",
        "gaia",
    }:

        raise ValueError(
            f"Modo de execução inválido: {cfg.mode}"
        )

    if cfg.ontology_mapper not in {"revised", "original"}:

        raise ValueError(
            f"Mapeador ontológico inválido: {cfg.ontology_mapper}"
        )


def _diagnostic_view(df, blocked_fields):

    return df.drop(
        columns=list(blocked_fields),
        errors="ignore",
    )


# ============================================================
# Preparação do mapeamento
# ============================================================

def prepare_mapping(
    df,
    vocabulary,
    llm=None,
    descriptions=None,
    decisions=None,
    matches=None,
):

    """Prepara e valida o mapeamento semântico.

    Pode reutilizar correspondências previamente geradas
    pela interface, evitando chamadas repetidas ao LLM.
    """

    if matches is None:

        matches = match_columns(
            df,
            vocabulary,
            llm=llm,
            descriptions=descriptions,
        )

    else:

        matches = [
            match.copy()
            for match in matches
        ]

    sources = [
        match["source"]
        for match in matches
    ]

    if (
        len(sources) != len(set(sources))
        or set(sources) != set(df.columns)
    ):

        raise ValueError(
            "O mapeamento não corresponde "
            "às colunas da tabela."
        )

    for match in matches:

        target = match.get("target")

        if (
            target is not None
            and target not in vocabulary
        ):

            raise ValueError(
                f"Conceito desconhecido: {target}"
            )

    # Aplica decisões humanas, quando fornecidas.

    if decisions:

        matches = confirm_mapping(
            matches,
            decisions,
            vocabulary,
        )

    # Investiga e resolve redundâncias observadas.

    conflicts = diagnose_mapping_conflicts(
        df,
        matches,
        vocabulary,
    )

    matches = resolve_mapping_conflicts(
        matches,
        conflicts,
    )

    validation = validate_mapping(
        df,
        matches,
    )

    blocked = set(
        validation["blocked_fields"]
    )

    # Apenas correspondências aprovadas podem
    # representar conceitos canônicos existentes.

    approved = {
        match["target"]
        for match in matches
        if match.get("status") == "MATCHED"
        and match.get("target") is not None
    }

    for concept in vocabulary:

        if (
            concept in df.columns
            and concept not in approved
        ):

            blocked.add(concept)

    validation["blocked_fields"] = sorted(
        blocked
    )

    mapped = apply_mapping(
        df,
        matches,
    )

    # Garante que o mapeamento não alterou
    # os registros ou valores originais.

    if len(mapped) != len(df):

        raise RuntimeError(
            "O mapeamento alterou a quantidade "
            "de registros."
        )

    pd.testing.assert_frame_equal(
        mapped[df.columns],
        df,
    )

    return (
        mapped,
        matches,
        conflicts,
        validation,
    )


# ============================================================
# Baseline B1: LLM único
# ============================================================

def single_llm_curation(
    rows,
    schema,
    llm,
    ctx,
):

    """Curadoria realizada por um único LLM.

    Não utiliza os agentes especializados nem a recuperação
    de candidatos ontológicos.

    Restrições mínimas de preservação são mantidas para
    evitar alterações em campos bloqueados ou indisponíveis.
    """

    if llm is None:

        raise ValueError(
            "B1 exige um LLM configurado."
        )

    idc = schema.id_column

    fields = [
        f
        for f in schema.fields
        if not ctx.is_blocked(f.name)
        and not ctx.is_blocked(f.target_col)
        and any(f.name in row for row in rows)
    ]

    if not fields:

        return rows

    specifications = []

    for f in fields:

        if f.kind == "ontology":

            specifications.append(
                f"- {f.target_col}: Uberon identifier "
                f"semantically equivalent to {f.name}. "
                "Return null if uncertain."
            )

        elif f.kind in SPECS:

            spec = SPECS[f.kind].format(
                values=", ".join(f.values),
                min=f.min,
                max=f.max,
            )

            specifications.append(
                f"- {f.name}: {spec}"
            )

    header = (
        "Standardize ancient DNA metadata records.\n"
        "Target formats:\n"
        + "\n".join(specifications)
        + "\n"
        "Preserve scientific meaning and precision.\n"
        "Do not invent missing information.\n"
        "Do not convert radiocarbon BP dates.\n"
        "Do not swap geographic coordinates.\n"
        "Do not simplify multiple anatomical structures.\n"
        "Return null when uncertain.\n"
        "Use only the requested target fields."
    )

    indexed_rows = list(
        enumerate(rows, start=1)
    )

    batch_size = max(
        1,
        getattr(llm, "batch_size", 10) // 2,
    )

    for chunk in _chunks(
        indexed_rows,
        batch_size,
    ):

        payload = []

        eligible = {}

        for position, row in chunk:

            item = {"i": position}

            allowed = set()

            for f in fields:

                if f.name not in row:
                    continue

                raw = row[f.name]

                if classify_value(
                    raw,
                    f.name,
                ) != "PRESENT":

                    continue

                # Não modifica coordenadas suspeitas.

                if (
                    f.name in {"Latitude", "Longitude"}
                    and "Latitude" in row
                    and "Longitude" in row
                    and rules.is_swapped(
                        row["Latitude"],
                        row["Longitude"],
                    )
                ):

                    continue

                # Não tenta converter datas BP.

                if (
                    f.kind == "year"
                    and "bp" in clean(raw).casefold()
                ):

                    continue

                if (
                    f.kind == "country"
                    and clean(raw).casefold() == "korea"
                ):

                    continue

                if f.kind == "ontology":

                    if _complex_anatomy(raw):
                        continue

                    existing = row.get(
                        f.target_col,
                        "",
                    )

                    if classify_value(
                        existing,
                        f.target_col,
                    ) == "PRESENT":

                        continue

                item[f.name] = raw

                allowed.add(f.target_col)

            if allowed:

                payload.append(item)

                eligible[position] = allowed

        if not payload:

            continue

        prompt = (
            f"{header}\n"
            'Return JSON: {"records": [{"i": <int>, '
            '<target field>: <string or null>}]}\n'
            "ITEMS_JSON: "
            + json.dumps(
                payload,
                ensure_ascii=False,
            )
        )

        try:

            data = llm.complete_json(
                prompt,
                SYSTEM,
            )

        except Exception as exc:

            ctx.suggestions.append({
                "agent": "llm_unico",
                "status": "API_ERROR",
                "error_type": type(exc).__name__,
                "timestamp": _utc_now(),
            })

            continue

        answers = {}

        duplicated = set()

        if isinstance(data, dict):

            records = data.get(
                "records",
                [],
            )

            if isinstance(records, list):

                for item in records:

                    if not isinstance(item, dict):
                        continue

                    position = item.get("i")

                    if type(position) is not int:
                        continue

                    if position not in eligible:
                        continue

                    if position in answers:

                        duplicated.add(position)

                    answers[position] = item

        for position in duplicated:

            answers.pop(position, None)

        for position, row in chunk:

            if position not in eligible:
                continue

            answer = answers.get(
                position,
                {},
            )

            for f in fields:

                target = f.target_col

                if target not in eligible[position]:
                    continue

                before = row.get(
                    target,
                    "",
                )

                proposed = answer.get(target)

                if (
                    not isinstance(proposed, str)
                    or not proposed.strip()
                ):

                    ctx.log(
                        row.get(idc, ""),
                        target,
                        before,
                        before,
                        "llm_unico",
                        "abstain",
                        "SINGLE_LLM_UNSURE",
                        why="Resposta ausente ou incerta.",
                        source_row=position,
                    )

                    continue

                new = proposed.strip()

                # B1 não valida o conteúdo contra as regras
                # nem verifica a existência de IDs na Uberon.
                # Essas diferenças fazem parte da comparação.

                if new != before:

                    row[target] = new

                    ctx.log(
                        row.get(idc, ""),
                        target,
                        before,
                        new,
                        "llm_unico",
                        "llm",
                        "SINGLE_PROMPT",
                        why=(
                            "Resultado produzido pelo "
                            "baseline de LLM único."
                        ),
                        source_row=position,
                    )

    return rows


# ============================================================
# Pipeline principal
# ============================================================

def run_pipeline_detailed(
    df_in,
    schema,
    onto=None,
    llm=None,
    cfg=None,
    *,
    vocabulary=None,
    mapping_llm=None,
    descriptions=None,
    mapping_decisions=None,
    mapping_matches=None,
    dynamic_schema=False,
    id_column=None,
):

    """Executa a curadoria e retorna o resultado completo.

    O mapeamento semântico é opcional para manter
    compatibilidade com datasets experimentais que
    já possuem um esquema canônico.
    """

    started_at = _utc_now()

    start = perf_counter()

    _validate_input(df_in)

    if cfg is None:

        cfg = PipelineConfig()

    _validate_config(cfg)

    if (
        cfg.mode == "single_llm"
        and llm is None
    ):

        raise ValueError(
            "A condição B1 precisa de um LLM."
        )

    # --------------------------------------------------------
    # 1. Preservação dos dados originais
    # --------------------------------------------------------

    original = (
        df_in.copy(deep=True)
        .fillna("")
        .astype(str)
    )

    mapped = original.copy(deep=True)

    matches = []

    conflicts = []

    validation = {
        "blocked_fields": [],
        "collisions": [],
    }

    # --------------------------------------------------------
    # 2. Mapeamento semântico
    # --------------------------------------------------------

    if vocabulary is not None:

        (
            mapped,
            matches,
            conflicts,
            validation,
        ) = prepare_mapping(
            original,
            vocabulary,
            llm=mapping_llm,
            descriptions=descriptions,
            decisions=mapping_decisions,
            matches=mapping_matches,
        )

    elif (
        mapping_matches is not None
        or mapping_decisions is not None
        or descriptions is not None
    ):

        raise ValueError(
            "O vocabulário é necessário "
            "para executar o mapeamento."
        )

    blocked = set(
        validation["blocked_fields"]
    )

    resolution_metadata = {}
    if dynamic_schema or id_column is not None:
        from .schema import resolve_schema

        resolution = resolve_schema(
            mapped, schema, blocked_fields=blocked,
            id_column=id_column,
        )
        schema = resolution.schema
        resolution_metadata = resolution.to_dict()

        # Não executar curadoria sem ID até integrar a
        # rastreabilidade por posição de linha.
        if not schema.id_column:
            raise ValueError(
                "Nenhum identificador elegível. Confirme o "
                "mapeamento ou selecione uma coluna única e completa."
            )

    # --------------------------------------------------------
    # 3. Contexto compartilhado
    # --------------------------------------------------------

    ctx = Ctx(
        schema=schema,
        onto=onto,
        llm=llm,
        blocked_fields=blocked,
    )

    rows = mapped.to_dict(
        orient="records"
    )

    # --------------------------------------------------------
    # 4. Diagnóstico inicial
    # --------------------------------------------------------

    diagnostic_input = _diagnostic_view(
        mapped,
        blocked,
    )

    diagnostics_before = run_diagnostics(
        diagnostic_input,
        schema,
        onto=onto,
        mapping_matches=(
            matches
            if vocabulary is not None
            else None
        ),
        mapping_conflicts=(
            conflicts
            if vocabulary is not None
            else None
        ),
    )

    ctx.diagnostic_report = diagnostics_before

    ctx.diagnostics = [
        Diagnostic(**item)
        for item in diagnostics_before["diagnostics"]
    ]

    # --------------------------------------------------------
    # 5. Execução da condição selecionada
    # --------------------------------------------------------

    if cfg.mode == "single_llm":

        single_llm_curation(
            rows,
            schema,
            llm,
            ctx,
        )

    else:

        use_llm = (
            cfg.mode == "gaia"
            and llm is not None
        )

        NormalizadorAgent().run(
            ctx,
            rows,
            use_llm=(
                use_llm
                and cfg.llm_normalizer
            ),
        )

        mapper = (
            OntologicoAgent
            if cfg.ontology_mapper == "revised"
            else OntologicoOriginalAgent
        )

        mapper().run(
            ctx,
            rows,
            use_llm=(
                use_llm
                and cfg.llm_ontology
            ),
        )

    # --------------------------------------------------------
    # 6. Reconstrução da tabela
    # --------------------------------------------------------

    curated = (
        pd.DataFrame(rows)
        .fillna("")
        .astype(str)
    )

    # Preserva a ordem das colunas existentes.

    ordered_columns = list(mapped.columns)

    for column in curated.columns:

        if column not in ordered_columns:

            ordered_columns.append(column)

    curated = curated[ordered_columns]

    # --------------------------------------------------------
    # 7. Garantias estruturais
    # --------------------------------------------------------

    if len(curated) != len(original):

        raise RuntimeError(
            "A curadoria alterou a quantidade "
            "de registros."
        )

    if not set(original.columns).issubset(
        curated.columns
    ):

        raise RuntimeError(
            "A curadoria removeu colunas originais."
        )

    # Campos bloqueados devem permanecer intactos.

    for column in blocked:

        if column in mapped.columns:

            if not curated[column].equals(
                mapped[column].reset_index(drop=True)
            ):

                raise RuntimeError(
                    f"Campo bloqueado foi alterado: {column}"
                )

    # O identificador original não pode ser modificado.

    if schema.id_column in mapped.columns:

        if not curated[schema.id_column].equals(
            mapped[schema.id_column].reset_index(drop=True)
        ):

            raise RuntimeError(
                "A curadoria alterou identificadores."
            )

    # --------------------------------------------------------
    # 8. Diagnóstico posterior
    # --------------------------------------------------------

    diagnostics_after = run_diagnostics(
        _diagnostic_view(
            curated,
            blocked,
        ),
        schema,
        onto=onto,
        mapping_matches=(
            matches
            if vocabulary is not None
            else None
        ),
        mapping_conflicts=(
            conflicts
            if vocabulary is not None
            else None
        ),
    )

    # --------------------------------------------------------
    # 9. Metadados da execução
    # --------------------------------------------------------

    elapsed = perf_counter() - start

    metadata = {
        "started_at": started_at,
        "finished_at": _utc_now(),
        "elapsed_seconds": round(elapsed, 4),
        "mode": cfg.mode,
        "ontology_mapper": cfg.ontology_mapper,
        "llm_normalizer_enabled": (
            cfg.mode == "gaia"
            and cfg.llm_normalizer
            and llm is not None
        ),
        "llm_ontology_enabled": (
            cfg.mode == "gaia"
            and cfg.llm_ontology
            and llm is not None
        ),
        "llm_available": llm is not None,
        "ontology_available": onto is not None,
        "mapping_enabled": vocabulary is not None,
        "dynamic_schema": bool(dynamic_schema or id_column is not None),
        "operational_id_column": schema.id_column,
        "operational_fields": schema.names(),
        "schema_resolution": resolution_metadata,
        "records": len(original),
        "original_columns": len(original.columns),
        "mapped_columns": len(mapped.columns),
        "curated_columns": len(curated.columns),
        "blocked_fields": sorted(blocked),
        "log_entries": len(ctx.changes),
        "applied_changes": sum(
            change.original != change.final
            and change.origin in {"rule", "llm"}
            for change in ctx.changes
        ),
        "suggestions": len(ctx.suggestions),
    }

    return PipelineResult(
        original=original,
        mapped=mapped,
        curated=curated,
        changes=ctx.changes,
        suggestions=ctx.suggestions,
        diagnostics_before=diagnostics_before,
        diagnostics_after=diagnostics_after,
        mapping_matches=matches,
        mapping_conflicts=conflicts,
        blocked_fields=sorted(blocked),
        mapping_validation=validation,
        metadata=metadata,
        operational_schema=schema,
        schema_resolution=resolution_metadata,
    )


# ============================================================
# Compatibilidade com experimentos anteriores
# ============================================================

def run_pipeline(
    df_in,
    schema,
    onto=None,
    llm=None,
    cfg=None,
):

    """Interface simplificada para os scripts experimentais."""

    result = run_pipeline_detailed(
        df_in,
        schema,
        onto=onto,
        llm=llm,
        cfg=cfg,
    )

    return (
        result.curated,
        result.changes,
    )
