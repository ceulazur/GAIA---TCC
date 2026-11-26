"""Indicadores operacionais relacionados aos princípios FAIR.

Avaliação local e determinística de metadados.

Não constitui certificação FAIR e não verifica serviços
externos, persistência de identificadores ou acesso remoto.
"""

from collections import Counter

from . import rules
from .textutil import clean, classify_value


# ============================================================
# Funções auxiliares
# ============================================================

def _frac(n, d):

    return None if d == 0 else round(n / d, 4)


def _col(df, name):

    if name in df.columns:
        return list(df[name])

    return [""] * len(df)


def _present(value, field=""):

    return classify_value(value, field) == "PRESENT"


def _check(
    cid,
    principle,
    description,
    numerator=None,
    denominator=None,
    detail="",
    limitation="",
    status=None,
    aggregate=True,
):

    score = None

    if numerator is not None and denominator is not None:
        score = _frac(numerator, denominator)

    if status is None:

        status = (
            "MEASURED"
            if score is not None
            else "NOT_APPLICABLE"
        )

    return {
        "id": cid,
        "principle": principle,
        "description": description,
        "numerator": numerator,
        "denominator": denominator,
        "score": score,
        "status": status,
        "detail": detail,
        "limitation": limitation,
        "aggregate": aggregate,
    }


# ============================================================
# F — FINDABLE
# ============================================================

def _findable_checks(df, schema, blocked):

    idc = schema.id_column

    if not idc:
        return [
            _check(cid, "Findable", description,
                   status="NOT_EVALUATED",
                   detail="Nenhum identificador operacional selecionado.")
            for cid, description in [("F1", "Presença de identificadores"),
                                     ("F2", "Unicidade dos identificadores")]
        ]

    if idc in blocked:

        return [
            _check(
                "F1",
                "Findable",
                "Presença de identificadores",
                status="BLOCKED",
            ),
            _check(
                "F2",
                "Findable",
                "Unicidade dos identificadores",
                status="BLOCKED",
            ),
        ]

    ids = [
        clean(value)
        for value in _col(df, idc)
        if _present(value, idc)
    ]

    counts = Counter(ids)

    unique = sum(
        count
        for count in counts.values()
        if count == 1
    )

    return [
        _check(
            "F1",
            "Findable",
            "Presença de identificadores",
            len(ids),
            len(df),
            detail=f"Campo: {idc}",
            limitation=(
                "Não verifica persistência ou "
                "unicidade global."
            ),
        ),
        _check(
            "F2",
            "Findable",
            "Unicidade dos identificadores presentes",
            unique,
            len(ids),
            detail=(
                f"{len(ids) - unique} registros "
                "com identificadores repetidos."
            ),
            limitation=(
                "Unicidade avaliada apenas "
                "dentro do dataset."
            ),
        ),
    ]


# ============================================================
# A — ACCESSIBLE
# ============================================================

def _accessible_checks(df, blocked):

    field = "Data_PID"

    if field in blocked:

        return [
            _check(
                "A1",
                "Accessible",
                "Presença de referências aos dados",
                status="BLOCKED",
            )
        ]

    if field not in df.columns:

        return [
            _check(
                "A1",
                "Accessible",
                "Presença de referências aos dados",
                status="NOT_EVALUATED",
                detail="Campo Data_PID ausente.",
                limitation=(
                    "A acessibilidade efetiva "
                    "não foi verificada."
                ),
            )
        ]

    present = sum(
        _present(value, field)
        for value in df[field]
    )

    return [
        _check(
            "A1",
            "Accessible",
            "Presença de referências aos dados",
            present,
            len(df),
            detail="Campo: Data_PID",
            limitation=(
                "Não verifica resolução, persistência, "
                "permissões ou disponibilidade remota."
            ),
        )
    ]


# ============================================================
# I — INTEROPERABLE
# ============================================================

def _interoperable_checks(df, schema, onto, blocked):

    valid = 0
    total = 0
    evaluated_fields = []

    for field in schema.plain_fields():

        if field.name in blocked:
            continue

        if field.name not in df.columns:
            continue

        evaluated_fields.append(field.name)

        for value in df[field.name]:

            if not _present(value, field.name):
                continue

            total += 1

            if rules.is_valid_target(field, value):
                valid += 1

    format_check = _check(
        "I1",
        "Interoperable",
        "Conformidade dos valores presentes",
        valid,
        total,
        detail=", ".join(evaluated_fields),
        limitation=(
            "Conformidade sintática não comprova "
            "correção científica ou semântica."
        ),
    )

    if not any(
        f.name in df.columns and f.name not in blocked
        and f.target_col not in blocked
        for f in schema.ontology_fields()
    ):
        return [format_check, _check(
            "I2", "Interoperable",
            "Cobertura de identificadores ontológicos válidos",
            status="NOT_APPLICABLE",
            detail="Nenhum campo ontológico aplicável.",
        )]

    if onto is None:

        ontology_check = _check(
            "I2",
            "Interoperable",
            "Cobertura de identificadores ontológicos válidos",
            status="NOT_EVALUATED",
            detail="Ontologia não carregada.",
        )

        return [format_check, ontology_check]

    valid = 0
    total = 0
    evaluated_fields = []

    for field in schema.ontology_fields():

        if (
            field.name in blocked
            or field.target_col in blocked
        ):
            continue

        if field.name not in df.columns:
            continue

        evaluated_fields.append(field.name)

        descriptions = _col(df, field.name)

        identifiers = _col(df, field.target_col)

        for description, identifier in zip(
            descriptions,
            identifiers,
        ):

            if not _present(description, field.name):
                continue

            total += 1

            if (
                _present(identifier, field.target_col)
                and onto.has(clean(identifier))
            ):
                valid += 1

    ontology_check = _check(
        "I2",
        "Interoperable",
        "Cobertura de identificadores ontológicos válidos",
        valid,
        total,
        detail=", ".join(evaluated_fields),
        limitation=(
            "A existência do identificador na ontologia "
            "não comprova sua correspondência semântica "
            "com a descrição original."
        ),
    )

    return [format_check, ontology_check]


# ============================================================
# R — REUSABLE
# ============================================================

def _license_check(license_declared):

    declared = _present(
        license_declared,
        "license",
    )

    return _check(
        "R1",
        "Reusable",
        "Presença de declaração de licença",
        int(declared),
        1,
        detail=clean(license_declared),
        limitation=(
            "Não verifica validade jurídica, "
            "autenticidade ou condições da licença."
        ),
    )


def _provenance_check(
    df,
    schema,
    changes,
    df_original,
    blocked,
):

    description = (
        "Cobertura de proveniência das alterações"
    )

    if changes is None or df_original is None:

        return _check(
            "R2",
            "Reusable",
            description,
            status="NOT_EVALUATED",
            detail="Dados originais ou log indisponíveis.",
            aggregate=False,
        )

    if len(df) != len(df_original):

        return _check(
            "R2",
            "Reusable",
            description,
            status="NOT_EVALUATED",
            detail="Quantidade de registros divergente.",
            aggregate=False,
        )

    idc = schema.id_column

    if not idc or idc in blocked or idc not in df.columns or idc not in df_original.columns:
        return _check("R2", "Reusable", description,
                      status="NOT_EVALUATED", aggregate=False,
                      detail="Identificador operacional indisponível.")

    before_ids = _col(df_original, idc)
    after_ids = _col(df, idc)

    if before_ids != after_ids:

        return _check(
            "R2",
            "Reusable",
            description,
            status="NOT_EVALUATED",
            detail="Identificadores ou ordem divergentes.",
            aggregate=False,
        )

    # O pipeline preserva a ordem dos registros.
    # source_row é uma posição iniciada em 1.

    logged = set()

    for change in changes:

        if change.origin not in {"rule", "llm", "human"}:
            continue

        if change.original == change.final:
            continue

        source_row = getattr(
            change,
            "source_row",
            None,
        )

        if source_row is None:
            continue

        logged.add((
            source_row,
            str(change.record_id),
            change.field,
            str(change.original),
            str(change.final),
        ))

    changed = 0
    covered = 0

    for field in schema.fields:

        column = field.target_col

        if (
            field.name in blocked
            or column in blocked
        ):
            continue

        if column not in df.columns:
            continue

        before = _col(df_original, column)
        after = _col(df, column)

        for position, (old, new) in enumerate(
            zip(before, after),
            start=1,
        ):

            old = str(old)
            new = str(new)

            if old == new:
                continue

            changed += 1

            key = (
                position,
                str(after_ids[position - 1]),
                column,
                old,
                new,
            )

            if key in logged:
                covered += 1

    return _check(
        "R2",
        "Reusable",
        description,
        covered,
        changed,
        detail=f"{changed} células alteradas.",
        limitation=(
            "Avalia alterações nos campos-alvo, "
            "não toda a proveniência científica "
            "do dataset."
        ),
        aggregate=False,
    )


# ============================================================
# Q — QUALIDADE COMPLEMENTAR
# ============================================================

def _completeness_check(df, schema, blocked):

    present = 0
    total = 0

    for field in schema.fields:

        if field.name in blocked:
            continue

        if field.name not in df.columns or field.target_col in blocked:
            continue

        for value in _col(df, field.name):

            total += 1

            if _present(value, field.name):
                present += 1

    return _check(
        "Q1",
        "Quality",
        "Completude dos campos descritivos",
        present,
        total,
        limitation=(
            "Ausência de informação não significa "
            "necessariamente erro científico."
        ),
        aggregate=False,
    )


# ============================================================
# API pública
# ============================================================

def fair_checks(
    df,
    schema,
    onto=None,
    license_declared="",
    changes=None,
    df_original=None,
    *,
    blocked_fields=None,
):

    """Calcula indicadores locais relacionados ao FAIR.

    Para avaliar a proveniência, df_original deve representar
    a tabela imediatamente anterior à etapa avaliada.

    Na curadoria automática:
    df_original = metadados mapeados (T0)
    df = metadados curados automaticamente (T1)

    Na revisão humana:
    df_original = metadados curados automaticamente (T1)
    df = metadados revisados (T2)

    Os indicadores não constituem certificação FAIR.
    """

    blocked = set(blocked_fields or [])

    checks = []

    checks.extend(
        _findable_checks(df, schema, blocked)
    )

    checks.extend(
        _accessible_checks(df, blocked)
    )

    checks.extend(
        _interoperable_checks(
            df,
            schema,
            onto,
            blocked,
        )
    )

    checks.append(
        _license_check(license_declared)
    )

    checks.append(
        _provenance_check(
            df,
            schema,
            changes,
            df_original,
            blocked,
        )
    )

    checks.append(
        _completeness_check(
            df,
            schema,
            blocked,
        )
    )

    return checks


def fair_score(checks):

    """Índice exploratório dos indicadores mensurados.

    Não representa uma certificação FAIR.
    """

    values = [
        check["score"]
        for check in checks
        if check["score"] is not None
        and check.get("aggregate", True)
    ]

    if not values:
        return None

    return round(
        sum(values) / len(values),
        4,
    )


def compare_fair(before, after):

    """Compara apenas indicadores mensurados em ambas
    as avaliações.
    """

    before_by_id = {
        check["id"]: check
        for check in before
    }

    after_by_id = {
        check["id"]: check
        for check in after
    }

    comparisons = []

    for cid, current in after_by_id.items():

        previous = before_by_id.get(cid)

        if previous is None:
            continue

        old = previous["score"]
        new = current["score"]

        comparable = (
            old is not None
            and new is not None
        )

        comparisons.append({
            "id": cid,
            "principle": current["principle"],
            "description": current["description"],
            "before": old,
            "after": new,
            "before_denominator": previous.get(
                "denominator"
            ),
            "after_denominator": current.get(
                "denominator"
            ),
            "delta": (
                round(new - old, 4)
                if comparable
                else None
            ),
            "comparable": comparable,
            "aggregate": current.get(
                "aggregate",
                True,
            ),
        })

    common = [
        item
        for item in comparisons
        if item["comparable"]
        and item["aggregate"]
    ]

    score_before = None
    score_after = None

    if common:

        score_before = round(
            sum(item["before"] for item in common)
            / len(common),
            4,
        )

        score_after = round(
            sum(item["after"] for item in common)
            / len(common),
            4,
        )

    return {
        "method": "common_measured_indicators",
        "score_before": score_before,
        "score_after": score_after,
        "delta": (
            round(score_after - score_before, 4)
            if common
            else None
        ),
        "common_indicators": [
            item["id"]
            for item in common
        ],
        "comparisons": comparisons,
        "disclaimer": (
            "Indicadores operacionais locais. "
            "Não constituem certificação FAIR."
        ),
    }
    
    
# ============================================================
# Avaliação FAIR da revisão humana
# ============================================================

def evaluate_review_fair(
    result,
    review,
    schema,
    onto=None,
    license_declared="",
):

    """Avalia separadamente a contribuição da revisão humana.

    T0: metadados mapeados.
    T1: metadados curados automaticamente.
    T2: metadados revisados pelo pesquisador.

    A proveniência é avaliada por etapa, sem misturar
    alterações automáticas e humanas.
    """

    schema = getattr(result, "operational_schema", None) or schema
    blocked = result.blocked_fields

    # --------------------------------------------------------
    # T0 — Antes da curadoria automática
    # --------------------------------------------------------

    mapped_checks = fair_checks(
        result.mapped,
        schema,
        onto=onto,
        license_declared=license_declared,
        blocked_fields=blocked,
    )

    # --------------------------------------------------------
    # T1 — Depois da curadoria automática
    # --------------------------------------------------------

    automatic_checks = fair_checks(
        result.curated,
        schema,
        onto=onto,
        license_declared=license_declared,
        changes=result.changes,
        df_original=result.mapped,
        blocked_fields=blocked,
    )

    # --------------------------------------------------------
    # T2 — Depois da revisão humana
    # --------------------------------------------------------

    reviewed_checks = fair_checks(
        review.curated,
        schema,
        onto=onto,
        license_declared=license_declared,
        changes=review.changes,
        df_original=result.curated,
        blocked_fields=blocked,
    )

    # --------------------------------------------------------
    # Comparações independentes
    # --------------------------------------------------------

    automatic_comparison = compare_fair(
        mapped_checks,
        automatic_checks,
    )

    human_comparison = compare_fair(
        automatic_checks,
        reviewed_checks,
    )

    return {
        "stages": {
            "T0": {
                "description": "Metadados mapeados",
                "checks": mapped_checks,
                "score": fair_score(mapped_checks),
            },
            "T1": {
                "description": "Curadoria automática",
                "checks": automatic_checks,
                "score": fair_score(automatic_checks),
            },
            "T2": {
                "description": "Revisão humana",
                "checks": reviewed_checks,
                "score": fair_score(reviewed_checks),
            },
        },
        "comparisons": {
            "automatic": automatic_comparison,
            "human_review": human_comparison,
        },
        "provenance": {
            "automatic": next(
                check
                for check in automatic_checks
                if check["id"] == "R2"
            ),
            "human_review": next(
                check
                for check in reviewed_checks
                if check["id"] == "R2"
            ),
        },
        "disclaimer": (
            "Indicadores operacionais locais relacionados "
            "aos princípios FAIR. A proveniência é avaliada "
            "separadamente para cada etapa. Os resultados "
            "não constituem certificação FAIR."
        ),
    }


# Avaliação descritiva: interface pública para os novos relatórios.
def describe_fair(result, schema=None, onto=None, *, review=None):
    """Organiza evidências observadas, sem atribuir conformidade ou nota FAIR.

    A exportação e a publicação externa não são verificadas aqui.
    As funções anteriores permanecem apenas para compatibilidade temporária.
    """
    schema = getattr(result, "operational_schema", None) or schema
    if schema is None:
        raise ValueError("Informe o esquema operacional.")
    original = result.original
    final = review.curated if review is not None else result.curated
    previous = result.curated if review is not None else result.mapped
    changes = review.changes if review is not None else result.changes
    blocked = set(result.blocked_fields)
    idc = schema.id_column
    identifier_preserved = None
    if idc and idc in result.mapped.columns and idc in final.columns:
        identifier_preserved = result.mapped[idc].reset_index(drop=True).equals(
            final[idc].reset_index(drop=True))
    checks = fair_checks(final, schema, onto=onto, changes=changes,
                         df_original=previous, blocked_fields=blocked)
    by_id = {check['id']: check for check in checks}

    def evidence(cid):
        return {k: v for k, v in by_id[cid].items()
                if k not in {'id', 'principle', 'aggregate'}}

    return {
        'method': 'descriptive_evidence',
        'stage': 'T2' if review is not None else 'T1',
        'Findable': {
            'question': 'Os registros podem ser identificados localmente?',
            'identifier': idc or None,
            'identifier_preserved': identifier_preserved,
            'presence': evidence('F1'),
            'local_uniqueness': evidence('F2'),
            'limitation': 'Persistência global e indexação externa não avaliadas.',
        },
        'Accessible': {
            'question': 'Os resultados podem ser recuperados e disponibilizados?',
            'data_references': evidence('A1'),
            'export_verified': None,
            'limitation': 'Exportação efetiva deve ser verificada no relatório de saída; publicação e protocolos externos não avaliados.',
        },
        'Interoperable': {
            'question': 'Os resultados utilizam estruturas e vocabulários compartilhados?',
            'active_fields': schema.names(),
            'format_validity': evidence('I1'),
            'ontology_coverage': evidence('I2'),
            'limitation': 'Validade formal não comprova equivalência semântica nem integração externa.',
        },
        'Reusable': {
            'question': 'As operações podem ser compreendidas e rastreadas?',
            'original_rows': len(original),
            'output_rows': len(final),
            'original_columns_retained': all(c in final.columns for c in original.columns),
            'provenance': evidence('R2'),
            'limitation': 'Preservação estrutural não implica igualdade de todos os valores; direitos de reutilização não avaliados.',
        },
        'quality': {'completeness': evidence('Q1')},
        'disclaimer': 'Evidências locais de contribuição aos princípios FAIR, sem certificação ou pontuação global.',
    }
