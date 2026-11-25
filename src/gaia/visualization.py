
"""Visualização dos resultados experimentais do GAIA."""

from pathlib import Path
from collections import Counter
from matplotlib.patches import Patch

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.colors import ListedColormap

import pandas as pd
import seaborn as sns


# ==========================================
# 1. IDENTIDADE VISUAL
# ==========================================

COLORS = {
    "blue": "#287C9E",
    "turquoise": "#52B8AE",
    "purple": "#9D8BC2",
    "pink": "#CE829C",
    "amber": "#E7B66B",
    "green": "#68A88D",
    "dark_blue": "#203E59",
    "gray": "#B5C4D3"
}

STATUS_LABELS = {
    "MATCHED": "Reconhecidas",
    "REDUNDANT": "Redundantes",
    "REVIEW_REQUIRED": "Revisão necessária",
    "CONFLICT": "Conflitantes",
    "UNMAPPED": "Não mapeadas"
}

STATUS_COLORS = {
    "MATCHED": COLORS["blue"],
    "REDUNDANT": COLORS["turquoise"],
    "REVIEW_REQUIRED": COLORS["amber"],
    "CONFLICT": COLORS["pink"],
    "UNMAPPED": COLORS["gray"]
}

MODEL_LABELS = {
    "Rules": "Regras determinísticas",
    "Hybrid + Gemma": "Híbrido + Gemma",
    "Hybrid + Gemini": "Híbrido + Gemini"
}

MODEL_COLORS = {
    "Rules": COLORS["blue"],
    "Hybrid + Gemma": COLORS["purple"],
    "Hybrid + Gemini": COLORS["turquoise"]
}

FIELD_LABELS = {
    "Poseidon_ID": "Identificador genético",
    "Individual_ID": "Identificador individual",
    "Latitude": "Latitude",
    "Longitude": "Longitude",
    "Genetic_Sex": "Sexo genético",
    "Source_Tissue": "Material anatômico",
    "Country": "País"
}


sns.set_theme(
    style="white",
    context="paper",
    palette=list(COLORS.values()),
    font="DejaVu Sans",
    font_scale=1.15,
    rc={
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.titleweight": "bold",
        "axes.titlesize": 15,
        "axes.titlepad": 18,
        "axes.labelsize": 11,
        "axes.labelcolor": COLORS["dark_blue"],
        "text.color": COLORS["dark_blue"],
        "xtick.color": COLORS["dark_blue"],
        "ytick.color": COLORS["dark_blue"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.dpi": 300
    }
)


# ==========================================
# 2. FUNÇÕES AUXILIARES
# ==========================================

def format_number(value):
    """Formata números no padrão brasileiro."""

    return f"{value:,.0f}".replace(",", ".")


def format_percent(value):
    """Formata percentuais no padrão brasileiro."""

    return f"{value:.1f}".replace(".", ",") + "%"


def format_axis(value, position):
    return format_number(value)


def save_figure(fig, output_dir, filename):
    """Exporta a figura em formatos raster e vetoriais."""

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    fig.text(
        0.02,
        0.015,
        "Fonte: resultados experimentais do GAIA. "
        "Elaboração própria.",
        fontsize=8,
        color="#718096"
    )

    fig.tight_layout(rect=[0, 0.06, 1, 1])

    for extension in ["png", "pdf", "svg"]:

        fig.savefig(
            output_dir / f"{filename}.{extension}",
            dpi=300,
            bbox_inches="tight",
            facecolor="white"
        )

    plt.close(fig)


def style_axis(ax, direction="x"):
    """Aplica um estilo visual consistente aos eixos."""

    ax.set_axisbelow(True)

    ax.grid(
        axis=direction,
        color="#E2E8F0",
        linestyle="--",
        linewidth=0.7
    )

    ax.tick_params(length=0)

    sns.despine(
        ax=ax,
        left=True,
        bottom=True
    )

    if direction == "x":

        ax.xaxis.set_major_formatter(
            FuncFormatter(format_axis)
        )

        ax.xaxis.set_major_locator(
            MaxNLocator(integer=True)
        )

    else:

        ax.yaxis.set_major_formatter(
            FuncFormatter(format_axis)
        )

        ax.yaxis.set_major_locator(
            MaxNLocator(integer=True)
        )


def conflict_labels(conflicts):
    """Identifica os pares sem confundir conceitos repetidos."""

    counts = Counter(
        conflict["target"] for conflict in conflicts
    )

    labels = []

    for conflict in conflicts:

        target = conflict["target"]
        label = FIELD_LABELS.get(target, target)

        if counts[target] > 1:

            label += (
                f"\n{conflict['source_a']} × "
                f"{conflict['source_b']}"
            )

        labels.append(label)

    return labels


# ==========================================
# 3. RECONHECIMENTO DE ESQUEMA
# ==========================================

def plot_mapping_status(matches, output_dir):
    """Distribuição das situações de mapeamento."""

    if not matches:
        return

    counts = Counter(
        match["status"] for match in matches
    )

    statuses = [
        status for status in STATUS_LABELS
        if counts.get(status, 0) > 0
    ]

    # Preserva categorias novas que possam surgir.
    statuses += [
        status for status in counts
        if status not in STATUS_LABELS
    ]

    labels = [
        STATUS_LABELS.get(status, status)
        for status in statuses
    ]

    values = [
        counts[status] for status in statuses
    ]

    colors = [
        STATUS_COLORS.get(status, COLORS["gray"])
        for status in statuses
    ]

    fig, ax = plt.subplots(
        figsize=(9, max(3.5, len(statuses) * 0.65 + 2))
    )

    bars = ax.barh(
        labels,
        values,
        color=colors,
        height=0.55
    )

    total = len(matches)

    ax.bar_label(
        bars,
        labels=[
            f"{format_number(value)} "
            f"({format_percent(value / total * 100)})"
            for value in values
        ],
        padding=8,
        fontsize=10
    )

    ax.invert_yaxis()

    ax.set_xlim(0, max(values) * 1.40)

    ax.set_title(
        "Reconhecimento de metadados",
        loc="left"
    )

    ax.set_xlabel("Quantidade de colunas")

    style_axis(ax)

    legend_handles = [
        Patch(
            facecolor=STATUS_COLORS[status],
            label=STATUS_LABELS[status]
        )
        for status in STATUS_LABELS
    ]

    ax.legend(
        handles=legend_handles,
        title="Situação do mapeamento",
        loc="upper center",
        bbox_to_anchor=(0.5, -0.20),
        ncol=3,
        fontsize=9,
        title_fontsize=10,
        frameon=False
    )
    save_figure(
        fig,
        output_dir,
        "mapping_status"
    )


# ==========================================
# 4. DIAGNÓSTICO DE CONFLITOS
# ==========================================

def plot_conflict_diagnostics(conflicts, output_dir):
    """Distribuição dos resultados das comparações."""

    if not conflicts:
        return

    df = pd.DataFrame(conflicts)

    fields = {
        "equal": "Igualdade textual",
        "equivalent": "Equivalência numérica",
        "different": "Divergências",
        "both_missing": "Ambos ausentes",
        "only_a": "Presente apenas em A",
        "only_b": "Presente apenas em B"
    }

    field_colors = {
        "equal": COLORS["blue"],
        "equivalent": COLORS["turquoise"],
        "different": COLORS["pink"],
        "both_missing": COLORS["gray"],
        "only_a": COLORS["amber"],
        "only_b": COLORS["purple"]
    }

    fig, ax = plt.subplots(
        figsize=(10, max(4.5, len(df) * 0.75 + 2))
    )

    labels = conflict_labels(conflicts)

    left = [0] * len(df)

    for field, label in fields.items():

        values = (
            df[field].fillna(0).tolist()
            if field in df.columns
            else [0] * len(df)
        )

        if sum(values) == 0:
            continue

        ax.barh(
            labels,
            values,
            left=left,
            height=0.55,
            label=label,
            color=field_colors[field]
        )

        left = [
            previous + value
            for previous, value in zip(left, values)
        ]

    ax.invert_yaxis()

    ax.set_title(
        "Diagnóstico de equivalência entre colunas",
        loc="left"
    )

    ax.set_xlabel("Quantidade de registros")

    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        ncol=2,
        fontsize=9
    )

    style_axis(ax)

    save_figure(
        fig,
        output_dir,
        "conflict_diagnostics"
    )


# ==========================================
# 5. COMPARAÇÃO TEXTUAL E NUMÉRICA
# ==========================================

def plot_conflict_comparison(conflicts, output_dir):
    """Compara divergências textuais e numéricas."""

    numeric = [
        conflict for conflict in conflicts
        if conflict.get("comparison") == "numeric"
    ]

    if not numeric:
        return

    rows = []

    for conflict, label in zip(
        numeric,
        conflict_labels(numeric)
    ):

        rows.extend([
            {
                "Campo": label,
                "Método": "Comparação textual",
                "Divergências": (
                    conflict["different"]
                    + conflict.get("equivalent", 0)
                )
            },
            {
                "Campo": label,
                "Método": "Comparação numérica",
                "Divergências": conflict["different"]
            }
        ])

    df = pd.DataFrame(rows)

    fig, ax = plt.subplots(
        figsize=(9, max(4, len(numeric) * 0.9 + 2))
    )

    sns.barplot(
        data=df,
        y="Campo",
        x="Divergências",
        hue="Método",
        palette={
            "Comparação textual": COLORS["pink"],
            "Comparação numérica": COLORS["turquoise"]
        },
        saturation=1,
        errorbar=None,
        ax=ax
    )

    for container in ax.containers:

        ax.bar_label(
            container,
            labels=[
                format_number(value)
                for value in container.datavalues
            ],
            padding=5
        )

    ax.set_xlim(
        0,
        max(df["Divergências"].max(), 1) * 1.25
    )

    ax.set_title(
        "Divergências por método de comparação",
        loc="left"
    )

    ax.set_xlabel("Quantidade de divergências")
    ax.set_ylabel("")

    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        ncol=2,
        title=None
    )

    style_axis(ax)

    save_figure(
        fig,
        output_dir,
        "conflict_comparison"
    )


# ==========================================
# 6. MAPA DE CALOR
# ==========================================

def plot_agreement_heatmap(conflicts, output_dir):
    """Compara concordância textual e sensível ao tipo."""

    if not conflicts:
        return

    rows = []

    for conflict in conflicts:

        equal = conflict["equal"]
        equivalent = conflict.get("equivalent", 0)
        different = conflict["different"]

        comparable = equal + equivalent + different

        rows.append({
            "Comparação textual": (
                equal / comparable * 100
                if comparable else float("nan")
            ),
            "Comparação por tipo": (
                (equal + equivalent) / comparable * 100
                if comparable else float("nan")
            )
        })

    matrix = pd.DataFrame(
        rows,
        index=conflict_labels(conflicts)
    )

    annotations = matrix.apply(
        lambda column: column.map(
            lambda value: (
                format_percent(value)
                if pd.notna(value) else "N/A"
            )
        )
    )

    fig, ax = plt.subplots(
        figsize=(8, max(3.5, len(matrix) * 0.7 + 2))
    )

    cmap = sns.blend_palette(
        [
            "#F5DCE4",
            "#F4E6B8",
            "#A9DED5",
            COLORS["blue"]
        ],
        as_cmap=True
    )

    sns.heatmap(
        matrix,
        annot=annotations,
        fmt="",
        cmap=cmap,
        vmin=0,
        vmax=100,
        linewidths=2,
        linecolor="white",
        cbar_kws={
            "label": "Concordância (%)",
            "shrink": 0.8
        },
        ax=ax
    )

    ax.set_title(
        "Concordância entre colunas",
        loc="left"
    )

    ax.set_xlabel("")
    ax.set_ylabel("")

    ax.tick_params(
        axis="both",
        rotation=0,
        length=0
    )

    save_figure(
        fig,
        output_dir,
        "agreement_heatmap"
    )


# ==========================================
# 7. AVALIAÇÃO COMPARATIVA DOS MODELOS
# ==========================================

def plot_model_comparison(expected, predictions, output_dir):
    """Compara as propostas com o mapeamento esperado."""

    if not expected or not predictions:
        raise ValueError("A avaliação exige dados de referência.")

    results = []
    details = []

    for model, matches in predictions.items():

        obtained = {
            match["source"]: match
            for match in matches
        }

        correct = 0
        incorrect = 0
        missing = 0

        tp = 0
        fp = 0
        fn = 0

        for source, target in expected.items():

            match = obtained.get(source)

            prediction = (
                match.get("target")
                if match is not None
                else None
            )

            if match is None:

                outcome = "Ausente"
                missing += 1

            elif prediction == target:

                outcome = "Correto"
                correct += 1

            else:

                outcome = "Incorreto"
                incorrect += 1

            if match is not None and prediction is not None:

                if prediction == target:
                    tp += 1
                else:
                    fp += 1

            if target is not None and (
                match is None or prediction != target
            ):
                fn += 1

            details.append({
                "Modelo": MODEL_LABELS.get(model, model),
                "Coluna": source,
                "Esperado": target,
                "Obtido": prediction,
                "Resultado": outcome,
                "Método": (
                    match.get("method")
                    if match else None
                ),
                "Status": (
                    match.get("status")
                    if match else None
                )
            })

        precision = tp / (tp + fp) if tp + fp else 0

        recall = tp / (tp + fn) if tp + fn else 0

        f1 = (
            2 * precision * recall / (precision + recall)
            if precision + recall else 0
        )

        results.append({
            "Modelo": MODEL_LABELS.get(model, model),
            "Esperados": len(expected),
            "Corretos": correct,
            "Incorretos": incorrect,
            "Ausentes": missing,
            "Acurácia": correct / len(expected),
            "Precisão": precision,
            "Revocação": recall,
            "F1": f1
        })

    df = pd.DataFrame(results)
    detail_df = pd.DataFrame(details)

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df.to_csv(
        output_dir / "model_comparison.csv",
        index=False,
        encoding="utf-8-sig"
    )

    detail_df.to_csv(
        output_dir / "mapping_details.csv",
        index=False,
        encoding="utf-8-sig"
    )

    # Gráfico de resultados esperados e obtidos.

    fig, ax = plt.subplots(figsize=(9, 5))

    left = [0] * len(df)

    for column, color in [
        ("Corretos", COLORS["green"]),
        ("Incorretos", COLORS["pink"]),
        ("Ausentes", COLORS["gray"])
    ]:

        values = df[column].tolist()

        bars = ax.barh(
            df["Modelo"],
            values,
            left=left,
            label=column,
            color=color,
            height=0.5
        )

        ax.bar_label(
            bars,
            labels=[
                str(value) if value > 0 else ""
                for value in values
            ],
            label_type="center"
        )

        left = [
            previous + value
            for previous, value in zip(left, values)
        ]

    ax.axvline(
        len(expected),
        color=COLORS["dark_blue"],
        linestyle="--",
        label="Total esperado"
    )

    ax.invert_yaxis()

    ax.set_title(
        "Resultados esperados e obtidos",
        loc="left"
    )

    ax.set_xlabel("Quantidade de colunas")

    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        ncol=2
    )

    style_axis(ax)

    save_figure(
        fig,
        output_dir,
        "model_comparison"
    )

    # Mapa de calor das métricas.

    matrix = df.set_index("Modelo")[
        ["Acurácia", "Precisão", "Revocação", "F1"]
    ] * 100

    annotations = matrix.apply(
        lambda column: column.map(format_percent)
    )

    fig, ax = plt.subplots(figsize=(9, 4))

    sns.heatmap(
        matrix,
        annot=annotations,
        fmt="",
        cmap=sns.light_palette(
            COLORS["blue"],
            as_cmap=True
        ),
        vmin=0,
        vmax=100,
        linewidths=2,
        cbar_kws={"label": "Desempenho (%)"},
        ax=ax
    )

    ax.set_title(
        "Desempenho das abordagens de mapeamento",
        loc="left"
    )

    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="both", rotation=0)

    save_figure(
        fig,
        output_dir,
        "model_metrics"
    )

    # Matriz de resultados por coluna.

    outcomes = {
        "Incorreto": 0,
        "Ausente": 1,
        "Correto": 2
    }

    matrix = detail_df.pivot(
        index="Coluna",
        columns="Modelo",
        values="Resultado"
    )

    numeric_matrix = matrix.apply(
        lambda column: column.map(outcomes)
    )

    fig, ax = plt.subplots(
        figsize=(9, max(4, len(matrix) * 0.55 + 2))
    )

    sns.heatmap(
        numeric_matrix,
        annot=matrix,
        fmt="",
        cmap=ListedColormap([
            COLORS["pink"],
            COLORS["gray"],
            COLORS["turquoise"]
        ]),
        vmin=-0.5,
        vmax=2.5,
        linewidths=2,
        cbar=False,
        ax=ax
    )

    ax.set_title(
        "Avaliação por campo de metadados",
        loc="left"
    )

    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="both", rotation=0)

    save_figure(
        fig,
        output_dir,
        "mapping_matrix"
    )

    return df


# ==========================================
# 8. GERAÇÃO AUTOMÁTICA
# ==========================================

def generate_schema_plots(matches, conflicts, output_dir):
    """Gera as figuras do reconhecimento de esquema."""

    plot_mapping_status(matches, output_dir)

    plot_conflict_diagnostics(conflicts, output_dir)

    plot_conflict_comparison(conflicts, output_dir)

    plot_agreement_heatmap(conflicts, output_dir)
