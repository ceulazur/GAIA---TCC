from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
import streamlit as st

from gaia.ingestion import read_table
from gaia.textutil import classify_value


# ============================================================
# Configuração da aplicação
# ============================================================

st.set_page_config(
    page_title="GAIA | Ancient DNA Metadata Curation",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)


# ============================================================
# Funções auxiliares
# ============================================================

@st.cache_data(show_spinner=False)
def load_metadata(filename: str, content: bytes) -> pd.DataFrame:
    """Utiliza o módulo oficial de ingestão do GAIA."""

    with TemporaryDirectory() as directory:
        path = Path(directory) / Path(filename).name
        path.write_bytes(content)

        return read_table(path)


@st.cache_data(show_spinner=False)
def profile_metadata(df: pd.DataFrame) -> pd.DataFrame:
    """Resume a disponibilidade dos valores por coluna."""

    profiles = []

    for column in df.columns:
        counts = df[column].map(
            lambda value: classify_value(value, column)
        ).value_counts()

        total = len(df)

        present = int(counts.get("PRESENT", 0))
        missing = int(counts.get("MISSING", 0))
        unknown = int(counts.get("UNKNOWN", 0))
        unavailable = int(counts.get("UNAVAILABLE", 0))
        contextual = int(counts.get("CONTEXT_DEPENDENT", 0))

        profiles.append({
            "Campo": column,
            "Presentes": present,
            "Ausentes": missing,
            "Desconhecidos": unknown,
            "Indisponíveis": unavailable,
            "Dependentes de contexto": contextual,
            "Disponibilidade (%)": round(
                present / total * 100, 2
            ) if total else 0,
            "Valores distintos": int(df[column].nunique()),
        })

    return pd.DataFrame(profiles)


# ============================================================
# Barra lateral
# ============================================================

with st.sidebar:
    st.title("GAIA")

    st.caption(
        "Ancient DNA Metadata Curation"
    )

    st.divider()

    page = st.radio(
        "Navegação",
        [
            "Visão geral",
            "Diagnóstico",
        ],
    )

    st.divider()

    uploaded_file = st.file_uploader(
        "Importar metadados",
        type=[
            "csv",
            "tsv",
            "janno",
            "xlsx",
            "xls",
            "json",
            "xml",
        ],
        help="Selecione um arquivo contendo metadados.",
    )

    st.divider()

    st.caption(
        "GAIA — Sistema multiagente para curadoria "
        "de metadados de DNA antigo, orientado "
        "pelos princípios FAIR."
    )

    st.caption("Universidade Federal do Ceará")


# ============================================================
# Importação
# ============================================================

if uploaded_file is None:
    st.title("GAIA")

    st.subheader(
        "Curadoria inteligente de metadados de DNA antigo"
    )

    st.write(
        "Importe um conjunto de metadados para explorar "
        "sua estrutura, disponibilidade e qualidade."
    )

    st.info(
        "Selecione um arquivo na barra lateral para começar."
    )

    st.markdown(
        """
        **Formatos de entrada suportados**

        CSV · TSV · JANNO · XLSX · XLS · JSON · XML
        """
    )

    st.stop()


try:
    with st.spinner("Importando metadados..."):
        df = load_metadata(
            uploaded_file.name,
            uploaded_file.getvalue(),
        )

except Exception as error:
    st.error(f"Não foi possível importar o arquivo: {error}")
    st.stop()


# ============================================================
# Visão geral
# ============================================================

if page == "Visão geral":

    st.title("Visão geral dos metadados")
    st.caption(uploaded_file.name)

    col1, col2, col3 = st.columns(3)

    col1.metric("Registros", f"{len(df):,}")
    col2.metric("Campos", len(df.columns))
    col3.metric(
        "Formato",
        Path(uploaded_file.name).suffix.upper(),
    )

    st.divider()

    st.subheader("Exploração dos registros")

    selected_columns = st.multiselect(
        "Campos para visualização",
        options=df.columns.tolist(),
        default=df.columns.tolist()[:10],
    )

    if selected_columns:
        st.dataframe(
            df[selected_columns],
            use_container_width=True,
            hide_index=True,
        )
    else:
        st.info("Selecione pelo menos um campo.")

    st.divider()

    st.subheader("Estrutura dos metadados")

    structure = pd.DataFrame({
        "Posição": range(1, len(df.columns) + 1),
        "Campo original": df.columns,
    })

    st.dataframe(
        structure,
        use_container_width=True,
        hide_index=True,
    )


# ============================================================
# Diagnóstico preliminar
# ============================================================

elif page == "Diagnóstico":

    st.title("Diagnóstico dos metadados")
    st.caption(uploaded_file.name)

    with st.spinner("Analisando disponibilidade dos dados..."):
        profile = profile_metadata(df)

    st.subheader("Disponibilidade das informações")

    col1, col2, col3 = st.columns(3)

    col1.metric(
        "Valores presentes",
        f"{profile['Presentes'].sum():,}",
    )

    col2.metric(
        "Valores ausentes",
        f"{profile['Ausentes'].sum():,}",
    )

    col3.metric(
        "Valores indisponíveis",
        f"{profile['Indisponíveis'].sum():,}",
    )

    st.info(
        "Informações ausentes, desconhecidas ou indisponíveis "
        "não constituem necessariamente erros científicos. "
        "Sua interpretação depende do contexto."
    )

    st.divider()

    st.subheader("Perfil por campo")

    ordered = profile.sort_values(
        "Disponibilidade (%)",
        ascending=True,
    )

    st.dataframe(
        ordered,
        use_container_width=True,
        hide_index=True,
        column_config={
            "Disponibilidade (%)": st.column_config.ProgressColumn(
                "Disponibilidade (%)",
                min_value=0,
                max_value=100,
                format="%.2f%%",
            )
        },
    )

    st.subheader("Campos com menor disponibilidade")

    chart_data = ordered.head(15).set_index("Campo")

    st.bar_chart(
        chart_data["Disponibilidade (%)"],
        horizontal=True,
    )

    st.divider()

    st.subheader("Classificação dos valores")

    categories = [
        "Presentes",
        "Ausentes",
        "Desconhecidos",
        "Indisponíveis",
        "Dependentes de contexto",
    ]

    distribution = profile[categories].sum()

    st.bar_chart(distribution)

    st.download_button(
        label="Exportar perfil de disponibilidade",
        data=profile.to_csv(index=False).encode("utf-8-sig"),
        file_name="gaia_metadata_profile.csv",
        mime="text/csv",
    )

    st.caption(
        "Diagnóstico preliminar de disponibilidade. "
        "A avaliação semântica e científica será realizada "
        "pelos componentes especializados do GAIA."
    )
