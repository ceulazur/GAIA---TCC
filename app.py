"""Interface interativa do GAIA."""
import hashlib
import json
from dataclasses import asdict
from datetime import datetime, timezone
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZIP_DEFLATED
from gaia.review import (
    ReviewDecision,
    prepare_review_queue,
    apply_review,
)
import pandas as pd
import streamlit as st
from dotenv import load_dotenv
from gaia.ingestion import read_table
from gaia.textutil import classify_value
from gaia.schema import load_schema
from gaia.mapping import load_vocabulary
from gaia.ontology import load_obo
from gaia.llm import LLM
from gaia.diagnostics import run_diagnostics
from gaia.pipeline import (
    CONDITIONS,
    prepare_mapping,
    run_pipeline_detailed,
)
from gaia.fair import fair_checks, compare_fair
from gaia.report import write_curation_result
# ============================================================
# Configuração
# ============================================================
ROOT = Path(__file__).resolve().parent
SCHEMA_PATH = ROOT / "config" / "fields.yaml"
VOCABULARY_PATH = ROOT / "config" / "vocabulary.yaml"
ONTOLOGY_PATH = (
    ROOT
    / "data"
    / "ontologies"
    / "uberon-basic.obo"
)
load_dotenv(ROOT / ".env")
st.set_page_config(
    page_title="GAIA | Ancient DNA Metadata Curation",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)
# ============================================================
# Funções auxiliares
# ============================================================
def load_metadata(filename, content):
    """Importa metadados pelo módulo oficial de ingestão."""
    with TemporaryDirectory() as directory:
        path = Path(directory) / Path(filename).name
        path.write_bytes(content)
        return read_table(path)
@st.cache_resource(show_spinner=False)
def load_ontology(path, version):
    """Carrega a ontologia local.
    O argumento version permite invalidar o cache
    quando o arquivo é atualizado.
    """
    return load_obo(path)
def profile_metadata(df):
    """Resume a disponibilidade dos valores por coluna."""
    profiles = []
    for column in df.columns:
        counts = df[column].map(
            lambda value: classify_value(value, column)
        ).value_counts()
        total = len(df)
        present = int(counts.get("PRESENT", 0))
        profiles.append({
            "Campo": column,
            "Presentes": present,
            "Ausentes": int(
                counts.get("MISSING", 0)
            ),
            "Desconhecidos": int(
                counts.get("UNKNOWN", 0)
            ),
            "Indisponíveis": int(
                counts.get("UNAVAILABLE", 0)
            ),
            "Dependentes de contexto": int(
                counts.get("CONTEXT_DEPENDENT", 0)
            ),
            "Disponibilidade (%)": round(
                present / total * 100, 2
            ) if total else 0,
            "Valores distintos": int(
                df[column].nunique()
            ),
        })
    return pd.DataFrame(profiles)
def make_llm(backend):
    if backend == "none":
        return None
    return LLM(
        backend=backend,
        cache_dir=str(ROOT / "cache" / "llm"),
    )
def json_bytes(data):
    return json.dumps(
        data,
        ensure_ascii=False,
        indent=2,
    ).encode("utf-8")
def zip_results(directory):
    buffer = BytesIO()
    with ZipFile(
        buffer,
        mode="w",
        compression=ZIP_DEFLATED,
    ) as archive:
        for path in sorted(directory.iterdir()):
            if path.is_file():
                archive.write(
                    path,
                    arcname=path.name,
                )
    return buffer.getvalue()
def clear_review():
    """Limpa o estado da revisão humana."""
    for key in list(st.session_state.keys()):
        if key.startswith("review_"):
            st.session_state.pop(key, None)
def invalidate_results():
    """Invalida resultados de execuções anteriores."""
    clear_review()
    for key in [
        "diagnosis",
        "result",
        "result_directory",
        "export_zip",
        "export_directory",
        "curated_columns",
    ]:
        st.session_state.pop(key, None)
def clear_analysis():
    """Limpa a análise ao importar outro dataset."""
    invalidate_results()
    for key in [
        "mapping",
        "mapping_editor",
        "mapping_revision",
        "mapping_feedback",
        "profile",
    ]:
        st.session_state.pop(key, None)
def percentage(value):
    if value is None:
        return "Não avaliado"
    return f"{value * 100:.2f}%"
def display_table(data):
    if isinstance(data, pd.DataFrame):
        table = data
    else:
        table = pd.DataFrame(data)
    if table.empty:
        st.info("Nenhum registro disponível.")
    else:
        st.dataframe(
            table,
            use_container_width=True,
            hide_index=True,
        )
# ============================================================
# Barra lateral
# ============================================================
with st.sidebar:
    st.title("GAIA")
    st.caption(
        "Ancient DNA Metadata Curation"
    )
    st.divider()
    if "next_page" in st.session_state:
        st.session_state["navigation"] = st.session_state.pop("next_page")
    page = st.radio(
        "Navegação",
        [
            "Visão geral",
            "Mapeamento",
            "Diagnóstico",
            "Curadoria",
            "Revisão humana",
            "Avaliação FAIR",
            "Resultados",
        ],
        key="navigation",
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
    )
    st.divider()
    st.subheader("Configuração")
    backend = st.selectbox(
        "Modo de curadoria",
        options=["none", "gemini", "ollama", "llamacpp"],
        format_func=lambda value: {
            "none": "Determinística — sem LLM",
            "gemini": "Híbrida — Gemini (API)",
            "ollama": "Híbrida — Ollama (local)",
            "llamacpp": "Híbrida — llama.cpp (local)",
        }[value],
    )
    ontology_enabled = st.checkbox(
        "Utilizar ontologia Uberon",
        value=ONTOLOGY_PATH.is_file(),
        disabled=not ONTOLOGY_PATH.is_file(),
    )
    if not ONTOLOGY_PATH.is_file():
        st.warning(
            "Ontologia Uberon não encontrada."
        )
    license_declared = st.text_input(
        "Licença do dataset",
        placeholder="Informe apenas se conhecida",
    )
    external_consent = False
    if backend == "gemini":
        st.warning(
            "Valores selecionados dos metadados "
            "poderão ser enviados à API Gemini."
        )
        external_consent = st.checkbox(
            "Autorizo o processamento externo "
            "destes metadados."
        )
    st.divider()
    st.caption(
        "Sistema multiagente para curadoria "
        "de metadados de DNA antigo, "
        "orientado pelos princípios FAIR."
    )
    st.caption(
        "Universidade Federal do Ceará"
    )
# ============================================================
# Importação e estado da sessão
# ============================================================
if uploaded_file is None:
    st.title("GAIA")
    st.subheader(
        "Curadoria inteligente de metadados "
        "de DNA antigo"
    )
    st.write(
        "Explore, diagnostique, normalize e "
        "enriqueça semanticamente seus metadados."
    )
    st.info(
        "Importe um arquivo na barra lateral "
        "para iniciar."
    )
    st.markdown(
        """
        **Formatos de entrada suportados**
        CSV · TSV · JANNO · XLSX · XLS · JSON · XML
        **Funcionalidades**
        - Mapeamento semântico de campos.
        - Diagnóstico da qualidade dos metadados.
        - Normalização baseada em regras e LLM.
        - Enriquecimento ontológico com Uberon.
        - Indicadores relacionados aos princípios FAIR.
        - Rastreabilidade e exportação dos resultados.
        """
    )
    st.stop()
content = uploaded_file.getvalue()
file_id = hashlib.sha256(
    uploaded_file.name.encode("utf-8")
    + b"\x00"
    + content
).hexdigest()
try:
    if st.session_state.get("file_id") != file_id:
        with st.spinner(
            "Importando metadados..."
        ):
            new_df = load_metadata(
                uploaded_file.name,
                content,
            )
        if new_df.empty:
            raise ValueError(
                "O arquivo não contém registros."
            )
        clear_analysis()
        st.session_state["df"] = new_df
        st.session_state["file_id"] = file_id
        st.session_state["profile"] = None
    df = st.session_state["df"]
    schema = load_schema(SCHEMA_PATH)
    vocabulary = load_vocabulary(
        VOCABULARY_PATH
    )
    onto = None
    ontology_version = None
    if ontology_enabled:
        ontology_version = (
            ONTOLOGY_PATH.stat().st_mtime_ns
        )
        with st.spinner(
            "Carregando Uberon..."
        ):
            onto = load_ontology(
                str(ONTOLOGY_PATH),
                ontology_version,
            )
except Exception as error:
    st.error(
        f"Não foi possível preparar os dados: {error}"
    )
    st.stop()
settings = (
    backend,
    ontology_enabled,
    ontology_version,
    license_declared,
    external_consent,
)
if st.session_state.get("settings") != settings:
    invalidate_results()
    st.session_state["settings"] = settings
# ============================================================
# Mapeamento inicial
# ============================================================
if "mapping" not in st.session_state:
    try:
        with st.spinner(
            "Identificando campos dos metadados..."
        ):
            mapped, matches, conflicts, validation = (
                prepare_mapping(
                    df,
                    vocabulary,
                )
            )
        st.session_state["mapping"] = {
            "mapped": mapped,
            "matches": matches,
            "conflicts": conflicts,
            "validation": validation,
            "decisions": {},
        }
    except Exception as error:
        st.error(
            f"Falha no mapeamento: {error}"
        )
        st.stop()
mapping = st.session_state["mapping"]
blocked = set(
    mapping["validation"].get(
        "blocked_fields",
        [],
    )
)
# ============================================================
# Página 1 — Visão geral
# ============================================================
if page == "Visão geral":
    st.title("Visão geral dos metadados")
    st.caption(uploaded_file.name)
    col1, col2, col3 = st.columns(3)
    col1.metric(
        "Registros",
        f"{len(df):,}",
    )
    col2.metric(
        "Campos originais",
        len(df.columns),
    )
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
        key=f"preview_columns_{file_id}",
    )
    if selected_columns:
        display_table(
            df[selected_columns]
        )
    else:
        st.info(
            "Selecione pelo menos um campo."
        )
    st.divider()
    st.subheader("Estrutura dos metadados")
    display_table(
        pd.DataFrame({
            "Posição": range(
                1, len(df.columns) + 1
            ),
            "Campo original": df.columns,
        })
    )
# ============================================================
# Página 2 — Mapeamento semântico
# ============================================================
elif page == "Mapeamento":
    st.title("Mapeamento dos metadados")
    st.write("Confira a associação entre as colunas do arquivo e os campos padronizados do GAIA. Nenhuma coluna original será excluída.")
    if st.session_state.get("mapping_feedback"):
        st.success(st.session_state.pop("mapping_feedback"))
    if backend == "none":
        st.info("Para obter sugestões com IA, selecione Híbrida — Gemini ou Ollama na configuração da barra lateral.")
    elif backend == "gemini" and not external_consent:
        st.info("Autorize o processamento externo na barra lateral para habilitar as sugestões com Gemini.")
    else:
        st.caption(f"Modelo selecionado: {backend}. As sugestões não são confirmações humanas.")
    if st.button("Sugerir correspondências com IA", disabled=backend == "none" or (backend == "gemini" and not external_consent)):
        try:
            with st.spinner("Analisando correspondências..."):
                decisions = dict(mapping.get("decisions", {}))
                mapped, matches, conflicts, validation = prepare_mapping(df, vocabulary, llm=make_llm(backend), decisions=decisions)
            st.session_state["mapping"] = dict(mapped=mapped, matches=matches, conflicts=conflicts, validation=validation, decisions=decisions)
            invalidate_results()
            st.session_state["mapping_revision"] = st.session_state.get("mapping_revision", 0) + 1
            st.session_state["mapping_feedback"] = "Sugestões atualizadas. Confira as correspondências antes de continuar."
            st.rerun()
        except Exception as error:
            st.error(f"Falha no mapeamento: {error}")

    labels = {"MATCHED": "Mapeado", "REDUNDANT": "Redundante", "UNMAPPED": "Sem correspondência", "REVIEW_REQUIRED": "Requer confirmação", "CONFLICT": "Conflito", "REJECTED": "Não mapear (decisão humana)"}
    keep = "Manter situação atual"
    unmap = "Preservar sem mapear"
    rows = []
    for match in mapping["matches"]:
        rows.append({
            "Coluna do arquivo": match["source"],
            "Campo correspondente no GAIA": match.get("target") or "—",
            "Situação": labels.get(match["status"], match["status"]),
            "Decisão": keep,
        })
    counts = pd.Series([m["status"] for m in mapping["matches"]], dtype=str).value_counts()
    a, b, c, d = st.columns(4)
    a.metric("Mapeados", int(counts.get("MATCHED", 0)))
    b.metric("Redundantes", int(counts.get("REDUNDANT", 0)))
    c.metric("Sem correspondência", int(counts.get("UNMAPPED", 0) + counts.get("REJECTED", 0)))
    d.metric("Requerem revisão", int(counts.get("REVIEW_REQUIRED", 0) + counts.get("CONFLICT", 0)))
    display_table(pd.DataFrame(rows).drop(columns=["Decisão"]))
    st.subheader("Revisar uma correspondência")
    st.write("Selecione a coluna que deseja revisar e escolha seu destino. As demais permanecem como estão.")
    revision = st.session_state.get("mapping_revision", 0)
    by_source = {m["source"]: m for m in mapping["matches"]}
    sources = sorted(by_source, key=lambda name: (by_source[name]["status"] not in {"REVIEW_REQUIRED", "CONFLICT"}, name))
    source = st.selectbox("Coluna do arquivo", sources, key=f"mapping_source_{file_id}_{revision}")
    changes = {}
    save = False
    if source is not None:
        match = by_source[source]
        st.write("Campo correspondente atual:", match.get("target") or "Sem correspondência")
        st.write("Situação:", labels.get(match["status"], match["status"]))
        with st.expander("Exemplos de valores originais"):
            display_table(df[[source]].drop_duplicates().head(10))
        choice = st.selectbox("Novo campo correspondente", [keep, unmap, *vocabulary.keys()], key=f"mapping_choice_{file_id}_{revision}_{source}")
        save = st.button("Salvar decisão", type="primary", disabled=choice == keep)
        if save:
            changes[source] = None if choice == unmap else choice
    advance = st.button("Continuar para o diagnóstico")
    if save or advance:
        try:
            decisions = dict(mapping.get("decisions", {}))
            decisions.update(changes)
            if changes:
                mapped, matches, conflicts, validation = prepare_mapping(df, vocabulary, decisions=decisions, matches=mapping["matches"])
                st.session_state["mapping"] = dict(mapped=mapped, matches=matches, conflicts=conflicts, validation=validation, decisions=decisions)
                invalidate_results()
            current = st.session_state["mapping"]
            pending_count = sum(m["status"] in {"REVIEW_REQUIRED", "CONFLICT"} for m in current["matches"])
            message = f"Mapeamento salvo na sessão. {len(changes)} decisões informadas. {pending_count} correspondências ainda requerem revisão."
            st.session_state["mapping_revision"] = revision + 1
            if advance:
                st.session_state["next_page"] = "Diagnóstico"
                st.session_state["diagnosis_feedback"] = message
            else:
                st.session_state["mapping_feedback"] = message
            st.rerun()
        except Exception as error:
            st.error(f"Não foi possível salvar: {error}")
    with st.expander("Conflitos e redundâncias identificados"):
        display_table(mapping["conflicts"])
    with st.expander(f"Campos protegidos contra alterações ({len(blocked)})"):
        st.caption("Esses campos são preservados e não são processados enquanto estiverem bloqueados.")
        display_table(pd.DataFrame({"Campo": sorted(blocked)}))
    st.download_button("Exportar mapeamento", data=json_bytes({k: mapping[k] for k in ("matches", "conflicts", "validation", "decisions")}), file_name="schema_mapping.json", mime="application/json")

# ============================================================
# Página 3 — Diagnóstico
# ============================================================
elif page == "Diagnóstico":
    st.title("Diagnóstico dos metadados")
    if st.session_state.get("diagnosis_feedback"):
        st.success(st.session_state.pop("diagnosis_feedback"))
    st.caption(uploaded_file.name)
    tab1, tab2 = st.tabs([
        "Diagnóstico integrado",
        "Disponibilidade dos dados",
    ])
    with tab1:
        st.write(
            "Avaliação estrutural, sintática, "
            "geográfica, cronológica e semântica "
            "dos metadados."
        )
        if st.button(
            "Executar diagnóstico",
            type="primary",
        ):
            try:
                with st.spinner(
                    "Analisando metadados..."
                ):
                    diagnostic_view = (
                        mapping["mapped"].drop(
                            columns=list(blocked),
                            errors="ignore",
                        )
                    )
                    diagnosis = run_diagnostics(
                        diagnostic_view,
                        schema,
                        onto=onto,
                        mapping_matches=(
                            mapping["matches"]
                        ),
                        mapping_conflicts=(
                            mapping["conflicts"]
                        ),
                    )
                st.session_state[
                    "diagnosis"
                ] = diagnosis
            except Exception as error:
                st.error(
                    f"Falha no diagnóstico: {error}"
                )
        diagnosis = st.session_state.get(
            "diagnosis"
        )
        if diagnosis is not None:
            summary = diagnosis["summary"]
            col1, col2, col3 = st.columns(3)
            col1.metric(
                "Ocorrências diagnósticas",
                summary["total_diagnostics"],
            )
            col2.metric(
                "Registros afetados",
                summary["affected_records"],
            )
            col3.metric(
                "Requerem revisão",
                summary.get(
                    "by_status", {}
                ).get("REVIEW_REQUIRED", 0),
            )
            st.info(
                "Ocorrências diagnósticas não "
                "equivalem necessariamente a "
                "erros científicos."
            )
            st.subheader(
                "Distribuição por código"
            )
            by_code = summary.get(
                "by_code", {}
            )
            if by_code:
                st.bar_chart(
                    pd.Series(
                        by_code,
                        name="Ocorrências",
                    ),
                    horizontal=True,
                )
            st.subheader(
                "Distribuição por severidade"
            )
            by_severity = summary.get(
                "by_severity", {}
            )
            if by_severity:
                st.bar_chart(
                    pd.Series(
                        by_severity,
                        name="Ocorrências",
                    )
                )
            st.subheader(
                "Ocorrências identificadas"
            )
            diagnostic_df = pd.DataFrame(
                diagnosis["diagnostics"]
            )
            if not diagnostic_df.empty:
                selected_codes = st.multiselect(
                    "Filtrar códigos",
                    options=sorted(
                        diagnostic_df[
                            "code"
                        ].unique()
                    ),
                )
                if selected_codes:
                    diagnostic_df = diagnostic_df[
                        diagnostic_df[
                            "code"
                        ].isin(selected_codes)
                    ]
                display_table(diagnostic_df)
            else:
                st.success(
                    "Nenhuma ocorrência identificada "
                    "nas verificações executadas."
                )
            with st.expander(
                "Verificações executadas"
            ):
                st.json(
                    diagnosis.get("checks", {})
                )
            st.download_button(
                "Exportar diagnóstico",
                data=json_bytes(diagnosis),
                file_name="diagnostics.json",
                mime="application/json",
            )
        else:
            st.info(
                "Execute o diagnóstico para "
                "visualizar os resultados."
            )
    with tab2:
        if st.session_state["profile"] is None:
            with st.spinner(
                "Analisando disponibilidade..."
            ):
                st.session_state["profile"] = (
                    profile_metadata(df)
                )
        profile = st.session_state["profile"]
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
        ordered = profile.sort_values(
            "Disponibilidade (%)"
        )
        display_table(ordered)
        st.subheader(
            "Campos com menor disponibilidade"
        )
        st.bar_chart(
            ordered.head(15).set_index(
                "Campo"
            )["Disponibilidade (%)"],
            horizontal=True,
        )
        st.download_button(
            "Exportar perfil de disponibilidade",
            data=profile.to_csv(
                index=False
            ).encode("utf-8-sig"),
            file_name="metadata_profile.csv",
            mime="text/csv",
        )
# ============================================================
# Página 4 — Curadoria
# ============================================================
elif page == "Curadoria":
    st.title("Curadoria multiagente")
    st.write(
        "Execução coordenada dos agentes "
        "especializados do GAIA."
    )
    col1, col2, col3 = st.columns(3)
    with col1:
        st.subheader("Regras")
        st.caption(
            "Diagnóstico e retenção de valores "
            "incoerentes (coordenadas, datas)."
        )
        st.success("Habilitado")
    with col2:
        st.subheader("Normalizador")
        st.caption(
            "Padronização de valores por "
            "regras e assistência de LLM."
        )
        st.success("Habilitado")
    with col3:
        st.subheader("Ontológico")
        st.caption(
            "Associação a identificadores "
            "existentes na Uberon."
        )
        if onto is not None:
            st.success("Habilitado")
        else:
            st.warning(
                "Ontologia desabilitada"
            )
    st.divider()
    st.subheader(
        "Configuração da execução"
    )
    mode_label = "Determinística — regras e ontologia" if backend == "none" else "Híbrida — regras e assistência de LLM"
    st.markdown(f"**Modo:** {mode_label}")
    a, b, c = st.columns(3)
    a.metric("Registros", f"{len(df):,}".replace(",", "."))
    b.metric("Uberon", "Ativa" if onto is not None else "Inativa")
    c.metric("Campos protegidos", len(blocked))
    st.write("**Modelo de linguagem:**", {"none": "Não utilizado", "gemini": "Gemini (API externa)", "ollama": "Ollama (local)", "llamacpp": "llama.cpp (local)"}[backend])
    st.write("**Licença declarada:**", license_declared or "Não informada")
    st.caption("As regras são determinísticas. O Normalizador e o Ontológico podem consultar o LLM quando habilitado e necessário.")
    if blocked:
        with st.expander("Consultar campos protegidos"):
            st.write(sorted(blocked))
            st.caption("Esses campos serão preservados sem alterações.")
    if backend != "none":
        st.warning(
            "O uso de LLM pode aumentar "
            "consideravelmente o tempo de execução."
        )
    if st.button(
        "Iniciar curadoria",
        type="primary",
        disabled=(
            backend == "gemini"
            and not external_consent
        ),
    ):
        invalidate_results()
        try:
            with st.spinner(
                "Executando agentes especializados..."
            ):
                llm = make_llm(backend)
                result = run_pipeline_detailed(
                    df,
                    schema,
                    onto=onto,
                    llm=llm,
                    cfg=CONDITIONS["B2"],
                    vocabulary=vocabulary,
                    mapping_decisions=mapping.get("decisions", {}),
                    mapping_matches=(
                        mapping["matches"]
                    ),
                )
                timestamp = datetime.now(
                    timezone.utc
                ).strftime(
                    "%Y%m%d_%H%M%S_%f"
                )
                out_dir = (
                    ROOT
                    / "results"
                    / "interface"
                    / timestamp
                )
                meta = {
                    "condition": "curation",
                    "interface": "streamlit",
                    "input": uploaded_file.name,
                    "input_sha256": hashlib.sha256(
                        content
                    ).hexdigest(),
                    "config": str(SCHEMA_PATH),
                    "vocabulary": str(
                        VOCABULARY_PATH
                    ),
                    "ontology": (
                        str(ONTOLOGY_PATH)
                        if onto is not None
                        else None
                    ),
                    "license_declared": (
                        license_declared
                    ),
                    "llm_backend": backend,
                    "model": (
                        getattr(llm, "model", None)
                        if llm is not None
                        else None
                    ),
                    "llm_stats": (
                        dict(llm.stats)
                        if llm is not None
                        else {}
                    ),
                }
                directory = write_curation_result(
                    out_dir=out_dir,
                    result=result,
                    schema=schema,
                    onto=onto,
                    license_declared=license_declared,
                    meta=meta,
                )
                st.session_state["result"] = result
                st.session_state[
                    "result_directory"
                ] = directory
            st.success(
                "Curadoria concluída."
            )
        except Exception as error:
            st.error(
                f"Falha na curadoria: {error}"
            )
    result = st.session_state.get(
        "result"
    )
    if result is not None:
        col1, col2, col3 = st.columns(3)
        col1.metric(
            "Alterações aplicadas",
            result.metadata["applied_changes"],
        )
        col2.metric(
            "Sugestões para revisão",
            len(result.suggestions),
        )
        col3.metric(
            "Tempo do pipeline",
            f"{result.metadata['elapsed_seconds']:.2f} s",
        )
        st.info(
            "Consulte Revisão humana, Avaliação FAIR e Resultados "
            "para explorar a execução."
        )
# ============================================================
# Página 5 — Revisão humana
# ============================================================
elif page == "Revisão humana":
    st.title("Revisão humana")
    st.caption("Human-in-the-Loop — HITL")
    result = st.session_state.get("result")
    if result is None:
        st.warning("Execute a curadoria antes de iniciar a revisão.")
    else:
        queue = prepare_review_queue(result)
        decisions = st.session_state.get("review_decisions", [])
        review = st.session_state.get("review_result")
        resolved = {d.suggestion_id for d in decisions}
        pending = [s for s in queue if s["suggestion_id"] not in resolved]
        cols = st.columns(4)
        for col, label, value in zip(cols, ["Sugestões", "Pendentes", "Resolvidas", "Alterações humanas"], [len(queue), len(pending), len(resolved), len(review.changes) if review else 0]):
            col.metric(label, value)
        if queue:
            st.progress(len(resolved) / len(queue))
        st.info("Somente sugestões concretas podem ser revisadas. T1 permanece preservado.")
        tabs = st.tabs(["Sugestões pendentes", "Decisões registradas", "Metadados revisados", "Avaliação FAIR", "Exportação"])
        with tabs[0]:
            if not pending:
                st.info("Nenhuma sugestão pendente nesta execução.")
            else:
                items = {s["suggestion_id"]: s for s in pending}
                sid = st.selectbox("Selecionar sugestão", list(items), format_func=lambda k: f"{items[k]['record_id']} — {items[k]['field']} — Linha {items[k]['source_row']}", key="review_selected_suggestion")
                suggestion = items[sid]
                st.write("Agente:", suggestion["agent"])
                a, b = st.columns(2)
                a.caption("Valor atual — T1")
                a.code(str(suggestion["original"]) or "(vazio)", language=None)
                b.caption("Valor sugerido")
                b.code(str(suggestion["proposed"]), language=None)
                st.write("Justificativa do agente:", suggestion.get("justification", ""))
                pos = suggestion["source_row"]
                valid = type(pos) is int and 1 <= pos <= len(result.curated)
                spec = next((f for f in schema.fields if f.target_col == suggestion["field"]), None)
                if valid:
                    record = result.curated.iloc[pos - 1]
                    if spec is not None and spec.kind == "ontology":
                        st.write("Descrição anatômica original:", record.get(spec.name, ""))
                        proposed = str(suggestion["proposed"])
                        if onto is not None and onto.has(proposed):
                            st.write("Conceito Uberon:", onto.label(proposed))
                            st.caption("A existência do identificador não comprova equivalência semântica.")
                        else:
                            st.warning("Identificador não validado na ontologia local.")
                    with st.expander("Consultar registro completo"):
                        display_table(pd.DataFrame({"Campo": record.index, "Valor": record.values}))
                labels = {"PENDING": "Manter pendente", "APPROVE": "Aprovar", "EDIT": "Editar", "REJECT": "Rejeitar"}
                action = st.radio("Decisão", list(labels), format_func=labels.get, key=f"review_action_{sid}")
                with st.form(f"review_form_{sid}"):
                    value = st.text_input("Novo valor", value=str(suggestion["proposed"])) if action == "EDIT" else None
                    reason = st.text_area("Justificativa da decisão")
                    submitted = st.form_submit_button("Registrar decisão", disabled=not valid or action == "PENDING")
                if submitted:
                    try:
                        candidate = [*decisions, ReviewDecision(suggestion_id=sid, action=action, value=value, justification=reason)]
                        updated = apply_review(result, candidate, schema, onto)
                        if review is not None:
                            previous = {d["suggestion_id"]: d for d in review.decisions}
                            updated.decisions = [previous.get(d["suggestion_id"], d) for d in updated.decisions]
                            old = {(c.source_row, c.field, c.original, c.final): c for c in review.changes}
                            updated.changes = [old.get((c.source_row, c.field, c.original, c.final), c) for c in updated.changes]
                        st.session_state["review_decisions"] = candidate
                        st.session_state["review_result"] = updated
                        for key in ("review_directory", "review_zip", "review_fair_evaluation"):
                            st.session_state.pop(key, None)
                        st.session_state["review_feedback"] = "Decisão registrada."
                        st.rerun()
                    except Exception as error:
                        st.error(f"Não foi possível registrar a decisão: {error}")
            if st.session_state.get("review_feedback"):
                st.success(st.session_state.pop("review_feedback"))
        with tabs[1]:
            if review is None:
                st.info("Nenhuma decisão registrada.")
            else:
                display_table(review.decisions)
                st.download_button("Baixar decisões", json_bytes(review.decisions), "review_decisions.json", "application/json")
                st.subheader("Alterações humanas aplicadas")
                display_table([asdict(c) for c in review.changes])
        with tabs[2]:
            if review is None:
                st.info("Registre uma decisão para visualizar T2.")
            else:
                st.subheader("Metadados revisados — T2")
                columns = review.curated.columns.tolist()
                selected = st.multiselect("Campos para visualização", columns, default=columns[:10], key="review_curated_columns")
                if selected:
                    display_table(review.curated[selected])
                st.download_button("Baixar T2 TSV", review.curated.to_csv(sep="\t", index=False).encode("utf-8"), "gaia_reviewed.tsv", "text/tab-separated-values")
                st.download_button("Baixar T2 JSON", json_bytes(review.curated.to_dict("records")), "gaia_reviewed.json", "application/json")
                before = result.diagnostics_after["summary"]
                after = review.diagnostics["summary"]
                codes = sorted(set(before.get("by_code", {})) | set(after.get("by_code", {})))
                rows = [{"Código": code, "T1": before.get("by_code", {}).get(code, 0), "T2": after.get("by_code", {}).get(code, 0)} for code in codes]
                st.subheader("Diagnóstico comparativo")
                if rows:
                    st.bar_chart(pd.DataFrame(rows).set_index("Código"), stack=False)
                    display_table(rows)
                with st.expander("Diagnósticos restantes"):
                    display_table(review.diagnostics.get("diagnostics", []))
        with tabs[3]:
            if review is None:
                st.info("Registre uma decisão para avaliar T2.")
            else:
                try:
                    from gaia.fair import evaluate_review_fair
                    if "review_fair_evaluation" not in st.session_state:
                        st.session_state["review_fair_evaluation"] = evaluate_review_fair(result, review, schema, onto=onto, license_declared=license_declared)
                    evaluation = st.session_state["review_fair_evaluation"]
                    for key, label in [("automatic", "T0 → T1"), ("human_review", "T1 → T2")]:
                        comparison = evaluation["comparisons"][key]
                        st.subheader(label)
                        a, b = st.columns(2)
                        a.metric("Antes", percentage(comparison["score_before"]))
                        b.metric("Depois", percentage(comparison["score_after"]))
                        display_table(comparison["comparisons"])
                    st.subheader("Proveniência por etapa")
                    display_table([{"Etapa": key, **check} for key, check in evaluation["provenance"].items()])
                    st.caption("Indicadores exploratórios; não constituem certificação FAIR.")
                    st.download_button("Baixar avaliação FAIR", json_bytes(evaluation), "review_fair.json", "application/json")
                except Exception as error:
                    st.error(f"Falha na avaliação FAIR: {error}")
        with tabs[4]:
            if review is None:
                st.info("Registre uma decisão antes de exportar.")
            else:
                if pending:
                    st.warning(f"Revisão parcial: {len(pending)} sugestões pendentes.")
                if st.button("Exportar revisão", key="review_export_button", disabled="review_directory" in st.session_state):
                    try:
                        timestamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S_%f")
                        from gaia.report import write_review_result
                        directory = write_review_result(out_dir=ROOT / "results" / "reviews" / timestamp, result=result, review=review, schema=schema, onto=onto, license_declared=license_declared, automatic_dir=st.session_state["result_directory"], meta={"interface": "streamlit", "input": uploaded_file.name, "input_sha256": hashlib.sha256(content).hexdigest(), "llm_backend": backend})
                        st.session_state["review_directory"] = Path(directory)
                        st.success("Revisão exportada.")
                    except Exception as error:
                        st.error(f"Falha na exportação: {error}")
                directory = st.session_state.get("review_directory")
                if directory is not None:
                    st.caption(f"Diretório local: {directory}")
                    report = (directory / "report.md").read_text(encoding="utf-8")
                    with st.expander("Relatório da revisão"):
                        st.markdown(report)
                    if st.button("Preparar pacote revisado", key="review_prepare_zip"):
                        st.session_state["review_zip"] = zip_results(directory)
                    if "review_zip" in st.session_state:
                        st.download_button("Baixar todos os resultados revisados", st.session_state["review_zip"], "gaia_reviewed_results.zip", "application/zip")

# ============================================================
# Página 6 — Avaliação FAIR
# ============================================================
elif page == "Avaliação FAIR":
    st.caption("T0 → T1 — Curadoria automática")
    st.title(
        "Indicadores relacionados ao FAIR"
    )
    st.info(
        "Indicadores operacionais locais. "
        "Os resultados não constituem "
        "certificação FAIR."
    )
    result = st.session_state.get(
        "result"
    )
    if result is None:
        st.warning(
            "Execute a curadoria para visualizar "
            "a comparação antes e depois."
        )
    else:
        directory = st.session_state[
            "result_directory"
        ]
        with open(
            directory / "fair_report.json",
            encoding="utf-8",
        ) as file:
            fair_report = json.load(file)
        comparison = fair_report[
            "comparison"
        ]
        col1, col2, col3 = st.columns(3)
        col1.metric(
            "Índice exploratório inicial",
            percentage(
                comparison["score_before"]
            ),
        )
        col2.metric(
            "Índice exploratório final",
            percentage(
                comparison["score_after"]
            ),
        )
        delta = comparison["delta"]
        col3.metric(
            "Variação",
            (
                f"{delta * 100:+.2f} p.p."
                if delta is not None
                else "Não avaliado"
            ),
        )
        st.caption(
            "Índice calculado apenas sobre os "
            "indicadores agregáveis medidos "
            "nas duas etapas."
        )
        st.divider()
        st.subheader(
            "Comparação dos indicadores"
        )
        rows = []
        chart_rows = []
        for item in comparison[
            "comparisons"
        ]:
            rows.append({
                "ID": item["id"],
                "Princípio": item["principle"],
                "Indicador": item["description"],
                "Antes": percentage(
                    item["before"]
                ),
                "Depois": percentage(
                    item["after"]
                ),
                "Denominador antes": (
                    item["before_denominator"]
                ),
                "Denominador depois": (
                    item["after_denominator"]
                ),
            })
            if item["comparable"]:
                chart_rows.append({
                    "Indicador": item["id"],
                    "Antes": item["before"] * 100,
                    "Depois": item["after"] * 100,
                })
        if chart_rows:
            st.bar_chart(
                pd.DataFrame(
                    chart_rows
                ).set_index("Indicador"),
                stack=False,
            )
        display_table(rows)
        st.subheader(
            "Detalhamento dos indicadores"
        )
        for check in fair_report["after"]:
            with st.expander(
                f"{check['id']} — "
                f"{check['description']}"
            ):
                st.write(
                    "Resultado:",
                    percentage(check["score"]),
                )
                st.write(
                    "Numerador:",
                    check["numerator"],
                )
                st.write(
                    "Denominador:",
                    check["denominator"],
                )
                st.write(
                    "Estado:",
                    check["status"],
                )
                st.write(
                    "Detalhes:",
                    check["detail"],
                )
                st.caption(
                    check["limitation"]
                )
        st.download_button(
            "Exportar indicadores FAIR",
            data=json_bytes(fair_report),
            file_name="fair_report.json",
            mime="application/json",
        )
# ============================================================
# Página 7 — Resultados
# ============================================================
elif page == "Resultados":
    st.caption("T1 — Resultados automáticos")
    st.title(
        "Resultados da curadoria"
    )
    result = st.session_state.get(
        "result"
    )
    if result is None:
        st.info(
            "Execute a curadoria para "
            "visualizar os resultados."
        )
    else:
        directory = st.session_state[
            "result_directory"
        ]
        tabs = st.tabs([
            "Metadados curados",
            "Diagnóstico comparativo",
            "Proveniência",
            "Revisão humana",
            "Relatório e exportação",
        ])
        with tabs[0]:
            st.subheader(
                "Metadados curados"
            )
            selected = st.multiselect(
                "Campos para visualização",
                options=(
                    result.curated.columns.tolist()
                ),
                default=(
                    result.curated.columns.tolist()[:10]
                ),
                key="curated_columns",
            )
            if selected:
                display_table(
                    result.curated[selected]
                )
            st.download_button(
                "Baixar metadados TSV",
                data=(
                    directory / "output.tsv"
                ).read_bytes(),
                file_name="gaia_curated.tsv",
                mime="text/tab-separated-values",
            )
            st.download_button(
                "Baixar metadados JSON",
                data=(
                    directory / "output.json"
                ).read_bytes(),
                file_name="gaia_curated.json",
                mime="application/json",
            )
        with tabs[1]:
            before = result.diagnostics_before[
                "summary"
            ]
            after = result.diagnostics_after[
                "summary"
            ]
            col1, col2 = st.columns(2)
            col1.metric(
                "Ocorrências antes",
                before["total_diagnostics"],
            )
            col2.metric(
                "Ocorrências depois",
                after["total_diagnostics"],
            )
            codes = sorted(
                set(before["by_code"])
                | set(after["by_code"])
            )
            comparison_df = pd.DataFrame([
                {
                    "Código": code,
                    "Antes": before[
                        "by_code"
                    ].get(code, 0),
                    "Depois": after[
                        "by_code"
                    ].get(code, 0),
                }
                for code in codes
            ])
            if not comparison_df.empty:
                st.bar_chart(
                    comparison_df.set_index(
                        "Código"
                    ),
                    stack=False,
                )
                display_table(
                    comparison_df
                )
            st.caption(
                "Alguns diagnósticos descrevem "
                "características da entrada original "
                "e podem permanecer após o "
                "enriquecimento ontológico."
            )
        with tabs[2]:
            st.subheader(
                "Rastreabilidade das decisões"
            )
            changes_df = pd.DataFrame([
                asdict(change)
                for change in result.changes
            ])
            if not changes_df.empty:
                origins = st.multiselect(
                    "Filtrar por origem",
                    options=sorted(
                        changes_df[
                            "origin"
                        ].unique()
                    ),
                )
                only_applied = st.checkbox(
                    "Somente alterações aplicadas",
                    value=True,
                )
                if origins:
                    changes_df = changes_df[
                        changes_df[
                            "origin"
                        ].isin(origins)
                    ]
                if only_applied:
                    changes_df = changes_df[
                        changes_df["origin"].isin(
                            ["rule", "llm"]
                        )
                        & (
                            changes_df["original"]
                            != changes_df["final"]
                        )
                    ]
                display_table(changes_df)
            else:
                st.info(
                    "Nenhuma decisão registrada."
                )
            st.download_button(
                "Baixar log de proveniência",
                data=(
                    directory / "changes.jsonl"
                ).read_bytes(),
                file_name="changes.jsonl",
                mime="application/x-ndjson",
            )
        with tabs[3]:
            st.subheader(
                "Sugestões para revisão humana"
            )
            st.info(
                "Estas sugestões não foram "
                "aplicadas automaticamente. "
                "Devem ser avaliadas por "
                "um pesquisador."
            )
            display_table(
                result.suggestions
            )
            st.download_button(
                "Exportar sugestões",
                data=json_bytes(
                    result.suggestions
                ),
                file_name="suggestions.json",
                mime="application/json",
            )
        with tabs[4]:
            st.subheader(
                "Relatório de execução"
            )
            report = (
                directory / "report.md"
            ).read_text(
                encoding="utf-8"
            )
            st.markdown(report)
            with st.expander(
                "Metadados da execução"
            ):
                with open(
                    directory / "run_meta.json",
                    encoding="utf-8",
                ) as file:
                    st.json(
                        json.load(file)
                    )
            st.divider()
            st.subheader(
                "Exportação completa"
            )
            st.caption(
                f"Diretório local: {directory}"
            )
            st.download_button(
                "Baixar relatório Markdown",
                data=report.encode("utf-8"),
                file_name="report.md",
                mime="text/markdown",
            )
            st.download_button(
                "Baixar metadados da execução",
                data=(
                    directory / "run_meta.json"
                ).read_bytes(),
                file_name="run_meta.json",
                mime="application/json",
            )
            if st.button(
                "Preparar pacote completo"
            ):
                st.session_state["export_zip"] = (
                    zip_results(directory)
                )
                st.session_state["export_directory"] = (
                    str(directory)
                )
            if (
                st.session_state.get(
                    "export_directory"
                ) == str(directory)
            ):
                st.download_button(
                    "Baixar todos os resultados",
                    data=st.session_state[
                        "export_zip"
                    ],
                    file_name="gaia_results.zip",
                    mime="application/zip",
                )
