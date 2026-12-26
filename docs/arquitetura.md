# Arquitetura do GAIA

## Visão geral

O GAIA é um protótipo de pesquisa em Python, com coordenação centralizada e execução sequencial de agentes especializados. A autonomia é delimitada por regras e contratos de dados; não há negociação entre agentes nem aprendizagem autônoma.

![Arquitetura geral](diagramas/arquitetura-geral.svg)

## Fluxo e componentes

| Etapa | Implementação | Responsabilidade |
|---|---|---|
| Ingestão | `ingestion/`, `tabular.py` | Leitura de estruturas tabulares e conversão para DataFrame |
| Reconhecimento | `mapping.py` | Correspondências com vocabulário, conflitos e propostas de revisão |
| Esquema | `schema.py` | Identificador e atributos operacionais |
| Diagnóstico | `diagnostics.py` | Evidências de inconsistência e restrições |
| Coordenação | `pipeline.py` | Contexto, ordem de execução e resultados |
| Curadoria | `agents.py` | Curador, Normalizador e Ontológico |
| Conhecimento | `rules.py`, `countries.py`, `ontology.py` | Regras e consulta local à Uberon |
| Inferência | `llm.py` | JSON, cache, chamadas externas ou locais |
| Revisão | `review.py` | Aprovação, edição e rejeição de propostas |
| Evidências | `report.py`, `fair.py` | Exportação, intervenções e indicadores FAIR |

## Representação e agentes

`Schema` e `Field` descrevem atributos e restrições. `Ctx` reúne esquema, ontologia, cliente LLM, alterações, diagnósticos, bloqueios e sugestões. `Change` registra identificador, atributo, valores original e final, agente, origem, regra e justificativa. `PipelineConfig` seleciona mecanismos; `PipelineResult` reúne as etapas e evidências da curadoria detalhada.

O Curador interpreta diagnósticos e estabelece restrições. O Normalizador tenta regras determinísticas antes de recorrer ao LLM; propostas cronológicas ou geográficas ambíguas não devem ser aplicadas indiscriminadamente. O Ontológico consulta nomes e sinônimos locais, pode solicitar reformulação textual ou seleção de candidatos e verifica a existência do identificador. O texto anatômico original é preservado. Existência do ID não implica equivalência semântica.

## Reconhecimento estrutural

O vocabulário em `config/vocabulary.yaml` relaciona conceitos e aliases. Correspondências ambíguas ou conflitantes podem exigir revisão. O mapeamento não deve sobrescrever colunas de origem. A CLI detalhada seleciona atributos presentes e identificadores elegíveis; o executor experimental usa o esquema fixo para comparação controlada.

## LLM, cache e falhas

O cliente suporta Gemini, Ollama e mock para testes. A chave do cache deriva de backend, modelo, sistema e prompt. Respostas recuperadas não representam novas chamadas externas. O cliente tenta novamente determinadas falhas HTTP; agentes podem abster-se quando a inferência falha. A disponibilidade externa não é garantida. Credenciais ficam no ambiente local.

## Interfaces e visualização

`curate.py` é a CLI de curadoria detalhada; `run_experiment.py` executa condições controladas. `app.py` é um protótipo Streamlit sem avaliação de usabilidade concluída. `visualization.py` apoia `inspect_schema.py` e `evaluate_mapping.py`, produzindo gráficos estruturais. A visualização da curadoria quantitativa é uma etapa separada.

## Limites

Não há processamento de sequências genômicas, calibração radiocarbônica ou certificação FAIR. A proveniência é um formato próprio, não uma implementação formal de W3C PROV. Consulte [metodologia](metodologia.md) e [reprodutibilidade](reprodutibilidade.md).
