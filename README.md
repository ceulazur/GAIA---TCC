# GAIA — Curadoria Inteligente de Metadados de DNA Antigo

> Sistema multiagente híbrido para curadoria e padronização de metadados de DNA antigo, orientado pelos princípios FAIR.




## Sobre o projeto

O GAIA é um sistema multiagente desenvolvido para auxiliar pesquisadores na curadoria de metadados de DNA antigo (DNAa), combinando regras determinísticas, modelos de linguagem de grande escala (LLMs) e ontologias de domínio.

O projeto surge da necessidade de lidar com a heterogeneidade, a inconsistência e a ausência de padronização dos metadados utilizados em pesquisas paleogenômicas, fatores que dificultam a integração, a interpretação e a reutilização científica dos dados.

Sua proposta é contribuir para a qualidade e a interoperabilidade dos metadados, tendo como referência os princípios FAIR  (*Findable, Accessible, Interoperable and Reusable)*.

## Objetivo

Desenvolver e avaliar um sistema multiagente híbrido para a curadoria automatizada e a padronização ontológica de metadados descritivos de DNA antigo, considerando a qualidade dos dados, a rastreabilidade das transformações e os princípios FAIR.

## Funcionalidades

- Reconhecimento e mapeamento de esquemas de metadados.
- Diagnóstico de inconsistências estruturais e semânticas.
- Identificação de valores ausentes e conflitos entre campos.
- Normalização de valores por regras determinísticas.
- Utilização de LLMs como apoio à interpretação semântica.
- Padronização terminológica com ontologias de domínio.
- Registro das operações de curadoria.
- Avaliação experimental da qualidade dos metadados.
- Geração de relatórios e visualizações.

## Arquitetura

O GAIA adota uma abordagem híbrida, distribuindo as responsabilidades de curadoria entre componentes especializados.

| Componente                 | Responsabilidade                                                                           |
| -------------------------- | ------------------------------------------------------------------------------------------ |
| Reconhecimento de esquemas | Identificar campos e correspondências semânticas entre diferentes estruturas de metadados. |
| Regras                     | Reter para revisão valores incoerentes entre campos (coordenadas trocadas, datas fora de ordem). |
| Agente Normalizador        | Padronizar valores e representações por meio de regras determinísticas e apoio de LLMs.    |
| Agente Ontológico          | Associar termos descritivos a conceitos de ontologias de domínio.                          |
| Linker                     | Ligar cada run do arquivo público a um indivíduo da tabela, ou abster-se.                   |
| Auditor de leituras        | Dizer se os FASTQ são leituras brutas ou exportações de leituras mapeadas (níveis R0–R4).  |
| Auditor de consistência    | Comparar os rótulos (UDG, captura, layout) com o que as leituras mostram.                  |
| Módulo de avaliação        | Mensurar a qualidade dos resultados e registrar o desempenho das abordagens experimentais. |

A abordagem busca priorizar transformações determinísticas e utilizar modelos de linguagem em situações que demandam interpretação semântica.

O antigo Agente Curador só executava verificações determinísticas; elas passaram a ser regras (`gaia.rules.row_holds`).

## Princípios de curadoria

O desenvolvimento do GAIA é orientado pelas seguintes diretrizes:

- Preservação dos dados de origem.
- Rastreabilidade das transformações realizadas.
- Não inferência de informações científicas ausentes sem evidências.
- Tratamento explícito de ambiguidades e incertezas.
- Respeito às particularidades dos metadados arqueológicos e paleogenômicos.
- Reprodutibilidade dos procedimentos experimentais.

Essas diretrizes orientam a implementação e a avaliação do sistema.

## Estrutura do repositório

| Diretório         | Descrição                                            |
| ----------------- | ---------------------------------------------------- |
| `src/gaia/`       | Implementação dos agentes e módulos do sistema.      |
| `config/`         | Esquemas, vocabulários e configurações de curadoria. |
| `scripts/`        | Scripts de execução, diagnóstico e experimentação.   |
| `tests/`          | Testes automatizados e dados de referência.          |
| `data/raw/`       | Conjuntos de dados originais.                        |
| `data/processed/` | Dados intermediários e processados.                  |
| `results/`        | Resultados e relatórios experimentais.               |
| `docs/`           | Documentação técnica e registros de desenvolvimento. |
| `cache/`          | Cache local das interações com modelos de linguagem. |

Os conjuntos de dados brutos, resultados gerados, ambientes virtuais e credenciais não são versionados no repositório.

## Tecnologias

| Tecnologia           | Aplicação                                  |
| -------------------- | ------------------------------------------ |
| Python               | Implementação do sistema.                  |
| Pandas               | Manipulação e análise de metadados.        |
| PyYAML               | Configuração de esquemas e vocabulários.   |
| Gemini               | Apoio à interpretação semântica por LLM.   |
| Gemma / Ollama       | Execução local de modelos de linguagem.    |
| Uberon               | Padronização de conceitos anatômicos.      |
| Matplotlib e Seaborn | Visualização dos resultados experimentais. |
| Pytest               | Testes automatizados.                      |

## Instalação

**1. Clone o repositório**

```
git clone https://github.com/ceulazur/GAIA---TCC.git
cd GAIA---TCC
```

**2. Crie um ambiente virtual**

```
python -m venv .venv
```

Ativação no Windows (PowerShell):

```
.\.venv\Scripts\Activate.ps1
```

Ativação no Linux ou macOS:

```
source .venv/bin/activate
```

**3. Instale as dependências**

```
python -m pip install -r requirements.txt
python -m pip install -e .
```

**4. Configure o ambiente**

Crie um arquivo `.env` utilizando o arquivo `.env.example` como referência.

A utilização de modelos de linguagem depende da configuração do provedor escolhido. As funcionalidades determinísticas podem ser utilizadas sem uma chave de API.

## Utilização

### Pipeline completo (metadados e leituras)

```
gaia curate --table pacote.janno --runs pacote.ssf --out resultados/pacote \
    --obo uberon-basic.obo --bwa-index hs37d5.fa --targets 1240k.snp
```

Em uma execução: registros do arquivo público, ligação de runs a indivíduos, curadoria dos metadados, auditoria das leituras (só o início de cada FASTQ) e conferência dos rótulos. Só `--table`, `--runs` (ou `--study`) e `--out` são obrigatórios; o que faltar vira abstenção, não suposição.

| Saída | Conteúdo |
| --- | --- |
| `joint.tsv` | uma linha por indivíduo e run (chave: ID do indivíduo + `run_accession`) |
| `change_log.tsv` | um só registro para as duas linhas: componente, campo, valor antigo, valor novo, evidência, abstenção |
| `review.tsv` | o que precisa de decisão humana |
| `eager_input.tsv` | planilha do nf-core/eager só com runs adequados; os demais, com o motivo, em `eager_excluded.tsv` |
| `report.md`, `summary.json` | resumo e custo (tempo, bytes, tokens) |
| `runs/`, `metadata/` | detalhes de cada etapa |

- `--aggregate-only PRJEB...`: o estudo aparece só como contagem por nível (`aggregate_counts.tsv`), sem nenhuma linha por indivíduo. Se um run do estudo não puder ser ligado a um indivíduo, o relatório pede conferência manual.
- `--llm llamacpp|ollama|gemini`: modelo de linguagem opcional para normalização e ontologia (ver `.env.example`).
- `--ontology-mapper original`: mapeador ontológico do TCC, para comparação.

- `--prior` e `--details`: retoma uma execução em que o arquivo público recusou alguns runs, usando `runs/rawness_calls.tsv` e `runs/details.tsv` da anterior; os runs já decididos não são relidos.

Um exemplo com dois pacotes reais está em `experiments/joint_2026-12/`. Para executar o nf-core/eager depois da guarda, veja `nextflow/README.md`.

### Reconhecimento de esquemas

```
python scripts/inspect_schema.py --input caminho/dados.tsv
```

### Reconhecimento de esquemas com apoio de LLM

```
python scripts/inspect_schema.py --input caminho/dados.tsv --llm gemini
```

Para utilizar um modelo local, substitua `gemini` por `ollama`, com o serviço devidamente configurado.

### Diagnóstico estrutural

```
python scripts/diagnose.py --input caminho/dados.tsv
```

### Testes automatizados

```
python -m pytest -q
```

## Avaliação experimental

A metodologia experimental contempla a análise de metadados reais e experimentos controlados com inconsistências introduzidas artificialmente.

Entre as abordagens investigadas estão:

- Curadoria baseada exclusivamente em regras determinísticas.
- Curadoria baseada em um modelo de linguagem.
- Curadoria por uma arquitetura multiagente híbrida.
- Estudos de ablação dos componentes do sistema.

A avaliação considera indicadores de completude, validade, precisão das correções, cobertura, preservação de informações e rastreabilidade, além de indicadores operacionais relacionados aos princípios FAIR.

### Fontes de dados

- [Allen Ancient DNA Resource (AADR)](https://reich.hms.harvard.edu/allen-ancient-dna-resource-aadr)
- [Poseidon Framework](https://www.poseidon-adna.org/)
- Conjuntos de dados sintéticos para experimentos controlados.

### Recursos semânticos

- [Uberon (Uber-anatomy ontology](https://obophenotype.github.io/uberon/))
- Vocabulários de domínio configurados no GAIA.

## Escopo e limitações

O GAIA concentra-se na curadoria de metadados. Das sequências, lê só uma amostra para identificar como foram processadas; não abrange o processamento genômico (alinhamento completo, genotipagem) ou a validação laboratorial de amostras de DNA antigo.

O sistema não substitui a avaliação de especialistas. Correspondências semânticas ambíguas e inconsistências que dependem de conhecimento científico contextual podem exigir revisão humana.

Os indicadores FAIR utilizados possuem caráter avaliativo e não constituem uma certificação de conformidade integral com os princípios FAIR.

## Contexto acadêmico

Projeto desenvolvido como Trabalho de Conclusão de Curso em Engenharia de Software na Universidade Federal do Ceará (UFC), Campus Quixadá.

**Título:** GAIA: Um Sistema Multiagente Utilizando Princípios FAIR para a Curadoria de Metadados de DNA Antigo.

**Autora:** Jhordanna Gonçalves de Oliveira.

**Orientador:** Paulo Armando.

**Coorientador:** Allysson Allan.

---

Universidade Federal do Ceará · Engenharia de Software · 2026
