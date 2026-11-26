<div align="center">

# G A I A

**Curadoria inteligente de metadados de DNA antigo**

![Python](https://img.shields.io/badge/Python-3.12-3776AB?style=flat-square&logo=python&logoColor=white)
![Uberon](https://img.shields.io/badge/Ontologia-Uberon-008C83?style=flat-square)
![FAIR](https://img.shields.io/badge/Research-FAIR-7955B5?style=flat-square)
![Status](https://img.shields.io/badge/Status-Protótipo%20de%20pesquisa-E9A23B?style=flat-square)

</div>

[Arquitetura](docs/arquitetura.md) · [Metodologia](docs/metodologia.md) · [Reprodutibilidade](docs/reprodutibilidade.md) · [Dados](data/README.md) · [Citação](CITATION.cff)

Sistema multiagente híbrido orientado pelos princípios FAIR. Trabalho de Conclusão de Curso em Engenharia de Software, UFC — Campus Quixadá (2026).

## Escopo

O GAIA reconhece atributos de metadados estruturados, identifica inconsistências, normaliza valores e associa descrições anatômicas à Uberon. Preserva informações de origem e registra intervenções e abstenções. Não processa sequências FASTQ, BAM ou VCF, não realiza datação radiocarbônica e não certifica conformidade FAIR. A interface Streamlit é um protótipo, não validado com usuários.

## Instalação

Repositório: https://github.com/ceulazur/GAIA---TCC. Versão consolidada: `v0.1.1-tcc` (commit `6952991852172a5aa192527d289efd07ac59a6a3`). Ambiente utilizado: Windows 10 64 bits, Python 3.12.4, Intel i7-7500U, 7,9 GiB de RAM reportada. Não são requisitos mínimos medidos.

```powershell
git clone https://github.com/ceulazur/GAIA---TCC.git
cd GAIA---TCC
git checkout v0.1.1-tcc
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m pip install -e .
python -m pytest -q
```

No Linux/macOS, ative com `source .venv/bin/activate`. Execute os comandos da raiz do projeto. As dependências declaradas permitem versões diferentes; para reprodução estrita, preserve também o `pip freeze` do ambiente original.

## Teste inicial sem API ou dados externos

```powershell
python scripts/make_demo_data.py
python scripts/make_lama.py --gold data/demo/gold.tsv --out-dir data/demo --seed 42
python scripts/run_experiment.py --condition B0 --input data/demo/lama_medio.tsv --gold data/demo/gold.tsv --errors data/demo/lama_medio_erros.tsv --obo data/demo/demo.obo --split test --license=
```

A demonstração utiliza registros e identificadores ontológicos fictícios. Não use seus resultados como evidência arqueogenômica. O script gera os arquivos localmente, sem Gemini.

## Curadoria de dados próprios

Use um arquivo de metadados com identificador operacional adequado. Consulte `python scripts/curate.py --help` para os parâmetros. Formatos reconhecidos incluem CSV, TSV/JANNO, Excel, JSON e XML estruturados, sujeitos às restrições dos leitores.

```powershell
python scripts/curate.py --input data/demo/clean.tsv --config config/fields_general.yaml --obo data/demo/demo.obo --llm none
```

Para dados reais, substitua os caminhos e utilize a ontologia real. A saída padrão é gravada em `results/curation/`. Examine `output.tsv`, `output.json`, `changes.jsonl`, diagnósticos, mapeamento, sugestões e relatórios FAIR. A ausência de correspondência não implica incorreção do dado original.

## Ontologia real e modelos de linguagem

Crie `data/ontologies/` e obtenha a variante `uberon-basic.obo` da versão 2026-11-05 no [projeto Uberon](https://github.com/obophenotype/uberon). Confira a versão e o SHA-256 antes de substituir o arquivo. Não confunda a ontologia fictícia da demonstração com a real.

Para Gemini, crie `.env` local (não publique a chave):

```dotenv
LLM_BACKEND=gemini
GEMINI_API_KEY=SUBSTITUA_PELA_SUA_CHAVE
GEMINI_MODEL=SUBSTITUA_PELO_MODELO_DISPONIVEL
LLM_MIN_INTERVAL_S=4
LLM_BATCH_SIZE=25
```

O modelo registrado nas execuções do TCC foi `gemini-3.6-flash`; sua disponibilidade pode mudar. Substituir o modelo altera a condição experimental. Execute `curate.py` com `--llm gemini`. A opção `--mapping-llm` habilita separadamente o apoio ao mapeamento. Verifique permissões de envio dos metadados ao serviço externo. Para Ollama, instale e inicie o serviço local, obtenha um modelo e configure `OLLAMA_MODEL`; utilize `--llm ollama`. Essa alternativa não foi a condição principal avaliada.

O cache local fica em `cache/llm/`. Respostas reutilizadas podem afetar latência e reprodução; preserve o cache quando autorizado, sem publicar dados sensíveis. Erros externos não devem ser interpretados como ausência de conhecimento científico.

## Dados e experimentos do TCC

Fontes: [AADR](https://reich.hms.harvard.edu/allen-ancient-dna-resource-aadr), [Poseidon AADR Archive](https://server.poseidon-adna.org/explorer/aadr-archive), [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra) (ERP115266 e ERP135089). Registre versão, procedência e licença de cada fonte. O `.janno` empregado foi `AADR_v66_p1_1240K.janno`.

Para repetir os experimentos originais, são necessários `gold.tsv`, `clean.tsv`, `tissue_map.csv`, `lama_leve.tsv`, `lama_medio.tsv`, `lama_grave.tsv` e os três respectivos arquivos `_erros.tsv`. A publicação desses arquivos reais deve ser confirmada; o código sozinho não garante sua disponibilidade. Não substitua o GOLD original por dados fictícios.

Com o GOLD real em `data/processed/`, regenere os LAMA:

```powershell
python scripts/make_lama.py --gold data/processed/gold.tsv --out-dir data/processed --config config/fields.yaml --seed 42
```

A reconstrução do GOLD requer o `.janno` original, o mapeamento anatômico de referência e a compatibilização dos nomes das colunas utilizada na preparação original. Consulte `python scripts/build_gold.py --help`. O tamanho utilizado foi 50 registros (`--n 50`), não o padrão 400. Não se presume reconstrução idêntica sem esses artefatos.

```powershell
python scripts/run_experiment.py --condition B0 --input data/processed/lama_medio.tsv --gold data/processed/gold.tsv --errors data/processed/lama_medio_erros.tsv --obo data/ontologies/uberon-basic.obo --config config/fields.yaml --split test --license= --tag reproducao
python scripts/run_experiment.py --condition B2 --input data/processed/lama_medio.tsv --gold data/processed/gold.tsv --errors data/processed/lama_medio_erros.tsv --obo data/ontologies/uberon-basic.obo --config config/fields.yaml --split test --llm gemini --license= --tag reproducao
python scripts/run_experiment.py --condition B2 --input data/processed/clean.tsv --gold data/processed/gold.tsv --obo data/ontologies/uberon-basic.obo --config config/fields.yaml --split test --llm gemini --license= --tag preservacao
```

B0 usa regras e desativa o Curador; B2 usa a arquitetura híbrida. A comparação não isola exclusivamente o efeito do LLM. A licença vazia evita atribuição não verificada de CC0. B1 e A1–A3 existem como condições configuráveis, mas não constituem resultados principais comprovados. Os três níveis LAMA foram gerados; a comparação principal utilizou o médio. Resultados em `experimentos/`, com métricas por célula, relatório, intervenções e parâmetros de execução.

## Organização interna

| Caminho | Função |
|---|---|
| `src/gaia/agents.py` | Curador, Normalizador, Ontológico, contexto e intervenções |
| `src/gaia/pipeline.py` | Coordenação e condições experimentais |
| `src/gaia/schema.py`, `mapping.py` | Esquema operacional e reconhecimento de atributos |
| `src/gaia/ontology.py`, `llm.py` | Consulta local e integração com modelos |
| `src/gaia/rules.py`, `diagnostics.py` | Regras e diagnóstico |
| `src/gaia/review.py`, `report.py`, `fair.py` | Revisão, registros e evidências FAIR |
| `src/gaia/gold.py`, `perturb.py`, `metrics.py` | Preparação e avaliação experimental |
| `config/`, `schemas/` | Configurações e esquemas de referência |
| `scripts/`, `tests/` | Execução e testes automatizados |
| `data/`, `results/`, `experimentos/`, `cache/` | Artefatos locais e experimentais |

## Interface experimental

Se `app.py` estiver presente na versão utilizada, execute `python -m streamlit run app.py`. A CLI é a referência de execução para a avaliação. A interface é um protótipo implementado e não possui estudo de usabilidade concluído.

## Citação e limitações

Jhordanna Gonçalves de Oliveira. *GAIA: Um Sistema Multiagente Utilizando Princípios FAIR para a Curadoria de Metadados de DNA Antigo*. UFC, 2026. Código: https://github.com/ceulazur/GAIA---TCC/tree/v0.1.1-tcc.

A avaliação é preliminar. O GOLD não possui validação especializada independente integral; houve inspeção do conjunto de teste durante o refinamento. Algumas execuções antecederam a tag consolidada. A validade de um ID Uberon não garante equivalência semântica. Não publique credenciais, arquivos sem permissão de redistribuição ou caches indiscriminadamente. Consulte a licença do código e as licenças de cada fonte antes de reutilizar ou redistribuir.


## Contexto acadêmico

Projeto desenvolvido como Trabalho de Conclusão de Curso em Engenharia de Software na Universidade Federal do Ceará (UFC), Campus Quixadá.

**Título:** GAIA: Um Sistema Multiagente Utilizando Princípios FAIR para a Curadoria de Metadados de DNA Antigo.

**Autora:** Jhordanna Gonçalves de Oliveira.

**Orientador:** Paulo Armando.

**Coorientador:** Allysson Allan.

---

Universidade Federal do Ceará · Engenharia de Software · 2026
