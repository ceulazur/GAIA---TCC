# Guia operacional — avaliação final do GAIA

## 1. Preparação e preservação (obrigatório)

Execute no PowerShell, na raiz do projeto, com o ambiente virtual existente ativo. Não atualize dependências nem regenere GOLD/LAMA antes de registrar o ambiente. Cada bloco pressupõe a mesma sessão. Se um comando falhar, preserve o log e interrompa a etapa; não sobrescreva resultados anteriores.

```powershell
$rodada = Get-Date -Format yyyyMMdd-HHmmss
$ev = "evidencias/$rodada"
New-Item -ItemType Directory -Force $ev | Out-Null
 git status --short | Tee-Object "$ev/git-status.txt"
 git rev-parse HEAD | Tee-Object "$ev/commit.txt"
 git describe --tags --always | Tee-Object "$ev/tag.txt"
 python --version 2>&1 | Tee-Object "$ev/python.txt"
 python -m pip freeze --exclude gaia | Set-Content -Encoding utf8 requirements-lock.txt
 Copy-Item requirements-lock.txt "$ev/requirements-lock.txt"
 python -m pip check 2>&1 | Tee-Object "$ev/pip-check.txt"
 Get-FileHash data/processed/gold.tsv,data/processed/clean.tsv,data/processed/lama_*.tsv,data/processed/tissue_map.csv,data/ontologies/uberon-basic.obo,config/fields.yaml,config/fields_general.yaml,config/vocabulary.yaml | Export-Csv "$ev/hashes.csv" -NoTypeInformation
```

Confira se a árvore de código está limpa; mudanças de documentação podem ser registradas separadamente. Se houver mudanças de código, preserve o diff revisado sem segredos e identifique a versão antes de prosseguir. Guarde o ZIP antigo fora do repositório. Não inclua .env ou chaves nos logs. O lock é gerado localmente, não fornecido pronto.

## 2. Testes automatizados (obrigatório)

```powershell
python -m pytest -v --junitxml="$ev/pytest.xml" 2>&1 | Tee-Object "$ev/pytest.txt"
$LASTEXITCODE
```

Esperado: execução concluída sem falhas; a contagem anterior foi 217, mas registre a contagem real. Envie XML e TXT. Falhas devem ser investigadas antes de comparar condições.

## 3. Baseline determinística (obrigatório)

```powershell
foreach ($nivel in @("leve","medio","grave")) {
  python scripts/run_experiment.py --condition B0 --input "data/processed/lama_$nivel.tsv" --gold data/processed/gold.tsv --errors "data/processed/lama_${nivel}_erros.tsv" --obo data/ontologies/uberon-basic.obo --config config/fields.yaml --split test --license= --out "experimentos/${rodada}_B0_$nivel" 2>&1 | Tee-Object "$ev/B0_$nivel.txt"
  if ($LASTEXITCODE -ne 0) { break }
}
```

Não depende de Gemini. Verifique 34 registros por condição e compare B0 médio com o histórico. A licença vazia significa não declarada, não ausência comprovada de licença.

## 4. Verificação do Gemini (obrigatório antes de B2)

No AI Studio, consulte os limites do modelo e projeto, consumo e janela de renovação. Registre modelo, data, fuso, limites e capturas sem chave ou identificadores privados. Não execute outras aplicações simultaneamente. Mantenha modelo e parâmetros constantes; se mudar modelo, identifique uma condição diferente. Se houver 429 persistente, interrompa e aguarde a janela informada pelo serviço; aumentar o intervalo não resolve cota diária. Não crie chaves para contornar cotas.

```powershell
python -c "from dotenv import load_dotenv; from gaia.llm import LLM; import tempfile; load_dotenv(); l=LLM(backend='gemini',cache_dir=tempfile.mkdtemp(prefix='gaia-check-')); print('Modelo:',l.model); print(l.complete_json('Translate dente molar into English. Return JSON with normalized key.')); print(l.stats)" 2>&1 | Tee-Object "$ev/api-check.txt"
```

O teste usa cache temporário e deve registrar resposta JSON e chamada externa. Uma consulta bem-sucedida não garante disponibilidade futura. O check_llm.py original pode reutilizar cache, por isso não é suficiente sozinho.

## 5. Cache isolado e execução híbrida (obrigatório)

O executor usa cache/llm fixo. A função abaixo move temporariamente o cache original, cria um cache vazio para cada condição e restaura o original mesmo se houver erro. Não rode em paralelo nem com Streamlit aberto. Se a sessão for encerrada abruptamente, restaure manualmente o diretório cache/llm_original_<id> após guardar o cache novo. Não apague nada. Cada nome deve ser único.

```powershell
function Run-Gaia($cond,$nivel) {
  $nome = "${rodada}_${cond}_${nivel}"
  $orig = "cache/llm_original_$nome"
  $dest = "cache/rodadas/$nome"
  if ((Test-Path $orig) -or (Test-Path $dest) -or (Test-Path "experimentos/$nome")) { throw "Nome ja usado" }
  New-Item -ItemType Directory -Force cache/rodadas | Out-Null
  if (Test-Path cache/llm) { Move-Item cache/llm $orig -ErrorAction Stop }
  try {
    $argsRun = @('--condition',$cond,'--gold','data/processed/gold.tsv','--obo','data/ontologies/uberon-basic.obo','--config','config/fields.yaml','--split','test','--llm','gemini','--license=','--out',"experimentos/$nome")
    if ($nivel -eq 'clean') { $argsRun += @('--input','data/processed/clean.tsv') }
    else { $argsRun += @('--input',"data/processed/lama_$nivel.tsv",'--errors',"data/processed/lama_${nivel}_erros.tsv") }
    $tempo = Measure-Command { python scripts/run_experiment.py @argsRun 2>&1 | Tee-Object "$ev/$nome.txt" | Out-Host; $script:gaiaExit = $LASTEXITCODE }
    $tempo.TotalSeconds | Set-Content "$ev/${nome}_wall_seconds.txt"
    if ($script:gaiaExit -ne 0) { throw "Falha no executor" }
  } finally {
    if (Test-Path cache/llm) { Move-Item cache/llm $dest -ErrorAction Stop }
    if (Test-Path $orig) { Move-Item $orig cache/llm -ErrorAction Stop }
  }
}
Run-Gaia B2 medio
```

Abra a pasta experimentos/<rodada>_B2_medio e examine os metadados e llm_stats. Se failed_calls, parse_failures ou HTTP 429 aparecerem, preserve a rodada e classifique-a como execução com falhas; não declare disponibilidade plena. Uma rodada sem falhas lógicas pode ainda ter tentativas HTTP malsucedidas recuperadas. Cache hits internos da própria execução são aceitáveis e devem ser registrados. Se a versão local não contabilizar falhas, não presuma zero. Registre ausência de evidência.

Somente após verificar o resultado, execute separadamente:

```powershell
Run-Gaia B2 leve
Run-Gaia B2 grave
Run-Gaia B2 clean
```

Inspecione cada rodada antes da próxima. Se houver indisponibilidade, pare a sequência. Uma nova tentativa usa novo identificador de rodada e mantém todas as anteriores. Não escolha pelo F1. O critério de comparação principal é a primeira rodada completa sem falhas lógicas registradas, com todas as condições previstas; se não houver, relate a avaliação parcial. Não confunda tempo total com tempo de inferência.

## 6. Ablações e LLM único (complementar)

Com as mesmas entradas, modelo e política de cache, execute individualmente:

```powershell
Run-Gaia A2 medio
Run-Gaia A3 medio
Run-Gaia A1 medio
Run-Gaia B1 medio
```

A2/A3 investigam contribuição do LLM por agente; A1 investiga Curador; B1 é uma estratégia separada. Não use mock como evidência de desempenho real. Se a cota não permitir, priorize B2 e CLEAN e declare condições não executadas. Não ajuste regras após observar o teste.

## 7. Reconhecimento estrutural (obrigatório recuperar evidência anterior)

```powershell
python scripts/evaluate_mapping.py --expected tests/fixtures/expected_mapping.json --rules data/processed/mapping_custom_rules.json --gemma data/processed/mapping_custom_gemma_v2.json --gemini data/processed/mapping_custom_gemini_v2.json --out "results/schema_mapping/comparison_$rodada" 2>&1 | Tee-Object "$ev/mapping.txt"
```

Esse comando reavalia previsões salvas, não chama modelos. Os três JSONs estão no backup anterior. Envie a pasta de comparação, gabarito e previsões. Para novas previsões, recupere o CSV original de oito colunas e confira o gabarito antes de executar inspect_schema.py --input <CSV> --out <JSON> com e sem --llm gemini; não invente o arquivo original. REVIEW_REQUIRED não significa aplicação automática.

## 8. Demonstrações funcionais (prioridade alta)

```powershell
python scripts/curate.py --input data/raw/aadr/AADR_v66_p1_1240K.janno --config config/fields_general.yaml --obo data/ontologies/uberon-basic.obo --llm none 2>&1 | Tee-Object "$ev/aadr.txt"
foreach ($id in @('ERP115266','ERP135089')) {
  python scripts/curate.py --input "data/raw/ncbi/$id.csv" --config config/fields_general.yaml --obo data/ontologies/uberon-basic.obo --llm none 2>&1 | Tee-Object "$ev/$id.txt"
}
python scripts/curate.py --input data/demo/hybrid_test.csv --config config/fields_general.yaml --obo data/ontologies/uberon-basic.obo --llm none 2>&1 | Tee-Object "$ev/hybrid.txt"
```

Confira caminhos locais. AADR completo pode demorar; NCBI tem unidades de registro distintas. Sem gabarito independente, não calcule acurácia a partir de diagnósticos. Envie as pastas novas indicadas pelo terminal em results/curation. Opcionalmente repita a demonstração híbrida com --llm gemini, registrando cache e falhas; não misture com a comparação controlada.

## 9. Interface e visualizações (complementar)

```powershell
python -m streamlit run app.py
```

Teste upload, mapeamento, diagnóstico, curadoria, revisão e exportação com a demonstração. Registre passos, resultado esperado/observado, capturas sem segredos e eventuais falhas. Não apresente como estudo de usabilidade. Encerre com Ctrl+C.

```powershell
python scripts/summarize.py
Copy-Item experimentos/resumo.csv "$ev/resumo.csv"
```

O resumo inclui rodadas anteriores; não agregue indiscriminadamente. Os gráficos estruturais são produzidos por inspect_schema.py e evaluate_mapping.py. Os gráficos de curadoria serão gerados após receber os relatórios, usando Seaborn e seleção explícita de rodadas. Não há ainda um plot_experiments.py definitivo.

## 10. Entrega das evidências para o TCC

Envie primeiro evidencias/<rodada> (logs, hashes, XML, ambiente) e as pastas experimentos/<rodada>_* completas. Preserve metrics.json, metadados, saída tabular, changes.jsonl e relatórios FAIR, independentemente do nome exato na versão local. Inclua data/processed (GOLD, CLEAN, LAMA, logs, tissue_map, gold_report), config, gabarito estrutural, results/schema_mapping e novas pastas results/curation. Cache pode conter dados e respostas: revise antes de compartilhar; não publique automaticamente. Ontologia e dados brutos podem ser referenciados por versão e hash se não puderem ser redistribuídos.

```powershell
$itens = @($ev,'data/processed','config','tests/fixtures','results/schema_mapping','results/curation')
$itens += @(Get-ChildItem experimentos -Directory | Where-Object Name -Like "$rodada*" | ForEach-Object FullName)
$itens = @($itens | Where-Object { Test-Path $_ })
Compress-Archive -Path $itens -DestinationPath "$env:USERPROFILE/GAIA-evidencias-$rodada.zip"
```

Revise os arquivos antes de compactar; retire dados restritos ou segredos. Não inclua .env, .venv, credenciais ou cache indiscriminadamente. Envie também os ZIPs de rodadas anteriores se ainda não enviados. Informe quais comandos falharam, quais foram omitidos e por quê. O pacote não é destinado automaticamente ao GitHub.

## 11. Uso na redação

Testes: contagem real e falhas. Severidade: comparação B0/B2 por nível. Ablações: contribuição descritiva dos mecanismos. CLEAN: preservação e cobertura. Estrutura: concordância de propostas e revisão. API: sucesso, falhas, cache e tempos. FAIR: indicadores operacionais. Demonstrações: aplicabilidade sem alegar acurácia. Gráficos: barras, heatmaps, linhas por severidade e intervenções empilhadas, com denominadores e identificação das rodadas. Não selecionar melhores resultados nem afirmar generalização a partir de 34 registros.
