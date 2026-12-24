#!/usr/bin/env bash
# One package through the whole pipeline with a local model.
#   LLAMA_SERVER=llama-server MODEL=Qwen3.5-4B-Q8_0.gguf OBO=uberon-basic.obo BWA=hs37d5.fa SNP=1240k.snp \
#       ./run.sh table.janno runs.ssf out_dir [more gaia options]
set -euo pipefail
table=$1 runs=$2 out=$3; shift 3
export LLAMACPP_HOST=http://127.0.0.1:8097 LLAMACPP_MODEL=${MODEL_TAG:-qwen3.5-4b-q8_0} LLM_BATCH_SIZE=10
"${LLAMA_SERVER:-llama-server}" -m "$MODEL" --host 127.0.0.1 --port 8097 -t 48 -c 16384 -np 2 --jinja \
    --seed 42 --temp 0 --reasoning-budget 0 > "${LOG:-/dev/null}" 2>&1 &
server=$!; trap 'kill $server' EXIT
for _ in $(seq 60); do curl -sf -o /dev/null "$LLAMACPP_HOST/health" && break; sleep 1; done
gaia curate --table "$table" --runs "$runs" --out "$out" --obo "$OBO" --llm llamacpp \
    --bwa-index "$BWA" --targets "$SNP" --threads 16 --parallel 3 "$@"
