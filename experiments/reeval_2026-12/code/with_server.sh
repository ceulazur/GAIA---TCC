#!/bin/bash
# usage: with_server.sh <model.gguf> <threads> <slots> <command...>   -- server and client share one network namespace
set -u
# LLAMA_SERVER: llama-server binary (default: on PATH); LOG_DIR: where llama_server.log goes (default: .)
LLAMA_SERVER=${LLAMA_SERVER:-llama-server}
LOG_DIR=${LOG_DIR:-.}
M=$1; T=$2; NP=$3; shift 3
export KMP_AFFINITY=disabled OMP_PROC_BIND=false KMP_WARNINGS=0 NO_PROXY=127.0.0.1,localhost no_proxy=127.0.0.1,localhost
$LLAMA_SERVER -m "$M" --host 127.0.0.1 --port 8089 -t $T -c $((NP*8192)) -np $NP \
   --jinja --seed 42 --temp 0 --reasoning-budget 0 > $LOG_DIR/llama_server.log 2>&1 &
SP=$!
for i in $(seq 1 120); do curl -s -o /dev/null --noproxy '*' http://127.0.0.1:8089/health && break; sleep 2; done
"$@"; RC=$?
kill $SP; wait $SP 2>/dev/null
exit $RC
