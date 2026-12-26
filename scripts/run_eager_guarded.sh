#!/usr/bin/env bash
# Run nf-core/eager only after the GAIA pre-eager rawness guard has passed.
#
# Usage:
#   scripts/run_eager_guarded.sh [GUARD OPTIONS] -- [nf-core/eager OPTIONS]
#
#   GUARD OPTIONS   passed verbatim to `nextflow run nextflow/main.nf` (the GAIA guard), e.g.
#                   --input eager_input.tsv | --fastq_glob 'raw/**/*.fastq.gz'
#                   --prior calls1.tsv,calls2.tsv --prior_dups dups.tsv --bwa_index /ref/hs37d5.fa
#                   --outdir guard_results --allow_exports --strict -profile standard -w work_guard
#   eager OPTIONS   passed verbatim to `nextflow run nf-core/eager` (after `--`), e.g.
#                   -profile docker --fasta /ref/hs37d5.fa --outdir eager_results
#
# Environment:
#   EAGER_REVISION  nf-core/eager revision (default 2.5.3)
#   EAGER_NXF_VER   Nextflow version for eager only (default 22.10.6). eager 2.x is written in DSL1,
#                   which newer Nextflow versions cannot run; the guard keeps the current version.
#   EAGER_JAVA_HOME Java for that version (it needs Java 11 to 18; default: the current Java)
#   NEXTFLOW_CMD    nextflow executable (default: nextflow on PATH; NXF_BIN is reserved by Nextflow)
#   EAGER_DRY_RUN=1 run the guard, then only print the eager command
#
# Exit status: 0 = guard PASS and eager finished; 2 = guard STOP (eager not started);
#              other = guard/eager failure.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
NEXTFLOW_CMD="${NEXTFLOW_CMD:-nextflow}"
EAGER_REVISION="${EAGER_REVISION:-2.5.3}"
EAGER_NXF_VER="${EAGER_NXF_VER:-22.10.6}"

guard_args=()
eager_args=()
outdir="gaia_rawness_results"
seen_sep=0
while [ $# -gt 0 ]; do
    if [ "${seen_sep}" -eq 0 ]; then
        case "$1" in
            --) seen_sep=1 ;;
            --outdir) outdir="$2"; guard_args+=("$1" "$2"); shift ;;
            --outdir=*) outdir="${1#--outdir=}"; guard_args+=("$1") ;;
            -h|--help) sed -n '2,22p' "${BASH_SOURCE[0]}"; exit 0 ;;
            *) guard_args+=("$1") ;;
        esac
    else
        eager_args+=("$1")
    fi
    shift
done

if [ "${#guard_args[@]}" -eq 0 ]; then
    echo "error: no guard options given (need --input or --fastq_glob); see --help" >&2
    exit 64
fi
has_outdir=0
for a in "${guard_args[@]}"; do
    case "$a" in --outdir|--outdir=*) has_outdir=1 ;; esac
done
[ "${has_outdir}" -eq 1 ] || guard_args+=(--outdir "${outdir}")

guarded_tsv="${outdir%/}/eager_input.guarded.tsv"
report="${outdir%/}/rawness_guard/rawness_guard.md"
# A report older than this marker comes from an earlier run (STOP detection only; on PASS the
# nextflow exit code is authoritative, and -resume may legitimately keep older published files).
marker="$(mktemp "${TMPDIR:-/tmp}/gaia_guard_start.XXXXXX")"
trap 'rm -f "${marker}"' EXIT

echo "[run_eager_guarded] step 1/2: GAIA rawness guard" >&2
set +e
"${NEXTFLOW_CMD}" run "${REPO_DIR}/nextflow/main.nf" "${guard_args[@]}"
rc=$?
set -e

if [ "${rc}" -ne 0 ] || [ ! -s "${guarded_tsv}" ]; then
    echo >&2
    echo "[run_eager_guarded] GUARD DID NOT PASS (nextflow exit ${rc}); nf-core/eager was NOT started." >&2
    if [ -f "${report}" ] && [ "${report}" -nt "${marker}" ]; then
        echo "[run_eager_guarded] report: ${report}" >&2
        exit 2
    fi
    echo "[run_eager_guarded] no guard report found (pipeline error); see .nextflow.log" >&2
    exit "$(( rc == 0 ? 1 : rc ))"
fi

echo "[run_eager_guarded] guard PASS -> ${guarded_tsv}" >&2
eager_env=(env "NXF_VER=${EAGER_NXF_VER}")
if [ -n "${EAGER_JAVA_HOME:-}" ]; then
    eager_env+=("JAVA_HOME=${EAGER_JAVA_HOME}" "NXF_JAVA_HOME=${EAGER_JAVA_HOME}")
fi
eager_cmd=("${eager_env[@]}" "${NEXTFLOW_CMD}" run nf-core/eager -r "${EAGER_REVISION}" --input "${guarded_tsv}" "${eager_args[@]}")
echo "[run_eager_guarded] step 2/2: ${eager_cmd[*]}" >&2
if [ "${EAGER_DRY_RUN:-0}" = "1" ]; then
    echo "[run_eager_guarded] EAGER_DRY_RUN=1: not launching nf-core/eager" >&2
    exit 0
fi
rm -f "${marker}"; trap - EXIT
exec "${eager_cmd[@]}"
