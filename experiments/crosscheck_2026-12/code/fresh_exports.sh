#!/usr/bin/env bash
# One shuffled export per individual: aligned reads of ten 1.5 Mb regions, in random order, at most 100,000.
# usage: fresh_exports.sh <in.hs37d5.bam (indexed)> <out.fastq.gz>
set -euo pipefail
tmp=$(mktemp -d "$(dirname "$2")/.tmp_XXXXXX"); trap 'rm -rf "$tmp"' EXIT
regions=$(for c in 1 2 3 5 7 9 11 13 16 20; do echo -n "$c:40000000-41500000 "; done)
# shellcheck disable=SC2086
samtools view -u -F 4 "$1" $regions | samtools collate -u -O - "$tmp/c" | samtools fastq - 2>/dev/null > "$tmp/all.fq"
head -n 400000 "$tmp/all.fq" | gzip -1 > "$2"
