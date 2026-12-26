#!/usr/bin/env bash
# Makes FASTQ files whose origin is known, from one BAM that keeps its unaligned reads.
#   kept     every read, in random order: nothing was removed because it did not align, so not an export
#   sorted   aligned reads only, in coordinate order (chromosome 1): export
#   dedup    aligned, MAPQ >= 25, duplicates removed, coordinate order (chromosome 1): export
#   shuffled aligned reads only, in random order: export without the coordinate signature
# usage: derived_fastq.sh <in.bam (indexed)> <name> <out dir> <seed.fraction for the random ones, e.g. 7.02>
set -euo pipefail
bam=$1; name=$2; out=$3; frac=$4
tmp=$(mktemp -d "$out/.tmp_XXXXXX"); trap 'rm -rf "$tmp"' EXIT
fq() { samtools fastq -@ 2 - 2>/dev/null | gzip -1 > "$tmp/$1.gz"; mv "$tmp/$1.gz" "$out/${name}__$1.fastq.gz"; }
samtools view -@ 2 -u -s "$frac" "$bam" > "$tmp/sub.bam"
samtools collate -@ 2 -u -O "$tmp/sub.bam" "$tmp/c1" | fq kept &
samtools view -u -F 4 "$tmp/sub.bam" | samtools collate -@ 2 -u -O - "$tmp/c2" | fq shuffled &
samtools view -@ 2 -u -F 4 "$bam" 1 | fq sorted &
samtools view -@ 2 -u -F 4 -q 25 "$bam" 1 | samtools rmdup -s - - 2>/dev/null | fq dedup &
wait
