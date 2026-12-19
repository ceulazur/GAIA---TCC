/*
 * PRE_EAGER_RAWNESS
 * TAG (per input) -> MERGE (rawness_tags.tsv + report) -> GUARD (PASS / STOP on the eager TSV)
 *
 * take:
 *   ch_reads    channel  [ val(meta), [ reads ] ]   meta.id unique; reads = 1-2 FASTQ or 1 BAM
 *   eager_tsv   channel  path                        nf-core/eager 2.x input TSV to guard
 *   prior_calls value    [ path, ... ]               prior rawness calls (any registry format), may be []
 *   bwa_index   value    string                      bwa index prefix or '' (string, never staged)
 */
include { GAIA_RAWNESS_TAG   } from '../../modules/local/gaia_rawness_tag'
include { GAIA_RAWNESS_MERGE } from '../../modules/local/gaia_rawness_merge'
include { GAIA_RAWNESS_GUARD } from '../../modules/local/gaia_rawness_guard'

workflow PRE_EAGER_RAWNESS {
    take:
    ch_reads
    eager_tsv
    prior_calls
    bwa_index

    main:
    GAIA_RAWNESS_TAG(ch_reads, prior_calls, bwa_index)

    GAIA_RAWNESS_MERGE(
        GAIA_RAWNESS_TAG.out.calls.map { _meta, tsv -> tsv }.collect()
    )

    // The guard reads the merged table: one call per file, plus the prior registry.
    GAIA_RAWNESS_GUARD(
        eager_tsv,
        GAIA_RAWNESS_MERGE.out.tags.collect(),
        prior_calls
    )

    ch_versions = GAIA_RAWNESS_TAG.out.versions.first()
        .mix(GAIA_RAWNESS_MERGE.out.versions, GAIA_RAWNESS_GUARD.out.versions)

    emit:
    tags         = GAIA_RAWNESS_MERGE.out.tags          // rawness_tags.tsv
    details      = GAIA_RAWNESS_TAG.out.details         // [ meta, details.tsv ]
    tag_report   = GAIA_RAWNESS_MERGE.out.report        // rawness_report.md
    guarded_tsv  = GAIA_RAWNESS_GUARD.out.guarded_tsv   // eager_input.guarded.tsv (only on PASS)
    raw_only_tsv = GAIA_RAWNESS_GUARD.out.raw_only_tsv  // rows whose role is 'raw'
    report       = GAIA_RAWNESS_GUARD.out.report        // rawness_guard.md
    json         = GAIA_RAWNESS_GUARD.out.json
    versions     = ch_versions
}
