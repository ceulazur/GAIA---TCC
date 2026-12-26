/*
 * PRE_EAGER_RAWNESS
 * PLAN (archive records, all runs at once) -> TAG (per input) -> MERGE (rawness_tags.tsv + report) -> GUARD (PASS / STOP on the eager TSV)
 *
 * take:
 *   ch_reads    channel  [ val(meta), [ reads ] ]   meta.id unique; reads = 1-2 FASTQ or 1 BAM
 *   eager_tsv   channel  path                        nf-core/eager 2.x input TSV to guard
 *   prior_calls value    [ path, ... ]               prior rawness calls (any registry format), may be []
 *   bwa_index   value    string                      bwa index prefix or '' (string, never staged)
 */
include { GAIA_RAWNESS_PLAN  } from '../../modules/local/gaia_rawness_plan'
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
    // Runs whose submitted BAM holds only aligned reads are settled here as exports; their calls
    // join the priors, so TAG does not open those files. Everything else is still read.
    ch_plan_calls = channel.empty()
    ch_records    = channel.empty()
    ch_plan       = channel.empty()
    ch_plan_ver   = channel.empty()
    // The command line may hand over the text 'false', which is truthy in Groovy.
    if (params.archive_scout.toString() == 'true') {
        ch_runs = ch_reads
            .flatMap { _meta, reads -> [reads].flatten().collect { f -> f.name.findAll(/(?<![A-Z0-9])[EDS]RR\d{6,}/) } }
            .filter { hits -> hits }
            .map { hits -> hits[-1] }
            .unique()
            .collectFile(name: 'runs.txt', newLine: true, sort: true)
        GAIA_RAWNESS_PLAN(ch_runs, prior_calls)
        ch_plan_calls = GAIA_RAWNESS_PLAN.out.calls
        ch_records    = GAIA_RAWNESS_PLAN.out.records
        ch_plan       = GAIA_RAWNESS_PLAN.out.plan
        ch_plan_ver   = GAIA_RAWNESS_PLAN.out.versions
    }
    ch_priors = prior_calls
        .map { p -> [p] }
        .combine(ch_plan_calls.map { p -> [p] }.ifEmpty([[]]))
        .map { p, extra -> [p, extra].flatten() }
        .first()

    GAIA_RAWNESS_TAG(ch_reads, ch_priors, bwa_index, ch_records.ifEmpty([]).first())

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
        .mix(ch_plan_ver, GAIA_RAWNESS_MERGE.out.versions, GAIA_RAWNESS_GUARD.out.versions)

    emit:
    tags         = GAIA_RAWNESS_MERGE.out.tags          // rawness_tags.tsv
    plan         = ch_plan                              // rawness_plan.tsv (empty without archive_scout)
    details      = GAIA_RAWNESS_TAG.out.details         // [ meta, details.tsv ]
    tag_report   = GAIA_RAWNESS_MERGE.out.report        // rawness_report.md
    guarded_tsv  = GAIA_RAWNESS_GUARD.out.guarded_tsv   // eager_input.guarded.tsv (only on PASS)
    raw_only_tsv = GAIA_RAWNESS_GUARD.out.raw_only_tsv  // rows whose role is 'raw'
    report       = GAIA_RAWNESS_GUARD.out.report        // rawness_guard.md
    json         = GAIA_RAWNESS_GUARD.out.json
    versions     = ch_versions
}
