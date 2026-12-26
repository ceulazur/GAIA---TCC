/*
 * GAIA_RAWNESS_PLAN
 * Archive Scout + Planner for all runs in one task: looks the runs up in ENA/SRA (batched, cached)
 * and settles as exports those whose submitted BAM holds only aligned reads. No read is opened.
 *
 * Archive records can never settle a run as raw, so every other run goes on to GAIA_RAWNESS_TAG.
 * An archive outage does not fail the task: the affected runs are left to TAG.
 */
process GAIA_RAWNESS_PLAN {
    label 'process_single'

    conda "${moduleDir}/../../environment.yml"

    publishDir "${params.outdir}/pipeline_info", mode: params.publish_dir_mode, pattern: '{rawness_plan,archive_records}.tsv'

    input:
    path(runs)                                       // one run accession per line
    path(prior_calls, stageAs: 'prior_calls/??/*')   // may be empty

    output:
    path "archive_calls.tsv"   , emit: calls         // settled runs only
    path "rawness_plan.tsv"    , emit: plan
    path "archive_records.tsv" , emit: records
    path "versions.yml"        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    def prior_args = [prior_calls].flatten().findAll { v -> v }.collect { p -> "--prior ${p}" }.join(' ')
    def python     = params.python ?: 'python3'
    """
    export PYTHONPATH=${params.gaia_src}:\${PYTHONPATH:-}

    ${python} -m gaia.rawness plan \\
        --runs ${runs} \\
        --max-tier 0 \\
        --settled-only \\
        --out archive_calls.tsv \\
        --plan-out rawness_plan.tsv \\
        --records-out archive_records.tsv \\
        ${prior_args} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(${python} --version 2>&1 | sed 's/^Python //')
        gaia-rawness: \$(${python} -m gaia.rawness --version | sed 's/^gaia-rawness //')
    END_VERSIONS
    """

    stub:
    """
    printf 'run_accession\\tlevel\\ttags\\teager_role\\ttransformer\\tindividual\\tstudy\\tpath\\tmate\\tevidence_source\\tevidence_rank\\tsource_file\\tevidence\\tadvice\\trules_version\\n' > archive_calls.tsv
    printf 'run_accession\\n' | tee rawness_plan.tsv > archive_records.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gaia-rawness: stub
    END_VERSIONS
    """
}
