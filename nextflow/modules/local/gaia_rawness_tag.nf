/*
 * GAIA_RAWNESS_TAG
 * Tags one sequencing input (1-2 FASTQ files, or a BAM) with its rawness level (R0-R4),
 * controlled tags and nf-core/eager role, using `python -m gaia.rawness tag`.
 *
 * Only the head of each file is read (--max-reads, default 20000) unless params.full_scan is set.
 * Reads are staged as
 * symlinks (Nextflow default). Do NOT set `stageInMode 'copy'`: raw FASTQ can be 20+ GB.
 * Prior calls with evidence_rank >= 3 are reused without opening the file at all.
 */
process GAIA_RAWNESS_TAG {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/../../environment.yml"

    input:
    tuple val(meta), path(reads)
    path(prior_calls, stageAs: 'prior_calls/??/*')   // list of prior-call tables, may be empty
    // The bwa index is passed as a plain string path on purpose: an index is 5+ files and can
    // be several GB (hs37d5 ~ 5 GB), so it must not be staged/copied into every task. The
    // prefix must therefore be readable from the compute node (shared filesystem).
    val(bwa_index)
    path(archive_records, stageAs: 'archive/*')       // archive_records.tsv from GAIA_RAWNESS_PLAN, or []

    output:
    tuple val(meta), path("${meta.id}.rawness.tsv")         , emit: calls
    tuple val(meta), path("${meta.id}.rawness_details.tsv") , emit: details
    path "versions.yml"                                     , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    def prefix     = meta.id
    def priors     = [prior_calls].flatten().findAll { v -> v }
    def prior_args = priors.collect { p -> "--prior ${p}" }.join(' ')
    def bwa_arg    = bwa_index ? "--bwa-index ${bwa_index}" : ''
    def tier0_arg  = archive_records ? "--tier0 ${archive_records}" : ''
    def ind_arg    = meta.individual ? "--individual '${meta.individual}'" : ''
    def study_arg  = meta.study ? "--study '${meta.study}'" : ''
    def python     = params.python ?: 'python3'
    """
    export PYTHONPATH=${params.gaia_src}:\${PYTHONPATH:-}

    ${python} -m gaia.rawness tag \\
        ${reads} \\
        --out ${prefix}.rawness.tsv \\
        --details ${prefix}.rawness_details.tsv \\
        ${prior_args} \\
        ${bwa_arg} \\
        ${tier0_arg} \\
        ${ind_arg} \\
        ${study_arg} \\
        --threads ${task.cpus} \\
        ${args}

    # The details table is only written when at least one file was actually read
    # (all calls may come from the prior registry).
    [ -f ${prefix}.rawness_details.tsv ] || : > ${prefix}.rawness_details.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(${python} --version 2>&1 | sed 's/^Python //')
        gaia-rawness: \$(${python} -m gaia.rawness --version | sed 's/^gaia-rawness //')
        bwa: \$(command -v bwa >/dev/null && ( (bwa 2>&1 || true) | sed -n 's/^Version: //p') || echo NA)
        samtools: \$(command -v samtools >/dev/null && (samtools --version | sed -n '1s/^samtools //p') || echo NA)
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    """
    printf 'run_accession\\tlevel\\ttags\\teager_role\\ttransformer\\tindividual\\tstudy\\tpath\\tmate\\tevidence_source\\tevidence_rank\\tsource_file\\tevidence\\tadvice\\trules_version\\n' > ${prefix}.rawness.tsv
    : > ${prefix}.rawness_details.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gaia-rawness: stub
    END_VERSIONS
    """
}
