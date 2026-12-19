/*
 * GAIA_RAWNESS_GUARD
 * Checks an nf-core/eager 2.x input TSV against the rawness calls (`python -m gaia.rawness guard`).
 *
 *   exit 0 (PASS) -> emits eager_input.guarded.tsv (= the input TSV, unchanged) + reports
 *   exit 2 (STOP) -> prints rawness_guard.md to stderr and FAILS the task; the pipeline terminates
 *                    (errorStrategy 'terminate', never retried: the verdict is deterministic).
 *
 * Failed tasks are not published by `publishDir`, so on STOP the reports are also copied to
 * `task.ext.stop_report_dir` (set in nextflow.config to <outdir>/rawness_guard) when it is a
 * local path, so the user and scripts/run_eager_guarded.sh can read them; a stale
 * <outdir>/eager_input.guarded.tsv from an earlier PASS is removed at the same time.
 */
process GAIA_RAWNESS_GUARD {
    tag "${eager_tsv.name}"
    label 'process_single'
    errorStrategy 'terminate'
    maxRetries 0

    conda "${moduleDir}/../../environment.yml"

    publishDir "${params.outdir}/rawness_guard", mode: params.publish_dir_mode, pattern: 'rawness_guard/*', saveAs: { fn -> file(fn).name }
    publishDir "${params.outdir}", mode: params.publish_dir_mode, pattern: 'eager_input.*.tsv'

    input:
    path(eager_tsv)
    path(calls, stageAs: 'calls/??/*')               // collected rawness call tables
    path(prior_calls, stageAs: 'prior_calls/??/*')   // list of prior-call tables, may be empty

    output:
    path "eager_input.guarded.tsv"            , emit: guarded_tsv
    path "eager_input.raw_only.tsv"           , emit: raw_only_tsv
    path "rawness_guard/rawness_guard.md"     , emit: report
    path "rawness_guard/rawness_guard.json"   , emit: json
    path "rawness_guard/*.tsv"                , emit: tables
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    def call_args  = [calls].flatten().findAll { v -> v }.collect { c -> "--calls ${c}" }.join(' ')
    def prior_args = [prior_calls].flatten().findAll { v -> v }.collect { p -> "--prior ${p}" }.join(' ')
    def stop_dir   = task.ext.stop_report_dir ?: ''
    def python     = params.python ?: 'python3'
    """
    export PYTHONPATH=${params.gaia_src}:\${PYTHONPATH:-}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(${python} --version 2>&1 | sed 's/^Python //')
        gaia-rawness: \$(${python} -m gaia.rawness --version | sed 's/^gaia-rawness //')
    END_VERSIONS

    rc=0
    ${python} -m gaia.rawness guard \\
        --eager-tsv ${eager_tsv} \\
        ${call_args} \\
        ${prior_args} \\
        --outdir rawness_guard \\
        --clean-tsv eager_input.raw_only.tsv \\
        ${args} || rc=\$?

    if [ "\$rc" -eq 0 ]; then
        # PASS: hand the input TSV to nf-core/eager unchanged.
        cp ${eager_tsv} eager_input.guarded.tsv
        echo "[GAIA_RAWNESS_GUARD] PASS" >&2
        exit 0
    fi

    if [ "\$rc" -eq 2 ] && [ -n "${stop_dir}" ]; then
        mkdir -p "${stop_dir}" && cp rawness_guard/* "${stop_dir}/" || true
        # Never leave a guarded TSV from an earlier PASS next to this STOP report.
        rm -f "${stop_dir}/../eager_input.guarded.tsv" || true
    fi
    {
        echo
        echo "==================== GAIA RAWNESS GUARD: STOP (exit \$rc) ===================="
        [ -f rawness_guard/rawness_guard.md ] && cat rawness_guard/rawness_guard.md
        echo
        [ -n "${stop_dir}" ] && echo "Report: ${stop_dir}/rawness_guard.md"
        echo "nf-core/eager must NOT be run on ${eager_tsv} as is."
        echo "================================================================================"
    } >&2
    exit \$rc
    """

    stub:
    """
    mkdir -p rawness_guard
    cp ${eager_tsv} eager_input.guarded.tsv
    cp ${eager_tsv} eager_input.raw_only.tsv
    printf '# GAIA rawness guard (pre-eager)\\n\\n**Result: PASS** (stub)\\n' > rawness_guard/rawness_guard.md
    printf '{"passed": true, "stub": true, "issues": [], "inputs": []}\\n' > rawness_guard/rawness_guard.json
    printf 'code\\tseverity\\tsample\\tmessage\\tinputs\\n' > rawness_guard/rawness_guard_issues.tsv
    printf 'row\\tsample\\tlibrary\\tkind\\trun_accession\\tlevel\\trole\\ttags\\tevidence_source\\tfiles\\n' > rawness_guard/rawness_guard_inputs.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gaia-rawness: stub
    END_VERSIONS
    """
}
