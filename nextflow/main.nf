#!/usr/bin/env nextflow
/*
 * GAIA pre-eager rawness guard
 * ----------------------------
 * Tags every sequencing input with its rawness level (R0-R4) and nf-core/eager role
 * (raw | export | blocked | undetermined) using the stdlib-only `gaia.rawness` package, then
 * checks the nf-core/eager input TSV and STOPS (non-zero exit) when it would merge mapped
 * exports with raw reads in one Sample_Name (rule G1) or hits any other ERROR rule.
 *
 * Input (one of):
 *   --input eager_input.tsv          nf-core/eager 2.x TSV (detected by its Sample_Name header)
 *   --input 'raw/**' or --fastq_glob 'raw/**\/*.fastq.gz'
 *                                    FASTQ files named <individual>__<RUN>[_1|_2].fastq.gz; a draft
 *                                    eager TSV is generated (<outdir>/eager_input.draft.tsv) and guarded
 *
 * On PASS: <outdir>/eager_input.guarded.tsv is ready for `nextflow run nf-core/eager --input ...`.
 */

include { PRE_EAGER_RAWNESS } from './subworkflows/local/pre_eager_rawness'

// ---------------------------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------------------------

def isNA(v) {
    return v == null || v.toString().trim() in ['', 'NA', 'na', 'null', 'None']
}

def runAccession(String name) {
    def hits = name.findAll(/(?<![A-Z0-9])([EDS]RR\d{6,})/) { _all, run -> run }
    return hits ? hits[-1] : ''
}

def fastqStem(String name) {
    return name.replaceFirst(/(_[12])?\.(fastq|fq)(\.gz)?$/, '')
}

// Study accession from the parent directory (raw/PRJEB9733/...), as gaia.rawness does for
// unstaged paths; inside a task the file is a symlink in the work dir, so pass it explicitly.
def studyFromPath(f) {
    def parent = f.parent?.name ?: ''
    return parent ==~ /^(PRJ|ERP|SRP).*/ ? parent : ''
}

def safeId(String s) {
    return s.replaceAll(/[^A-Za-z0-9._-]+/, '_')
}

def isEagerTsv(String path) {
    def f = file(path)
    if (f instanceof List || !f.exists() || f.isDirectory()) {
        return false
    }
    // A single sequence file (possibly compressed) is a FASTQ input, never an eager TSV.
    if (f.name ==~ /.*\.(gz|bz2|xz|zst|bam|cram|sam|fastq|fq)$/) {
        return false
    }
    def first = ''
    try {
        first = f.withReader { r -> r.readLine() } ?: ''
    }
    catch (Exception e) {
        log.warn "[gaia-rawness] could not read ${path} as text (${e.message}); treating it as FASTQ input"
        return false
    }
    return first.split('\t').collect { c -> c.trim() }.contains('Sample_Name')
}

def eagerRowsToReads(String tsv) {
    def rows = file(tsv).splitCsv(header: true, sep: '\t')
    if (!rows) {
        error "eager TSV ${tsv} has no rows"
    }
    def missing = ['Sample_Name', 'Library_ID', 'R1', 'BAM'].findAll { c -> !rows[0].containsKey(c) }
    if (missing) {
        error "eager TSV ${tsv} lacks required columns: ${missing}"
    }
    def seen = [:]
    def items = []
    rows.eachWithIndex { r, i ->
        def reads = []
        if (!isNA(r.BAM)) {
            reads = [file(r.BAM.trim(), checkIfExists: true)]
        }
        else {
            reads = [r.R1, r.R2].findAll { x -> !isNA(x) }.collect { x -> file(x.trim(), checkIfExists: true) }
        }
        if (!reads) {
            error "eager TSV ${tsv} row ${i + 2}: no R1/R2/BAM"
        }
        def lane = isNA(r.Lane) ? '1' : r.Lane.trim()
        def id = safeId("${r.Sample_Name}__${r.Library_ID}_L${lane}")
        seen[id] = (seen[id] ?: 0) + 1
        if (seen[id] > 1) {
            id = "${id}_row${i + 2}"
        }
        def meta = [
            id        : id,
            sample    : r.Sample_Name,
            library   : r.Library_ID,
            individual: '',
            study     : studyFromPath(reads[0]),
            single_end: reads.size() == 1,
        ]
        items << [meta, reads]
    }
    return items
}

def draftEagerRow(meta, files) {
    def udg = params.udg in ['none', 'half', 'full'] ? params.udg : 'none'
    def r1 = files[0].toAbsolutePath().toString()
    def r2 = files.size() > 1 ? files[1].toAbsolutePath().toString() : 'NA'
    return [
        meta.sample, meta.library, '1', params.colour_chemistry.toString(), files.size() > 1 ? 'PE' : 'SE',
        params.organism, params.strandedness, udg, r1, r2, 'NA',
    ].join('\t')
}

// ---------------------------------------------------------------------------------------------
// Entry workflow
// ---------------------------------------------------------------------------------------------

workflow {
    main:
    def input_spec = params.fastq_glob ?: params.input
    if (!input_spec) {
        error "Provide --input <eager.tsv | fastq glob/dir> or --fastq_glob '<glob>'"
    }

    def prior_list = params.prior
        ? params.prior.toString().tokenize(',').collect { p -> file(p.trim(), checkIfExists: true) }
        : []
    if (params.prior_dups && !file(params.prior_dups.toString()).exists()) {
        error "--prior_dups not found: ${params.prior_dups}"
    }
    def bwa_index = params.bwa_index ? params.bwa_index.toString() : ''
    if (bwa_index && !file("${bwa_index}.bwt").exists()) {
        error "--bwa_index: ${bwa_index}.bwt not found (give the bwa index prefix)"
    }

    def ch_reads = channel.empty()
    def ch_eager_tsv = channel.empty()

    if (!params.fastq_glob && isEagerTsv(input_spec.toString())) {
        log.info "[gaia-rawness] input: nf-core/eager TSV ${input_spec}"
        ch_reads = channel.fromList(eagerRowsToReads(input_spec.toString()))
        ch_eager_tsv = channel.value(file(input_spec.toString(), checkIfExists: true))
    }
    else {
        def glob = input_spec.toString()
        def as_dir = file(glob)
        if (!(as_dir instanceof List) && as_dir.isDirectory()) {
            glob = "${glob}/**{.fastq,.fq,.fastq.gz,.fq.gz}"
        }
        log.info "[gaia-rawness] input: FASTQ glob ${glob} (draft eager TSV will be generated)"
        ch_reads = channel.fromPath(glob, checkIfExists: true)
            .map { f -> [fastqStem(f.name), f] }
            .groupTuple(sort: { a, b -> a.name <=> b.name })
            .map { stem, files ->
                if (files.size() > 2) {
                    error "more than two FASTQ files share the stem '${stem}': ${files*.name}"
                }
                def base = stem.contains('__') ? stem.split('__', 2) : [stem, stem]
                def run = runAccession(stem) ?: base[1]
                def meta = [
                    id        : safeId(stem),
                    sample    : base[0],
                    library   : run,
                    individual: stem.contains('__') ? base[0] : '',
                    study     : studyFromPath(files[0]),
                    single_end: files.size() == 1,
                ]
                [meta, files]
            }
        def header = ['Sample_Name', 'Library_ID', 'Lane', 'Colour_Chemistry', 'SeqType', 'Organism',
                      'Strandedness', 'UDG_Treatment', 'R1', 'R2', 'BAM'].join('\t')
        ch_eager_tsv = ch_reads
            .map { meta, files -> draftEagerRow(meta, files) }
            .collectFile(name: 'eager_input.draft.tsv', seed: header, newLine: true, sort: true,
                         storeDir: params.outdir)
            .first()
    }

    PRE_EAGER_RAWNESS(ch_reads, ch_eager_tsv, channel.value(prior_list), bwa_index)

    PRE_EAGER_RAWNESS.out.versions
        .unique()
        .collectFile(name: 'gaia_rawness_versions.yml', storeDir: "${params.outdir}/pipeline_info", sort: true)

    onComplete:
    def outdir = file(params.outdir)
    def guard_json = outdir.resolve('rawness_guard/rawness_guard.json')
    def guard_md = outdir.resolve('rawness_guard/rawness_guard.md')
    def fresh = guard_json.exists() && guard_json.lastModified() >= workflow.start.toInstant().toEpochMilli() - 1000
    def report_text = "${workflow.errorMessage ?: ''}\n${workflow.errorReport ?: ''}"
    def stopped = !workflow.success && (report_text.contains('GAIA RAWNESS GUARD: STOP')
        || (fresh && guard_json.text.contains('"passed": false')))
    def bar = '=' * 78
    if (workflow.success) {
        log.info """
${bar}
 GAIA RAWNESS GUARD: PASS${workflow.stubRun ? '  (STUB RUN: no file was read, verdict is fake)' : ''}
 nf-core/eager input : ${outdir.resolve('eager_input.guarded.tsv')}
 rawness tags        : ${outdir.resolve('rawness_tags.tsv')}
 guard report        : ${guard_md}
 next: nextflow run nf-core/eager -r 2.5.3 --input ${outdir.resolve('eager_input.guarded.tsv')} ...
${bar}""".stripIndent()
    }
    else if (stopped) {
        log.error """
${bar}
 GAIA RAWNESS GUARD: STOP  -- do NOT run nf-core/eager on this input
 guard report : ${guard_md}
 issues       : ${outdir.resolve('rawness_guard/rawness_guard_issues.tsv')}
 Fix the eager TSV (drop exports or give them their own Sample_Name), or rerun with
 --allow_exports if export-only samples are intended.
${bar}""".stripIndent()
    }
    else {
        log.error """
${bar}
 GAIA RAWNESS GUARD: ERROR (pipeline failed before a verdict)
 ${workflow.errorMessage ?: ''}
${bar}""".stripIndent()
    }
}
