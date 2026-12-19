/*
 * GAIA_RAWNESS_MERGE
 * Concatenates the per-input rawness call tables into rawness_tags.tsv (one header) and writes a
 * short Markdown summary (counts by level, eager_role and tag). Python stdlib only.
 */
process GAIA_RAWNESS_MERGE {
    label 'process_single'

    conda "${moduleDir}/../../environment.yml"

    publishDir "${params.outdir}", mode: params.publish_dir_mode, pattern: 'rawness_*'

    input:
    path(calls, stageAs: 'calls/??/*')

    output:
    path "rawness_tags.tsv"   , emit: tags
    path "rawness_report.md"  , emit: report
    path "versions.yml"       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def python = params.python ?: 'python3'
    """
    ${python} - <<'PYEOF'
    import csv, glob, os
    from collections import Counter

    files = sorted(glob.glob(os.path.join("calls", "*", "*")))
    header, rows = None, []
    for fn in files:
        with open(fn, newline="") as fh:
            rd = csv.DictReader(fh, delimiter="\\t")
            if rd.fieldnames is None:
                continue
            if header is None:
                header = list(rd.fieldnames)
            for r in rd:
                rows.append(r)
    header = header or ["run_accession", "level", "tags", "eager_role", "path"]
    rows.sort(key=lambda r: (r.get("individual", ""), r.get("run_accession", ""), r.get("mate", ""), r.get("path", "")))
    with open("rawness_tags.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, delimiter="\\t", extrasaction="ignore", lineterminator="\\n")
        w.writeheader()
        w.writerows(rows)

    def table(title, counter):
        out = ["## " + title, "", "| value | files |", "|---|---:|"]
        out += ["| %s | %d |" % (k or "-", v) for k, v in sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))]
        return out + [""]

    lines = ["# GAIA rawness tags", "",
             "%d files from %d call tables; %d runs; %d individuals." % (
                 len(rows), len(files), len({r.get("run_accession") for r in rows}),
                 len({r.get("individual") for r in rows if r.get("individual")})), ""]
    lines += table("Level", Counter(r.get("level", "") for r in rows))
    lines += table("eager role", Counter(r.get("eager_role", "") for r in rows))
    lines += table("Tags", Counter(t for r in rows for t in (r.get("tags") or "").split(";") if t))
    lines += table("Evidence source", Counter(r.get("evidence_source", "") for r in rows))
    flagged = [r for r in rows if r.get("eager_role") != "raw"]
    if flagged:
        lines += ["## Not raw / not decided", "", "| individual | run | level | role | tags | file |", "|---|---|---|---|---|---|"]
        lines += ["| %s | %s | %s | %s | %s | %s |" % (r.get("individual", ""), r.get("run_accession", ""),
                  r.get("level", ""), r.get("eager_role", ""), r.get("tags", ""), os.path.basename(r.get("path", "")))
                  for r in flagged]
        lines.append("")
    with open("rawness_report.md", "w") as fh:
        fh.write("\\n".join(lines))
    PYEOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(${python} --version 2>&1 | sed 's/^Python //')
    END_VERSIONS
    """

    stub:
    """
    printf 'run_accession\\tlevel\\ttags\\teager_role\\n' > rawness_tags.tsv
    printf '# GAIA rawness tags (stub)\\n' > rawness_report.md
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
