"""O lançador roda a guarda no Nextflow atual e o eager (DSL1) em um Nextflow antigo."""

import os
import subprocess

from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "run_eager_guarded.sh"
FAKE = """#!/usr/bin/env bash
echo "$2 NXF_VER=${NXF_VER:-current} JAVA_HOME=${JAVA_HOME:-current}" >> "$LOG"
case "$2" in
    */main.nf) mkdir -p "$OUT/rawness_guard"; [ "$GUARD" = pass ] || { echo stop > "$OUT/rawness_guard/rawness_guard.md"; exit 1; }
               echo row > "$OUT/eager_input.guarded.tsv" ;;
esac
"""


@pytest.mark.parametrize("guard, code, calls", [("pass", 0, 2), ("stop", 2, 1)])
def test_versions_and_order(tmp_path, guard, code, calls):
    fake, log, out = tmp_path / "nextflow", tmp_path / "log", tmp_path / "out"
    fake.write_text(FAKE)
    fake.chmod(0o755)
    env = {k: v for k, v in os.environ.items() if k not in ("NXF_VER", "JAVA_HOME")}
    env.update(NEXTFLOW_CMD=str(fake), LOG=str(log), OUT=str(out), GUARD=guard, EAGER_JAVA_HOME="/java17")
    run = subprocess.run([SCRIPT, "--input", "x.tsv", "--outdir", str(out), "--", "-profile", "docker"], env=env,
                         capture_output=True, text=True)
    assert run.returncode == code, run.stderr
    lines = log.read_text().splitlines()
    assert len(lines) == calls and lines[0].endswith("main.nf NXF_VER=current JAVA_HOME=current")
    if guard == "pass":
        assert lines[1] == "nf-core/eager NXF_VER=22.10.6 JAVA_HOME=/java17"
