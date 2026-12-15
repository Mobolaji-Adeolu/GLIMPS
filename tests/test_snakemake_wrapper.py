"""Phase 5 item 5: Snakemake wrapper smoke test.

Skipped unless a `snakemake` executable is on PATH (the wrapper
is an optional distribution artifact; the pipeline itself does
not depend on Snakemake). When Snakemake is available, the
dry-run tests verify the committed Snakefile + config parse
and produce the expected DAG, and one test executes a real
(end-to-end, fake glimps_cmd) run to cover the streaming
shell line, the per-run log, and skip-on-rerun behaviour.
"""
import os
import shutil
import subprocess
import sys

import pytest

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None,
                                reason="snakemake not installed")

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _write_smoke_workflow(tmp_path):
    workflow = tmp_path / "workflow"
    shutil.copytree(os.path.join(REPO, "workflow"), str(workflow))
    input_dir = tmp_path / "input"
    input_dir.mkdir()
    (input_dir / "Genome1.fasta").write_text(">p1\nACDEFGHIK\n")
    (workflow / "config.yaml").write_text(
        "results_dir: results\n"
        "glimps_cmd: \"glimps\"\n"
        "runs:\n"
        "  smoke:\n"
        "    input_dir: \"%s\"\n"
        "    engine: modern\n"
        "    seed: 42\n"
        "    threads: 1\n"
        "    matrices: [\"--PAMatrix\"]\n"
        "    extra_args: \"\"\n" % input_dir)
    return workflow


def test_snakefile_dry_run(tmp_path):
    workflow = _write_smoke_workflow(tmp_path)
    proc = subprocess.run(
        ["snakemake", "--snakefile", str(workflow / "Snakefile"),
         "--configfile", str(workflow / "config.yaml"),
         "--directory", str(tmp_path), "--cores", "1", "-n", "-p"],
        capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    combined = proc.stdout + proc.stderr
    assert "glimps_smoke" in combined
    assert "make_manifest" in combined


_FAKE_GLIMPS = '''\
import os, sys
out = sys.argv[sys.argv.index("-o") + 1]
for i in (1, 2, 3):
    # sys.stdout.write without flush, mirroring GLIMPS_Writer:
    # through the wrapper's tee this only reaches the console
    # live because the shell line sets PYTHONUNBUFFERED=1.
    sys.stdout.write("FAKE STAGE %d\\n" % i)
d = os.path.join(out, "GLIMPSe Output")
os.makedirs(d, exist_ok=True)
for f in ("Final_Tree.nwk", "PA_Matrix.tsv", "PoCP_Matrix.tsv",
          "AAI_Matrix.tsv"):
    open(os.path.join(d, f), "w").write("fake\\n")
sys.stdout.write("FAKE DONE\\n")
'''


def test_snakefile_real_run_streams_to_console_and_log(tmp_path):
    """Real (non-dry-run) execution of the wrapper with a fake
    glimps_cmd: the run's output must reach BOTH Snakemake's
    stdout (the live console stream) and the per-run log file,
    the declared outputs and manifest must be produced, and an
    immediate re-run must report nothing to be done. Regression
    coverage for the tee-based streaming shell line (BJ's
    Phase 5 follow-up, 2026-12-14: progress was previously
    captured silently into the log file)."""
    workflow = tmp_path / "workflow"
    shutil.copytree(os.path.join(REPO, "workflow"), str(workflow))
    # The rules' conda: directive points at ../environment.yml;
    # a real run records it in the job metadata, so it must
    # exist beside the copied workflow directory.
    shutil.copy(os.path.join(REPO, "environment.yml"),
                str(tmp_path / "environment.yml"))
    input_dir = tmp_path / "input"
    input_dir.mkdir()
    (input_dir / "Genome1.fasta").write_text(">p1\nACDEFGHIK\n")
    fake = tmp_path / "fake_glimps.py"
    fake.write_text(_FAKE_GLIMPS)
    (workflow / "config.yaml").write_text(
        "results_dir: results\n"
        "glimps_cmd: \"%s %s\"\n"
        "runs:\n"
        "  smoke:\n"
        "    input_dir: \"%s\"\n"
        "    engine: modern\n"
        "    seed: 42\n"
        "    threads: 1\n"
        "    matrices: [\"--PAMatrix\", \"--POCP\", \"--AAI\"]\n"
        "    extra_args: \"\"\n"
        % (sys.executable, fake, input_dir))
    cmd = ["snakemake", "-s", "workflow/Snakefile", "--cores", "1"]
    proc = subprocess.run(cmd, cwd=str(tmp_path),
                          capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    console = proc.stdout + proc.stderr
    assert "FAKE STAGE 1" in console and "FAKE DONE" in console
    log = (tmp_path / "results" / "logs" / "smoke.log").read_text()
    assert "FAKE STAGE 1" in log and "FAKE DONE" in log
    outdir = tmp_path / "results" / "smoke" / "GLIMPSe Output"
    for f in ("Final_Tree.nwk", "PA_Matrix.tsv", "PoCP_Matrix.tsv",
              "AAI_Matrix.tsv"):
        assert (outdir / f).exists(), f
    assert (tmp_path / "results" / "run_manifest.txt").exists()
    proc2 = subprocess.run(cmd, cwd=str(tmp_path),
                           capture_output=True, text=True, timeout=300)
    assert proc2.returncode == 0, proc2.stdout + proc2.stderr
    assert "Nothing to be done" in proc2.stdout + proc2.stderr


def test_snakefile_from_repo_root_without_configfile_flag(tmp_path):
    """Regression test (BJ's Phase 5 test, 2026-12-14): invoked
    from a repository root as `snakemake -s workflow/Snakefile`
    with NO --configfile, the Snakefile must locate
    workflow/config.yaml relative to its own directory. The bare
    `configfile: "config.yaml"` directive resolved against the
    invocation CWD instead and failed with a WorkflowError
    ("... not present or accessible (full checked path:
    <root>/config.yaml)")."""
    _write_smoke_workflow(tmp_path)
    proc = subprocess.run(
        ["snakemake", "-s", "workflow/Snakefile",
         "--cores", "1", "-n", "-p"],
        cwd=str(tmp_path),
        capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    combined = proc.stdout + proc.stderr
    assert "glimps_smoke" in combined
    assert "make_manifest" in combined
