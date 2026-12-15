"""Phase 5 item 5: Snakemake wrapper smoke test.

Skipped unless a `snakemake` executable is on PATH (the wrapper
is an optional distribution artifact; the pipeline itself does
not depend on Snakemake). When Snakemake is available, this
verifies the committed Snakefile + config parse and produce the
expected DAG in dry-run mode — no pipeline run is executed.
"""
import os
import shutil
import subprocess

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
