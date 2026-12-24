"""Phase 4: end-to-end regression test for the MODERN engine with REAL
external tools (MMseqs2 clustering/search + MAFFT + trimAl + FastTree +
IQ-TREE 2), on the same synthetic seed-42 dataset as the legacy e2e
test (tests/test_e2e.py), asserting the same key outputs so the two
engines are directly comparable.

SKIPPED unless every required tool is on PATH (activate the
environment.yml environment, extended with mmseqs2 and iqtree for
Phase 4, to run it). It only ever invokes tools found on PATH.
"""
import os
import shutil
import sys

import pytest

import GLIMPS_Pipeline as gp
from test_e2e import _read_fasta, _write_dataset

REQUIRED_TOOLS = ["cd-hit", "jackhmmer", "hmmbuild", "hmmsearch",
                  "mafft", "trimal", "fasttree", "raxmlHPC-PTHREADS",
                  "mmseqs", "iqtree2"]

pytestmark = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in REQUIRED_TOOLS),
    reason="Bioconda tools (incl. mmseqs/iqtree2) not on PATH")


def test_end_to_end_modern_engine(tmp_path, monkeypatch):
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    _write_dataset(input_dir)
    monkeypatch.setattr(sys, "argv", [
        "GLIMPS_Pipeline.py", "-i", input_dir, "-o", output_dir,
        "--engine", "modern",
        "--PAMatrix", "--POCP", "--AAI", "-t", "2", "--seed", "42",
    ])
    gp.main()
    out = tmp_path / "output" / "GLIMPSe Output"
    pa = (out / "PA_Matrix.tsv").read_text()
    assert pa.count("Protein_Family_") == 6
    assert (out / "PoCP_Matrix.tsv").exists()
    assert (out / "AAI_Matrix.tsv").exists()
    concat = _read_fasta(str(out / "Concatenated_Alignment.fasta"))
    assert len(concat) == 4
    assert {len(s) for s in concat.values()} == {900}
    tree = (out / "Final_Tree.nwk").read_text()
    for name in ("Genome1", "Genome2", "Genome3", "Genome4"):
        assert name in tree
    log = (tmp_path / "output" / "Logs" / "Pipeline Log.txt").read_text()
    assert "IQ-TREE seed = 42" in log
    assert "Operational time of IQ-TREE" in log
