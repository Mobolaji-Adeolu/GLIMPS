"""Phase 2 item 6: end-to-end regression test with REAL external tools.

This is the Phase 1 validation / Part A baseline run as a committed
test: the full pipeline (core-genome mode, --PAMatrix --POCP --AAI,
fixed --seed) on a synthetic 4-genome dataset, asserting the key
outputs. It is SKIPPED unless every required Bioconda tool is on PATH
(e.g. with the environment.yml environment activated), so the normal
unit suite stays green without them. It only ever invokes tools found
on PATH — never the bundled Dependencies/ binaries.
"""
import os
import random
import shutil
import sys

import pytest

import GLIMPS_Pipeline as gp

REQUIRED_TOOLS = ["cd-hit", "jackhmmer", "hmmbuild", "hmmsearch",
                  "mafft", "trimal", "fasttree", "raxmlHPC-PTHREADS"]

pytestmark = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in REQUIRED_TOOLS),
    reason="Bioconda tools not on PATH (activate the environment.yml env to run)")

AAS = "ACDEFGHIKLMNPQRSTVWY"


def _write_dataset(input_dir):
    """Same spec as the Phase 1 / Part A baseline dataset: seed 42,
    6 shared families (150 aa, 8% mutation), 2 unique proteins/genome."""
    rng = random.Random(42)

    def rand_seq(n):
        return "".join(rng.choice(AAS) for _ in range(n))

    def mutate(seq):
        out = []
        for ch in seq:
            if rng.random() < 0.08:
                out.append(rng.choice([a for a in AAS if a != ch]))
            else:
                out.append(ch)
        return "".join(out)

    os.makedirs(input_dir)
    consensuses = [rand_seq(150) for _ in range(6)]
    for g in range(1, 5):
        records = [mutate(c) for c in consensuses] + [rand_seq(130) for _ in range(2)]
        with open(os.path.join(input_dir, "Genome%d.fasta" % g), "w") as fh:
            for i, seq in enumerate(records, 1):
                fh.write(">prot%d\n%s\n" % (i, seq))


def _read_fasta(path):
    seqs = {}
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
                seqs[name] = ""
            elif line:
                seqs[name] += line
    return seqs


def test_end_to_end_core_mode(tmp_path, monkeypatch):
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    _write_dataset(input_dir)
    monkeypatch.setattr(sys, "argv", [
        "GLIMPS_Pipeline.py", "-i", input_dir, "-o", output_dir,
        "--PAMatrix", "--POCP", "--AAI", "-t", "2",
        # Explicit since 2026-12-14: the default engine is now
        # modern; this test exercises the legacy engine.
        "--engine", "legacy",
        "--raxml", "raxmlHPC-PTHREADS", "--seed", "42",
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
    assert "RAxML seed (ML search) = 42" in log
    assert "RAxML seed (SH support search) = 42" in log
