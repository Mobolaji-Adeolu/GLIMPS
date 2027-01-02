"""Phase 4: modern engine (MMseqs2 clustering/search + IQ-TREE 3).

Unit tests only — every external tool call is mocked, following the
suite's standing pattern. The real-tools end-to-end coverage for the
modern engine lives in tests/test_e2e_modern.py (skipped unless the
tools are on PATH).

Covered here:
- CLI/config plumbing for --engine/--mmseqs/--iqtree;
- MMseqs cluster.tsv parsing;
- the easy-cluster command line (Phase 3 parameters);
- the cascade's representative-chaining expansion (the analogue of
  Parse_Clusters merging);
- the merge round's legacy merge rule (first qualifying hit, combined
  distinct-genome count strictly less than the genome total, the
  1e-20 inclusion-threshold analogue);
- Run_IQTree command construction and Final_Tree production.
"""
import os
import random
import shutil
import sys
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp


# --- CLI / config plumbing ---------------------------------------------------
def test_check_arguments_engine_defaults(monkeypatch):
    # No --engine on the command line resolves to the modern engine
    # (default switched 2026-12-14, BJ's decision — CHANGELOG.md
    # Item 6).
    monkeypatch.setattr(sys, "argv", ["prog", "-i", "in_dir", "-o", "out_dir"])
    args = gp.check_arguments()
    assert args.engine == "modern"
    assert args.mmseqs == "mmseqs"
    assert args.iqtree == "iqtree3"


def test_check_arguments_engine_legacy_explicit(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["prog", "-i", "in_dir", "-o", "out_dir",
                                      "--engine", "legacy"])
    args = gp.check_arguments()
    assert args.engine == "legacy"


def test_check_arguments_engine_modern(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["prog", "-i", "in_dir", "-o", "out_dir",
                                      "--engine", "modern",
                                      "--mmseqs", "/opt/mmseqs", "--iqtree", "/opt/iqtree3"])
    args = gp.check_arguments()
    assert args.engine == "modern"
    assert args.mmseqs == "/opt/mmseqs"
    assert args.iqtree == "/opt/iqtree3"


def test_config_phase4_defaults():
    cfg = gp.PipelineConfig()
    assert cfg.Engine == "modern"
    assert cfg.MMseqs == "" and cfg.IQTree == ""


def test_default_dependency_args_engine():
    deps = gp.default_dependency_args()
    assert deps.engine == "modern"
    assert deps.mmseqs == "mmseqs" and deps.iqtree == "iqtree3"


# --- Cluster parsing ----------------------------------------------------------
def test_parse_mmseqs_clusters(tmp_path):
    tsv = tmp_path / "cluster.tsv"
    tsv.write_text(
        "0001000001\t0001000001\n"
        "0001000001\t0002000001\n"
        "0001000001\t0002000001\n"  # duplicate row is collapsed
        "0001000002\t0001000002\n"
        "\n"
        "garbage-line\n")
    clusters = gp.Parse_MMseqs_Clusters(str(tsv))
    assert clusters == [[">0001000001", ">0002000001"], [">0001000002"]]


def test_parse_mmseqs_clusters_row_order_invariant(tmp_path):
    # Phase 6 determinism fix: easy-cluster at --threads > 1 emits the
    # same rows in varying order; the parser's canonical ordering must
    # make the result a pure function of the row set.
    rows = ["0001000002\t0001000002",
            "0001000002\t0003000001",
            "0001000001\t0001000001",
            "0001000001\t0002000001"]
    expected = [[">0001000001", ">0002000001"],
                [">0001000002", ">0003000001"]]
    tsv = tmp_path / "cluster.tsv"
    tsv.write_text("\n".join(rows) + "\n")
    assert gp.Parse_MMseqs_Clusters(str(tsv)) == expected
    # A different emission order of the same rows — including member
    # rows preceding their representative's own row — parses the same.
    shuffled = ["0001000001\t0002000001",
                "0001000002\t0003000001",
                "0001000001\t0001000001",
                "0001000002\t0001000002"]
    tsv.write_text("\n".join(shuffled) + "\n")
    assert gp.Parse_MMseqs_Clusters(str(tsv)) == expected


# --- easy-cluster wrapper ------------------------------------------------------
def _fake_check_output_factory(captured):
    def fake_check_output(cmd, **kwargs):
        captured.append(cmd)
        prefix = cmd[3]
        with open(prefix + "_cluster.tsv", "w") as fh:
            fh.write("0001000001\t0001000001\n0001000001\t0002000001\n")
        return "mmseqs-ok"
    return fake_check_output


def test_easy_cluster_command(tmp_path):
    captured = []
    with mock.patch.object(gp.subprocess, "check_output",
                           side_effect=_fake_check_output_factory(captured)):
        clusters = gp.Run_MMseqs_EasyCluster(
            "mmseqs", str(tmp_path), "in.fasta", str(tmp_path), "Step_0.9",
            "0.9", 3)
    cmd = captured[0]
    assert cmd[0] == "mmseqs" and cmd[1] == "easy-cluster"
    assert cmd[cmd.index("--min-seq-id") + 1] == "0.9"
    assert cmd[cmd.index("-c") + 1] == "0.5"
    assert cmd[cmd.index("--cov-mode") + 1] == "1"
    assert cmd[cmd.index("--threads") + 1] == "3"
    assert clusters == [[">0001000001", ">0002000001"]]
    assert (tmp_path / "MMseqs.txt").exists()


def test_mmseqs_failure_raises_pipeline_error(tmp_path):
    import subprocess as sp
    with mock.patch.object(gp.subprocess, "check_output",
                           side_effect=sp.CalledProcessError(1, "mmseqs", "boom")):
        try:
            gp.Run_MMseqs_EasyCluster("mmseqs", str(tmp_path), "in.fasta",
                                      str(tmp_path), "Step", "0.9", 1)
        except gp.PipelineError as err:
            assert "MMseqs Error" in str(err)
        else:
            raise AssertionError("expected PipelineError")


# --- Cascade expansion ---------------------------------------------------------
def test_cascade_representative_chaining(tmp_path):
    seqs = {">0001000001": "AAAA", ">0002000001": "AAAT",
            ">0001000002": "CCCC", ">0002000002": "GGGG"}
    rounds = {
        "0.9": [[">0001000001", ">0002000001"], [">0001000002"], [">0002000002"]],
        # round 2 groups the reps of clusters 1 and 2 together
        "0.8": [[">0001000001", ">0001000002"], [">0002000002"]],
        "0.7": [[">0001000001"], [">0002000002"]],
        "0.6": [[">0001000001"], [">0002000002"]],
    }

    def fake_easy_cluster(MMseqs, Log_Dir, Input_File, Work_Dir, Name,
                          Threshold, Threads):
        return [list(c) for c in rounds[Threshold]]

    genome_dir = str(tmp_path)
    with open(os.path.join(genome_dir, "ConcatenatedGenomeFiles"), "w") as fh:
        for pid, seq in seqs.items():
            fh.write(pid + "\n" + seq + "\n")
    with mock.patch.object(gp, "Run_MMseqs_EasyCluster",
                           side_effect=fake_easy_cluster):
        clusters = gp.Run_MMseqs_Cascade(genome_dir, "mmseqs", str(tmp_path),
                                         os.path.join(genome_dir, "ConcatenatedGenomeFiles"),
                                         seqs, 2, mock.Mock())
    assert clusters == [[">0001000001", ">0002000001", ">0001000002"],
                        [">0002000002"]]
    # representative files for the intermediate rounds were written
    assert os.path.exists(os.path.join(genome_dir, "MMseqs_Work", "MMseqs_Reps_0.9.fasta"))


# --- Merge round ----------------------------------------------------------------
def _merge_side_effect(hits_text):
    def fake_run(MMseqs, Args, Log_Dir):
        if Args[0] == "convertalis":
            with open(Args[4], "w") as fh:
                fh.write(hits_text)
        return ""
    return fake_run


def test_merge_round_legacy_rule(tmp_path):
    seqs = {">0001000001": "AAAA", ">0002000001": "AAAT", ">0001000002": "CCCC",
            ">0003000001": "CCCT", ">0002000002": "GGGG"}
    clusters = [[">0001000001", ">0002000001"],
                [">0001000002", ">0003000001"],
                [">0002000002"]]
    # Genome_Num = 4. Cluster 0 covers genomes {1,2}; its hits:
    #   cluster 1 (genomes {1,3}): 2+2 = 4 is NOT < 4 -> skipped;
    #   cluster 2 (genome {2}):    2+1 = 3 < 4     -> merged.
    # Cluster 1's only cross hit is above the 1e-20 cut-off -> ignored.
    hits = ("0001000001\t0001000001\t1e-50\n"
            "0001000001\t0001000002\t1e-30\n"
            "0001000001\t0002000002\t1e-25\n"
            "0001000002\t0002000002\t1e-10\n")
    with mock.patch.object(gp, "_mmseqs_run", side_effect=_merge_side_effect(hits)):
        merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                       clusters, seqs, 4, 2, mock.Mock(), 1)
    assert merged == [[">0001000001", ">0002000001", ">0002000002"],
                      [">0001000002", ">0003000001"]]


def test_merge_round_hit_order_deterministic(tmp_path):
    # Phase 6 determinism fix: convertalis row order varies with
    # thread count, and the greedy rule merges the FIRST qualifying
    # hit — so the round imposes (e-value, target) order. Cluster 0
    # (genomes {1,2}) has two qualifying secondaries: cluster 3
    # (genome {3}, e-value 1e-25) and cluster 2 (genome {2}, e-value
    # 1e-30). Whichever row order the file uses, the better e-value
    # (cluster 2) must be the one merged.
    seqs = {">0001000001": "AAAA", ">0002000001": "AAAT", ">0001000002": "CCCC",
            ">0003000001": "CCCT", ">0002000002": "GGGG", ">0003000002": "TTTT"}
    clusters = [[">0001000001", ">0002000001"],
                [">0001000002", ">0003000001"],
                [">0002000002"],
                [">0003000002"]]
    expected = [[">0001000001", ">0002000001", ">0002000002"],
                [">0001000002", ">0003000001"],
                [">0003000002"]]
    hits_a = ("0001000001\t0001000001\t1e-50\n"
              "0001000001\t0003000002\t1e-25\n"
              "0001000001\t0002000002\t1e-30\n")
    hits_b = ("0001000001\t0002000002\t1e-30\n"
              "0001000001\t0003000002\t1e-25\n"
              "0001000001\t0001000001\t1e-50\n")
    for hits in (hits_a, hits_b):
        with mock.patch.object(gp, "_mmseqs_run", side_effect=_merge_side_effect(hits)):
            merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                           [c[:] for c in clusters], seqs, 4, 2,
                                           mock.Mock(), 1)
        assert merged == expected


def _recording_merge_run(calls, hits_text):
    def fake_run(MMseqs, Args, Log_Dir):
        calls.append(list(Args))
        if Args[0] == "convertalis":
            with open(Args[4], "w") as fh:
                fh.write(hits_text)
        return ""
    return fake_run


_MERGE_SEQS = {">0001000001": "AAAA", ">0002000001": "AAAT", ">0001000002": "CCCC",
               ">0003000001": "CCCT", ">0002000002": "GGGG"}
_MERGE_CLUSTERS = [[">0001000001", ">0002000001"],
                   [">0001000002", ">0003000001"],
                   [">0002000002"]]
_MERGE_HITS = ("0001000001\t0001000001\t1e-50\n"
               "0001000001\t0001000002\t1e-30\n"
               "0001000001\t0002000002\t1e-25\n"
               "0001000002\t0002000002\t1e-10\n")
_MERGE_EXPECTED = [[">0001000001", ">0002000001", ">0002000002"],
                   [">0001000002", ">0003000001"]]


def test_merge_round_command_sequence(tmp_path):
    """createdb x2, one search, then convertalis on the same DBs."""
    calls = []
    with mock.patch.object(gp, "_mmseqs_run",
                           side_effect=_recording_merge_run(calls, _MERGE_HITS)):
        merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                       [list(c) for c in _MERGE_CLUSTERS],
                                       _MERGE_SEQS, 4, 2, mock.Mock(), 1)
    assert merged == _MERGE_EXPECTED
    work = os.path.join(str(tmp_path), "MMseqs_Work", "Merge_Round_1")
    qdb, tdb = os.path.join(work, "QueryDB"), os.path.join(work, "TargetDB")
    assert [c[0] for c in calls] == ["createdb", "createdb", "search", "convertalis"]
    assert calls[0][1:] == [os.path.join(work, "All_Reps.fasta"), tdb]
    assert calls[1][1:] == [os.path.join(work, "Query_Reps.fasta"), qdb]
    search = calls[2]
    assert search[1] == qdb and search[2] == tdb
    assert search[search.index("--num-iterations") + 1] == "2"
    convertalis = calls[3]
    assert convertalis[1] == qdb and convertalis[2] == tdb


def test_merge_round_search_failure_raises(tmp_path):
    """A search error propagates as PipelineError."""
    def failing_run(MMseqs, Args, Log_Dir):
        if Args[0] == "search":
            raise gp.PipelineError("\nMMseqs Error. Check Logs.\n")
        return ""
    with mock.patch.object(gp, "_mmseqs_run", side_effect=failing_run):
        with pytest.raises(gp.PipelineError):
            gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                  [list(c) for c in _MERGE_CLUSTERS],
                                  _MERGE_SEQS, 4, 2, mock.Mock(), 1)


def test_merge_round_no_multi_clusters(tmp_path):
    clusters = [[">0001000001"], [">0002000001"]]
    with mock.patch.object(gp, "_mmseqs_run",
                           side_effect=AssertionError("must not run tools")):
        merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                       clusters, {}, 2, 1, mock.Mock(), 1)
    assert merged == clusters


@pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs not on PATH")
def test_merge_round_can_be_repeated_with_real_mmseqs(tmp_path):
    """--resume repeats a merge round whose MMseqs2 databases are still
    there from the interrupted run; the result must be the same."""
    rng = random.Random(1)
    protein = "M" + "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=150))
    other = "M" + "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=150))
    seqs = {h: h + "\n" + seq for h, seq in (
        (">0001000001", protein), (">0002000001", protein), (">0003000001", protein),
        (">0001000002", other), (">0002000002", other))}
    clusters = [[">0001000001", ">0002000001"], [">0003000001"],
                [">0001000002", ">0002000002"]]
    rounds = [gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                    [list(c) for c in clusters], seqs, 4, 1, mock.Mock(), 1)
              for _ in range(2)]
    assert rounds[0] == rounds[1] == [[">0001000001", ">0002000001", ">0003000001"],
                                      [">0001000002", ">0002000002"]]


# --- IQ-TREE ---------------------------------------------------------------------
class _FakeIQTreePopen:
    """Two-stage fake: a --fast invocation (stage 1) writes a labelled
    treefile plus an .iqtree report carrying a fitted alpha; any other
    invocation (stage 2) writes a two-field-labelled treefile."""

    returncode = 0  # Run_IQTree inspects it since the 2026-12-16 fix

    def __init__(self, cmd, **kwargs):
        self.cmd = cmd

    def communicate(self):
        prefix = self.cmd[self.cmd.index("--prefix") + 1]
        if "--fast" in self.cmd:
            with open(prefix + ".treefile", "w") as fh:
                fh.write("((0001:0.1,0002:0.2)98:0.3,(0003:0.1,0004:0.2)95:0.3);\n")
            with open(prefix + ".iqtree", "w") as fh:
                fh.write("Model of rate heterogeneity: Gamma with 4 categories\n"
                         "Gamma shape alpha: 0.3557\n")
        else:
            with open(prefix + ".treefile", "w") as fh:
                fh.write("((0001:0.1,0002:0.2)98/100:0.3,(0003:0.1,0004:0.2)95/99:0.3);\n")
        return ("iqtree-out", None)


def test_run_iqtree_command_and_output(tmp_path, out):
    tree_dir = str(tmp_path / "tree")
    concat_dir = str(tmp_path / "concat")
    out_dir = str(tmp_path / "out")
    for d in (tree_dir, concat_dir, out_dir):
        os.makedirs(d)
    with mock.patch.object(gp.subprocess, "Popen", _FakeIQTreePopen):
        info = gp.Run_IQTree(tree_dir, concat_dir, "iqtree3", 2, str(tmp_path),
                             out_dir, out, Seed=42)
    assert info["Tool"] == "IQ-TREE" and info["Seed"] == 42
    stage1, stage2 = info["Command"].split("; Stage 2: ")
    cmd1 = stage1.split()
    assert cmd1[cmd1.index("-m") + 1] == "LG+F+G4"
    assert "--fast" in cmd1 and "-t" not in cmd1 and "--alrt" not in cmd1
    cmd = stage2.split()
    assert cmd[cmd.index("-m") + 1] == "LG+F+G4{0.3557}"
    assert cmd[cmd.index("--seed") + 1] == "42"
    assert cmd[cmd.index("-B") + 1] == "1000"
    assert cmd[cmd.index("--alrt") + 1] == "1000"
    stripped = (tmp_path / "tree" / "IQTree_stage1_stripped.nwk").read_text()
    assert stripped == "((0001:0.1,0002:0.2):0.3,(0003:0.1,0004:0.2):0.3);\n"
    final = (tmp_path / "out" / "Final_Tree.nwk").read_text()
    assert "0001" in final and "0004" in final
    assert (tmp_path / "IQTree.txt").exists()


def test_run_iqtree_failure_raises(tmp_path, out):
    class _FailingPopen:
        returncode = 0  # exits cleanly but produces no treefile

        def __init__(self, cmd, **kwargs):
            self.cmd = cmd

        def communicate(self):
            return ("", None)  # no treefile produced

    with mock.patch.object(gp.subprocess, "Popen", _FailingPopen):
        try:
            gp.Run_IQTree(str(tmp_path), str(tmp_path), "iqtree3", 1,
                          str(tmp_path), str(tmp_path), out, Seed=1)
        except gp.PipelineError as err:
            assert "IQ-TREE Error" in str(err)
        else:
            raise AssertionError("expected PipelineError")
