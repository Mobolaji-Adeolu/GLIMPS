"""Phase 4: modern engine (MMseqs2 clustering/search + IQ-TREE 2).

Unit tests only — every external tool call is mocked, following the
suite's standing pattern. The real-tools end-to-end coverage for the
modern engine lives in tests/test_e2e_modern.py (skipped unless the
tools are on PATH).

Covered here:
- CLI/config plumbing for --engine/--mmseqs/--iqtree/--gpu;
- MMseqs cluster.tsv parsing;
- the easy-cluster command line (Phase 3 parameters, GPU flag);
- the cascade's representative-chaining expansion (the analogue of
  Parse_Clusters merging);
- the merge round's legacy merge rule (first qualifying hit, combined
  distinct-genome count strictly less than the genome total, the
  1e-20 inclusion-threshold analogue);
- the merge round's GPU-search failure fallback (one CPU retry,
  remembered for the rest of the run; CPU errors still raise);
- GPU mode resolution (all four branches, mocked detection);
- Run_IQTree command construction and Final_Tree production.
"""
import os
import sys
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp


# --- CLI / config plumbing ---------------------------------------------------
def test_check_arguments_engine_defaults(monkeypatch):
    # No --engine on the command line resolves to the modern engine
    # (default switched 2026-12-14, BJ's decision — PHASE4_NOTES
    # Item 6).
    monkeypatch.setattr(sys, "argv", ["prog", "-i", "in_dir", "-o", "out_dir"])
    args = gp.check_arguments()
    assert args.engine == "modern"
    assert args.mmseqs == "mmseqs"
    assert args.iqtree == "iqtree2"
    assert args.gpu is False


def test_check_arguments_engine_legacy_explicit(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["prog", "-i", "in_dir", "-o", "out_dir",
                                      "--engine", "legacy"])
    args = gp.check_arguments()
    assert args.engine == "legacy"


def test_check_arguments_engine_modern(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["prog", "-i", "in_dir", "-o", "out_dir",
                                      "--engine", "modern", "--gpu",
                                      "--mmseqs", "/opt/mmseqs", "--iqtree", "/opt/iqtree2"])
    args = gp.check_arguments()
    assert args.engine == "modern"
    assert args.mmseqs == "/opt/mmseqs"
    assert args.iqtree == "/opt/iqtree2"
    assert args.gpu is True


def test_config_phase4_defaults():
    cfg = gp.PipelineConfig()
    assert cfg.Engine == "modern"
    assert cfg.MMseqs == "" and cfg.IQTree == "" and cfg.GPU is False


def test_default_dependency_args_engine():
    deps = gp.default_dependency_args()
    assert deps.engine == "modern" and deps.gpu is False
    assert deps.mmseqs == "mmseqs" and deps.iqtree == "iqtree2"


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


def test_easy_cluster_command_cpu(tmp_path):
    captured = []
    with mock.patch.object(gp.subprocess, "check_output",
                           side_effect=_fake_check_output_factory(captured)):
        clusters = gp.Run_MMseqs_EasyCluster(
            "mmseqs", str(tmp_path), "in.fasta", str(tmp_path), "Step_0.9",
            "0.9", 3, "cpu")
    cmd = captured[0]
    assert cmd[0] == "mmseqs" and cmd[1] == "easy-cluster"
    assert cmd[cmd.index("--min-seq-id") + 1] == "0.9"
    assert cmd[cmd.index("-c") + 1] == "0.5"
    assert cmd[cmd.index("--cov-mode") + 1] == "1"
    assert cmd[cmd.index("--threads") + 1] == "3"
    assert "--gpu" not in cmd
    assert clusters == [[">0001000001", ">0002000001"]]
    assert (tmp_path / "MMseqs.txt").exists()


def test_easy_cluster_command_gpu(tmp_path):
    captured = []
    with mock.patch.object(gp.subprocess, "check_output",
                           side_effect=_fake_check_output_factory(captured)):
        gp.Run_MMseqs_EasyCluster(
            "mmseqs", str(tmp_path), "in.fasta", str(tmp_path), "Step_0.9",
            "0.9", 3, "gpu")
    cmd = captured[0]
    assert cmd[cmd.index("--gpu") + 1] == "1"


def test_mmseqs_failure_raises_pipeline_error(tmp_path):
    import subprocess as sp
    with mock.patch.object(gp.subprocess, "check_output",
                           side_effect=sp.CalledProcessError(1, "mmseqs", "boom")):
        try:
            gp.Run_MMseqs_EasyCluster("mmseqs", str(tmp_path), "in.fasta",
                                      str(tmp_path), "Step", "0.9", 1, "cpu")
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
                          Threshold, Threads, GPU_Mode):
        return [list(c) for c in rounds[Threshold]]

    genome_dir = str(tmp_path)
    with open(os.path.join(genome_dir, "ConcatenatedGenomeFiles"), "w") as fh:
        for pid, seq in seqs.items():
            fh.write(pid + "\n" + seq + "\n")
    with mock.patch.object(gp, "Run_MMseqs_EasyCluster",
                           side_effect=fake_easy_cluster):
        clusters = gp.Run_MMseqs_Cascade(genome_dir, "mmseqs", str(tmp_path),
                                         os.path.join(genome_dir, "ConcatenatedGenomeFiles"),
                                         seqs, 2, "cpu", mock.Mock())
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
                                       clusters, seqs, 4, 2, "cpu", mock.Mock(), 1)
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
                                           [c[:] for c in clusters], seqs, 4, 2, "cpu",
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


def test_merge_round_cpu_command_sequence(tmp_path):
    """CPU mode: the exact pre-fix command sequence — createdb x2,
    search on the original DBs (no --gpu), convertalis on the
    original DBs. The GPU fix must not change CPU behaviour at all."""
    calls = []
    with mock.patch.object(gp, "_mmseqs_run",
                           side_effect=_recording_merge_run(calls, _MERGE_HITS)):
        merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                       [list(c) for c in _MERGE_CLUSTERS],
                                       _MERGE_SEQS, 4, 2, "cpu", mock.Mock(), 1)
    assert merged == _MERGE_EXPECTED
    work = os.path.join(str(tmp_path), "MMseqs_Work", "Merge_Round_1")
    qdb, tdb = os.path.join(work, "QueryDB"), os.path.join(work, "TargetDB")
    assert [c[0] for c in calls] == ["createdb", "createdb", "search", "convertalis"]
    assert calls[0][1:] == [os.path.join(work, "All_Reps.fasta"), tdb]
    assert calls[1][1:] == [os.path.join(work, "Query_Reps.fasta"), qdb]
    search = calls[2]
    assert search[1] == qdb and search[2] == tdb
    assert search[search.index("--num-iterations") + 1] == "2"
    assert "--gpu" not in search
    assert not any(c[0] == "makepaddedseqdb" for c in calls)
    convertalis = calls[3]
    assert convertalis[1] == qdb and convertalis[2] == tdb


def test_merge_round_gpu_command_sequence(tmp_path):
    """GPU mode (BJ's RTX 5070 Ti validation failure, PHASE4_NOTES
    item 2): the GPU prefilter rejects unpadded createdb databases,
    so both DBs are padded with makepaddedseqdb after createdb and
    the search and convertalis use the padded DBs; --gpu 1 is passed
    to the search only, and --num-iterations 2 is kept (iterative
    profile search is GPU-supported). Merge results are identical
    to CPU mode for the same hits."""
    calls = []
    with mock.patch.object(gp, "_mmseqs_run",
                           side_effect=_recording_merge_run(calls, _MERGE_HITS)):
        merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                       [list(c) for c in _MERGE_CLUSTERS],
                                       _MERGE_SEQS, 4, 2, "gpu", mock.Mock(), 1)
    assert merged == _MERGE_EXPECTED
    work = os.path.join(str(tmp_path), "MMseqs_Work", "Merge_Round_1")
    qdb, tdb = os.path.join(work, "QueryDB"), os.path.join(work, "TargetDB")
    qpad, tpad = qdb + "_pad", tdb + "_pad"
    assert [c[0] for c in calls] == ["createdb", "createdb", "makepaddedseqdb",
                                     "makepaddedseqdb", "search", "convertalis"]
    assert calls[2][1:] == [qdb, qpad]
    assert calls[3][1:] == [tdb, tpad]
    search = calls[4]
    assert search[1] == qpad and search[2] == tpad
    assert search[search.index("--gpu") + 1] == "1"
    assert search[search.index("--num-iterations") + 1] == "2"
    convertalis = calls[5]
    assert convertalis[1] == qpad and convertalis[2] == tpad


def _gpu_failing_merge_run(calls, hits_text):
    """Recording _mmseqs_run fake whose GPU search dies the way BJ's
    RTX 5070 Ti run did (the GPU prefilter aborts — here surfaced as
    the PipelineError _mmseqs_run raises); every other call succeeds
    and convertalis writes the hits file."""
    def fake_run(MMseqs, Args, Log_Dir):
        calls.append(list(Args))
        if Args[0] == "search" and "--gpu" in Args:
            raise gp.PipelineError("\nMMseqs Error. Check Logs.\n")
        if Args[0] == "convertalis":
            with open(Args[4], "w") as fh:
                fh.write(hits_text)
        return ""
    return fake_run


def test_merge_round_gpu_search_failure_falls_back_to_cpu(tmp_path, out):
    """GPU search failure (PHASE4_NOTES item 2, second validation
    round): the Bioconda build's libmarv PSSM kernels have no image
    for BJ's Blackwell GPU, so the GPU prefilter aborts. The round
    must retry its search once on CPU — original unpadded DBs, no
    --gpu, fresh result/tmp names — convertalis must read the DBs
    the successful search used, the merges must be the CPU ones, and
    both fallback log lines must be emitted."""
    calls = []
    with mock.patch.object(gp, "_Mmseqs_GPU_Search_Unavailable", False), \
            mock.patch.object(gp, "_mmseqs_run",
                              side_effect=_gpu_failing_merge_run(calls, _MERGE_HITS)):
        merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                       [list(c) for c in _MERGE_CLUSTERS],
                                       _MERGE_SEQS, 4, 2, "gpu", out, 1)
        assert gp._Mmseqs_GPU_Search_Unavailable is True
    assert merged == _MERGE_EXPECTED
    work = os.path.join(str(tmp_path), "MMseqs_Work", "Merge_Round_1")
    qdb, tdb = os.path.join(work, "QueryDB"), os.path.join(work, "TargetDB")
    assert [c[0] for c in calls] == ["createdb", "createdb", "makepaddedseqdb",
                                     "makepaddedseqdb", "search", "search",
                                     "convertalis"]
    gpu_search, cpu_search = calls[4], calls[5]
    assert gpu_search[1] == qdb + "_pad" and gpu_search[2] == tdb + "_pad"
    assert gpu_search[gpu_search.index("--gpu") + 1] == "1"
    assert cpu_search[1] == qdb and cpu_search[2] == tdb
    assert "--gpu" not in cpu_search
    assert cpu_search[3] == os.path.join(work, "ResultDB_CPU")
    convertalis = calls[6]
    assert convertalis[1] == qdb and convertalis[2] == tdb
    assert convertalis[3] == os.path.join(work, "ResultDB_CPU")
    assert any("GPU merge-round search failed" in s
               and "retrying merge round 1 on CPU" in s for s in out.written)
    assert any("GPU merge-round search disabled for this run" in s
               for s in out.written)


def test_merge_round_gpu_failure_remembered_for_later_rounds(tmp_path, out):
    """After one GPU search failure, later merge rounds of the same
    run go straight to the CPU search: no padding, no --gpu attempt,
    and the fallback is not announced a second time."""
    calls = []
    with mock.patch.object(gp, "_Mmseqs_GPU_Search_Unavailable", False), \
            mock.patch.object(gp, "_mmseqs_run",
                              side_effect=_gpu_failing_merge_run(calls, _MERGE_HITS)):
        gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                              [list(c) for c in _MERGE_CLUSTERS],
                              _MERGE_SEQS, 4, 2, "gpu", out, 1)
        calls.clear()
        out.written.clear()
        merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                       [list(c) for c in _MERGE_CLUSTERS],
                                       _MERGE_SEQS, 4, 2, "gpu", out, 2)
    assert merged == _MERGE_EXPECTED
    assert [c[0] for c in calls] == ["createdb", "createdb", "search", "convertalis"]
    assert not any("--gpu" in c for c in calls)
    assert not any(c[0] == "makepaddedseqdb" for c in calls)
    assert not any("GPU merge-round search" in s for s in out.written)


def test_merge_round_cpu_search_failure_still_raises(tmp_path):
    """The fallback must not swallow genuine CPU failures: a search
    error in CPU mode propagates as PipelineError, exactly as before."""
    def failing_run(MMseqs, Args, Log_Dir):
        if Args[0] == "search":
            raise gp.PipelineError("\nMMseqs Error. Check Logs.\n")
        return ""
    with mock.patch.object(gp, "_mmseqs_run", side_effect=failing_run):
        with pytest.raises(gp.PipelineError):
            gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                  [list(c) for c in _MERGE_CLUSTERS],
                                  _MERGE_SEQS, 4, 2, "cpu", mock.Mock(), 1)


def test_merge_round_no_multi_clusters(tmp_path):
    clusters = [[">0001000001"], [">0002000001"]]
    with mock.patch.object(gp, "_mmseqs_run",
                           side_effect=AssertionError("must not run tools")):
        merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                       clusters, {}, 2, 1, "cpu", mock.Mock(), 1)
    assert merged == clusters


# --- GPU mode resolution ----------------------------------------------------------
def test_gpu_mode_not_requested(out):
    with mock.patch.object(gp, "_cuda_available",
                           side_effect=AssertionError("must not probe")):
        assert gp.resolve_gpu_mode(False, "mmseqs", out) == "cpu"
    assert any("GPU not requested" in s for s in out.written)


def test_gpu_mode_no_cuda(out):
    with mock.patch.object(gp, "_cuda_available", return_value=False):
        assert gp.resolve_gpu_mode(True, "mmseqs", out) == "cpu"
    assert any("no CUDA device" in s for s in out.written)


def test_gpu_mode_not_capable(out):
    with mock.patch.object(gp, "_cuda_available", return_value=True), \
         mock.patch.object(gp, "_mmseqs_gpu_capable", return_value=False):
        assert gp.resolve_gpu_mode(True, "mmseqs", out) == "cpu"
    assert any("does not advertise GPU" in s for s in out.written)


def test_gpu_mode_gpu(out):
    with mock.patch.object(gp, "_cuda_available", return_value=True), \
         mock.patch.object(gp, "_mmseqs_gpu_capable", return_value=True):
        assert gp.resolve_gpu_mode(True, "mmseqs", out) == "gpu"
    assert any("compute mode: GPU" in s for s in out.written)


def test_mmseqs_gpu_capable_detection():
    with mock.patch.object(gp.subprocess, "check_output",
                           return_value="options: --gpu INT  Use GPU [0]"):
        assert gp._mmseqs_gpu_capable("mmseqs") is True
    with mock.patch.object(gp.subprocess, "check_output",
                           return_value="options: --threads INT"):
        assert gp._mmseqs_gpu_capable("mmseqs") is False
    import subprocess as sp
    with mock.patch.object(gp.subprocess, "check_output",
                           side_effect=sp.CalledProcessError(1, "mmseqs")):
        assert gp._mmseqs_gpu_capable("mmseqs") is False


def test_cuda_available():
    with mock.patch.object(gp.shutil, "which", return_value=None):
        assert gp._cuda_available() is False
    with mock.patch.object(gp.shutil, "which", return_value="/usr/bin/nvidia-smi"), \
         mock.patch.object(gp.subprocess, "check_call", return_value=0):
        assert gp._cuda_available() is True
    import subprocess as sp
    with mock.patch.object(gp.shutil, "which", return_value="/usr/bin/nvidia-smi"), \
         mock.patch.object(gp.subprocess, "check_call",
                           side_effect=sp.CalledProcessError(1, "nvidia-smi")):
        assert gp._cuda_available() is False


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
        info = gp.Run_IQTree(tree_dir, concat_dir, "iqtree2", 2, str(tmp_path),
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
            gp.Run_IQTree(str(tmp_path), str(tmp_path), "iqtree2", 1,
                          str(tmp_path), str(tmp_path), out, Seed=1)
        except gp.PipelineError as err:
            assert "IQ-TREE Error" in str(err)
        else:
            raise AssertionError("expected PipelineError")
