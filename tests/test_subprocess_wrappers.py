"""External-tool wrapper tests — subprocess is mocked throughout.

No real binary in Dependencies/ (or anywhere else) is ever executed.
Assertions encode the legacy behaviour: exact command lists, and the
legacy error handling (some wrappers returned an error string; the ones
that used to sys.exit now raise PipelineError — Phase 2, same messages).
"""
import os
import subprocess
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp


def cpe(cmd, output="boom"):
    return subprocess.CalledProcessError(1, cmd, output=output)


# --- CD-HIT ---------------------------------------------------------------
def test_cdhit_success_command_and_log(tmp_path, out):
    with mock.patch.object(gp.subprocess, "check_output", return_value="cdhit-ok") as m:
        gp.CDHIT_Subprocess("cd-hit", str(tmp_path), out, "in.fa", "out.fa", "0.9", "5")
    assert m.call_args[0][0] == ["cd-hit", "-i", "in.fa", "-o", "out.fa",
                                  "-c", "0.9", "-n", "5", "-s", "0.5",
                                  "-M", "0", "-T", "1"]
    assert m.call_args[1].get("text") is True
    assert (tmp_path / "CDHIT.txt").read_text() == "cdhit-ok"


def test_cdhit_called_process_error_raises(tmp_path, out):
    # Phase 2: was sys.exit(); now PipelineError with the same message.
    with mock.patch.object(gp.subprocess, "check_output", side_effect=cpe(["cd-hit"])):
        with pytest.raises(gp.PipelineError, match="CD-HIT Error"):
            gp.CDHIT_Subprocess("cd-hit", str(tmp_path), out, "i", "o", "0.9", "5")
    assert "boom" in (tmp_path / "CDHIT.txt").read_text()


def test_cdhit_oserror_raises(tmp_path, out):
    with mock.patch.object(gp.subprocess, "check_output",
                           side_effect=OSError(2, "missing binary")):
        with pytest.raises(gp.PipelineError, match="CD-HIT Error"):
            gp.CDHIT_Subprocess("cd-hit", str(tmp_path), out, "i", "o", "0.9", "5")


# --- HMMER: hmmbuild / hmmsearch / jackhmmer ------------------------------
def test_hmmbuild_success_command(tmp_path, out):
    with mock.patch.object(gp.subprocess, "check_output", return_value="hb-ok") as m:
        result = gp.Run_HMMBUILD(str(tmp_path), "Fam.fasta", "hmmbuild", out)
    assert result == "hb-ok"
    assert m.call_args[0][0] == ["hmmbuild", "--cpu", "1",
                                 os.path.join(str(tmp_path), "Fam"),
                                 os.path.join(str(tmp_path), "Fam.fasta")]


def test_hmmbuild_error_returns_string_no_exit(tmp_path, out):
    # Legacy: HMMBUILD errors are reported but do NOT exit; the returned
    # string accumulates the command/error text.
    with mock.patch.object(gp.subprocess, "check_output", side_effect=cpe(["hmmbuild"])):
        result = gp.Run_HMMBUILD(str(tmp_path), "Fam.fasta", "hmmbuild", out)
    assert "Command:" in result and "boom" in result
    assert any("HMMBUILD Error" in e for e in out.errors)


def test_hmmsearch_success_command_and_tuple(tmp_path, out):
    with mock.patch.object(gp.subprocess, "check_output", return_value="hs-ok") as m:
        result = gp.Run_HMMSEARCH(str(tmp_path), "Fam", 3, str(tmp_path), "reps.fa", "hmmsearch", out)
    assert result == (3, "hs-ok")
    assert m.call_args[0][0] == ["hmmsearch", "-E", "1e-5", "--incE", "1e-20",
                                 "--noali", "--cpu", "1",
                                 os.path.join(str(tmp_path), "Fam"),
                                 os.path.join(str(tmp_path), "reps.fa")]


def test_jackhmmer_command_and_empty_output(tmp_path, out):
    with mock.patch.object(gp.subprocess, "check_output", return_value="") as m:
        result = gp.Run_JACKHMMER([], "targets.fa", "all.fa", "jackhmmer", str(tmp_path), out)
    assert result == {}
    assert m.call_args[0][0] == ["jackhmmer", "-E", "1e-5", "--incE", "1e-20",
                                  "--noali", "targets.fa", "all.fa"]
    assert (tmp_path / "JACKHMMER.txt").exists()


def test_marker_hmmsearch_commands_and_empty_output(tmp_path, out):
    # Marker mode makes two searches, as GTDB-Tk does: TIGRFAM
    # profiles at --cut_nc, Pfam profiles at --cut_ga. The former
    # blanket -E/--incE threshold is gone.
    marker_file = tmp_path / "markers.hmm"
    marker_file.write_text(
        "HMMER3/f\nNAME  PfamMarker\nACC   PF00001.1\n//\n"
        "HMMER3/f\nNAME  TigrMarker\nACC   TIGR00001\n//\n")
    with mock.patch.object(gp.subprocess, "check_output", return_value="") as m:
        result = gp.Marker_HMMSEARCH(
            ["PfamMarker", "TigrMarker"], str(marker_file), "all.fa",
            "hmmsearch", str(tmp_path), out)
    assert result == {"PfamMarker": [], "TigrMarker": []}
    assert [call[0][0] for call in m.call_args_list] == [
        ["hmmsearch", "--cut_nc", "--noali",
         str(tmp_path / "markers.tigrfam.hmm"), "all.fa"],
        ["hmmsearch", "--cut_ga", "--noali",
         str(tmp_path / "markers.pfam.hmm"), "all.fa"],
    ]


# --- MAFFT (Phase 3 item 5b; formerly Clustal Omega) -----------------------
def test_align_proteins_success_command(tmp_path, out):
    with mock.patch.object(gp.subprocess, "check_output", return_value=">a\nACDE\n") as m:
        result = gp.Align_Proteins(str(tmp_path), "Fam.fasta", str(tmp_path),
                                   "mafft", 1, True, out)
    # MAFFT's stdout is the alignment: Align_Proteins writes it to the
    # alignment file and returns an empty log string on success.
    assert result == ""
    assert m.call_args[0][0] == ["mafft", "--auto", "--anysymbol", "--thread", "1",
                                 os.path.join(str(tmp_path), "Fam.fasta")]
    assert (tmp_path / "Fam.fasta").read_text() == ">a\nACDE\n"


def test_align_proteins_skips_unsupported_extension(tmp_path, out):
    with mock.patch.object(gp.subprocess, "check_output") as m:
        result = gp.Align_Proteins(str(tmp_path), "Fam.txt", str(tmp_path),
                                   "mafft", 1, True, out)
    m.assert_not_called()
    assert result == ""


def test_align_proteins_error_returns_string(tmp_path, out):
    with mock.patch.object(gp.subprocess, "check_output", side_effect=cpe(["mafft"])):
        result = gp.Align_Proteins(str(tmp_path), "Fam.fasta", str(tmp_path),
                                   "mafft", 1, True, out)
    assert "boom" in result


# --- trimAl ----------------------------------------------------------------
def test_create_trimmed_alignments_call_args(tmp_path, out):
    with mock.patch.object(gp.subprocess, "call", return_value=0) as m:
        gp.Create_Trimmed_Alignments(str(tmp_path), ["Fam.fasta"], "trimal", False, out)
    assert m.call_args[0][0] == ["trimal", "-in", os.path.join(str(tmp_path), "Fam.fasta"),
                                 "-out", os.path.join(str(tmp_path), "Trimmed_Fam.fasta"),
                                 "-automated1"]


def test_create_trimmed_alignments_polymorphic_removes_invariants(tmp_path, out):
    # Exercises the Python 3 fix: Align_In_Keys = list(Align_In.keys()).
    (tmp_path / "Trimmed_Fam.fasta").write_text(">0001\nACDE\n>0002\nACDF\n")
    with mock.patch.object(gp.subprocess, "call", return_value=0):
        gp.Create_Trimmed_Alignments(str(tmp_path), ["Fam.fasta"], "trimal", True, out)
    # Positions 0-2 are invariant (A, C, D in both) and are removed.
    assert (tmp_path / "Trimmed_Fam.fasta").read_text() == ">0001\nE\n>0002\nF\n"


def test_create_weighted_alignments_mocked(tmp_path, out):
    (tmp_path / "Fam.fasta").write_text(">s1\nAB\n")
    # Two column scores: 0.0 -> repeat x1, 1.0 -> repeat x10 (round(9*score+1)).
    trimal_out = "header\n\t\tcol\t0.0\n\t\tcol\t1.0\n"
    with mock.patch.object(gp.subprocess, "check_output", return_value=trimal_out) as m:
        length = gp.Create_Weighted_Alignments(str(tmp_path), ["Fam.fasta"], "trimal", out)
    assert m.call_args[1].get("text") is True
    assert length == 2
    assert (tmp_path / "Weighted_Fam.fasta").read_text() == ">s1\n" + "A" + "B" * 10 + "\n"


# --- FastTree ---------------------------------------------------------------
class FakePopen:
    # returncode included since the 2026-12-16 fix: the tree wrappers
    # inspect it, so the double must model a successful process fully.
    returncode = 0

    def __init__(self, cmd, **kwargs):
        self.cmd = cmd
        self.kwargs = kwargs

    def communicate(self):
        return ("ft-out", None)


def test_run_fasttree_success(tmp_path, out):
    tree_dir = tmp_path / "tree"; log_dir = tmp_path / "logs"
    tree_dir.mkdir(); log_dir.mkdir()
    (tree_dir / "FastTree.nwk").write_text("(a,b);\n")  # non-empty: success check
    with mock.patch.object(gp.subprocess, "Popen", FakePopen):
        gp.Run_FastTree(str(tree_dir), str(tmp_path), "fasttree", str(log_dir), out)
    assert (log_dir / "FastTree.txt").read_text() == "ft-out"


def test_run_fasttree_passes_threads_via_omp_env(tmp_path, out):
    # Phase 6 FastTreeMP switch: the OpenMP build takes its thread
    # count from OMP_NUM_THREADS, so Run_FastTree must put the run's
    # thread count into the child environment.
    tree_dir = tmp_path / "tree"; log_dir = tmp_path / "logs"
    tree_dir.mkdir(); log_dir.mkdir()
    (tree_dir / "FastTree.nwk").write_text("(a,b);\n")
    captured = {}

    class CapturingPopen(FakePopen):
        def __init__(self, cmd, **kwargs):
            super().__init__(cmd, **kwargs)
            captured.update(kwargs)

    with mock.patch.object(gp.subprocess, "Popen", CapturingPopen):
        gp.Run_FastTree(str(tree_dir), str(tmp_path), "FastTreeMP", str(log_dir), out, Threads=4)
    assert captured["env"]["OMP_NUM_THREADS"] == "4"
    captured.clear()
    with mock.patch.object(gp.subprocess, "Popen", CapturingPopen):
        gp.Run_FastTree(str(tree_dir), str(tmp_path), "FastTreeMP", str(log_dir), out)
    # Without a thread count, no override is forced: the child simply
    # inherits the current environment.
    assert captured["env"] == dict(os.environ)


def test_run_fasttree_empty_tree_raises(tmp_path, out):
    tree_dir = tmp_path / "tree"; log_dir = tmp_path / "logs"
    tree_dir.mkdir(); log_dir.mkdir()
    (tree_dir / "FastTree.nwk").write_text("")
    with mock.patch.object(gp.subprocess, "Popen", FakePopen):
        with pytest.raises(gp.PipelineError, match="FastTree Error"):
            gp.Run_FastTree(str(tree_dir), str(tmp_path), "fasttree", str(log_dir), out)


def test_run_fasttree_full_copies_when_no_dendropy(tmp_path, out):
    # The test venv has no dendropy, so the legacy fallback copies the tree.
    tree_dir = tmp_path / "tree"; log_dir = tmp_path / "logs"; out_dir = tmp_path / "final"
    tree_dir.mkdir(); log_dir.mkdir(); out_dir.mkdir()
    (tree_dir / "FastTree.nwk").write_text("(a,b);\n")
    with mock.patch.object(gp.subprocess, "Popen", FakePopen):
        gp.Run_FastTree_Full(str(tree_dir), str(tmp_path), "fasttree",
                             str(log_dir), out, str(out_dir))
    assert (out_dir / "Final_Tree.nwk").read_text() == "(a,b);\n"


# --- RAxML ------------------------------------------------------------------
def test_run_raxml_mocked(tmp_path, out):
    tree_dir = tmp_path / "tree"; log_dir = tmp_path / "logs"; out_dir = tmp_path / "final"
    tree_dir.mkdir(); log_dir.mkdir(); out_dir.mkdir()
    (tmp_path / "Concatenated_Alignment.fasta").write_text(">a\nAA\n")
    (tree_dir / "RAxML_result.ML").write_text("(a,b);\n")       # skips the wait loop
    (tree_dir / "RAxML_fastTreeSH_Support.SH").write_text("(a,b):0.9;\n")
    popen_cmds = []

    class RaxmlPopen(FakePopen):
        def __init__(self, cmd, **kwargs):
            super().__init__(cmd, **kwargs)
            popen_cmds.append(cmd)

    with mock.patch.object(gp.subprocess, "Popen", RaxmlPopen), \
         mock.patch.object(gp.subprocess, "check_output", return_value="sh-out") as co:
        gp.Run_RAxML(str(tree_dir), str(tmp_path), "raxml", 2,
                     str(log_dir), str(out_dir), out)
    cmd = popen_cmds[0]
    assert cmd[:5] == ["raxml", "-f", "d", "-F", "-T"]
    assert cmd[5] == "2"
    assert cmd[6:9] == ["-m", "PROTCATLG", "-n"]
    # No seed passed: legacy random draws, asserted for shape only; the
    # values are now returned/logged (Phase 2) instead of being lost.
    assert cmd[cmd.index("-p") + 1].isdigit()
    assert co.call_args[0][0][1:3] == ["-f", "J"]
    log = (log_dir / "RAxML.txt").read_text()
    assert "ft-out" in log and "sh-out" in log
    # No dendropy in the test venv -> SH tree copied as the final tree.
    assert (out_dir / "Final_Tree.nwk").read_text() == "(a,b):0.9;\n"


def test_run_raxml_with_seed_is_exact_and_logged(tmp_path, out):
    # Phase 2: a supplied seed is used verbatim for BOTH RAxML searches,
    # and the seeds + full command lines are returned and written to the
    # RAxML log so the run can be reproduced.
    tree_dir = tmp_path / "tree"; log_dir = tmp_path / "logs"; out_dir = tmp_path / "final"
    tree_dir.mkdir(); log_dir.mkdir(); out_dir.mkdir()
    (tmp_path / "Concatenated_Alignment.fasta").write_text(">a\nAA\n")
    (tree_dir / "RAxML_result.ML").write_text("(a,b);\n")
    (tree_dir / "RAxML_fastTreeSH_Support.SH").write_text("(a,b):0.9;\n")
    popen_cmds = []

    class RaxmlPopen(FakePopen):
        def __init__(self, cmd, **kwargs):
            super().__init__(cmd, **kwargs)
            popen_cmds.append(cmd)

    with mock.patch.object(gp.subprocess, "Popen", RaxmlPopen), \
         mock.patch.object(gp.subprocess, "check_output", return_value="sh-out") as co:
        info = gp.Run_RAxML(str(tree_dir), str(tmp_path), "raxml", 2,
                            str(log_dir), str(out_dir), out, Seed=12345)
    ml_cmd = popen_cmds[0]
    sh_cmd = co.call_args[0][0]
    assert ml_cmd[ml_cmd.index("-p") + 1] == "12345"
    assert sh_cmd[sh_cmd.index("-p") + 1] == "12345"
    assert info["Seed_ML"] == 12345 and info["Seed_SH"] == 12345
    assert info["Command_ML"] == " ".join(ml_cmd)
    assert info["Command_SH"] == " ".join(sh_cmd)
    log = (log_dir / "RAxML.txt").read_text()
    assert "RAxML ML command: " + " ".join(ml_cmd) in log
    assert "RAxML SH command: " + " ".join(sh_cmd) in log


# --- Failures that used to be logged and then ignored ---------------------
@pytest.mark.parametrize("failing", ["Run_HMMBUILD", "Run_HMMSEARCH"])
def test_failed_hmmer_job_stops_family_finding(tmp_path, out, failing, monkeypatch):
    """One failed profile build or search stops the run; its family
    would otherwise stay split with only a line in the log."""
    genomes, alignments, logs = (tmp_path / d for d in ("g", "a", "l"))
    for d in (genomes, alignments, logs):
        d.mkdir()
    (alignments / "Protein_Family_1.fasta").write_text(">0001000001\nMK\n>0002000001\nMK\n")
    clusters = [[">0001000001", ">0002000001"]]

    class InlinePool:
        def __init__(self, *a):
            pass

        def apply_async(self, f, args):
            value = getattr(gp, f.__name__)(*args)
            return mock.Mock(get=lambda: value)

        close = join = lambda self: None

    def check_output(cmd, **kw):
        if cmd[0] == {"Run_HMMBUILD": "hmmbuild", "Run_HMMSEARCH": "hmmsearch"}[failing]:
            raise cpe(cmd)
        return "# output"

    monkeypatch.setattr(gp.multiprocessing, "Pool", InlinePool)
    monkeypatch.setattr(gp.subprocess, "check_output", check_output)
    with pytest.raises(gp.PipelineError, match="Error: failed for 1 protein family"):
        gp.HMM_Clustering(str(genomes), str(alignments), "hmmbuild", "hmmsearch",
                          clusters, clusters, str(logs), "reps", 1, out)


def test_failed_trimal_stops_the_run(tmp_path, out):
    """trimAl's exit status was never looked at, so a failed family
    dropped out of the supermatrix. (An alignment trimmed to nothing
    exits 0 and is still accepted.)"""
    with pytest.raises(gp.PipelineError, match="TrimAl Error"):
        gp.Create_Trimmed_Alignments(str(tmp_path), ["Fam.fasta"], "false", False, out)
    gp.Create_Trimmed_Alignments(str(tmp_path), ["Fam.fasta"], "true", False, out)


def test_failed_jackhmmer_and_marker_search_stop_the_run(tmp_path, out, monkeypatch):
    monkeypatch.setattr(gp, "_Split_Marker_Profiles", lambda *a: [("--cut_ga", "p.hmm")])
    with mock.patch.object(gp.subprocess, "check_output", side_effect=cpe(["x"])):
        with pytest.raises(gp.PipelineError, match="JACKHMMER Error"):
            gp.Run_JACKHMMER([], "t.fa", "all.fa", "jackhmmer", str(tmp_path), out)
        with pytest.raises(gp.PipelineError, match="HMMSEARCH Error"):
            gp.Marker_HMMSEARCH(["M1"], "m.hmm", "all.fa", "hmmsearch", str(tmp_path), out)
