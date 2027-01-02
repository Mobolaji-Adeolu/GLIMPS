"""Review fixes (2026-12-17) to Phase 7 --resume.

1. The IQ-TREE tree stage resumes per stage: a completed stage 1 is
   reused and an interrupted stage 2 is CONTINUED from IQ-TREE's own
   checkpoint (no -redo), instead of both stages being deleted and
   rerun from scratch.
2. Concordance is its own stage: a concordance failure no longer
   discards a finished IQ-TREE run.
3. Re-executing a stage invalidates the markers of every later stage.
4. A changed tool binary is reported on resume but does not block it.

IQ-TREE is mocked, following the suite's standing pattern.
"""
import json
import os
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp
from test_phase7_changes import _mocked_modern_config, _resume_mocks


LABELLED = "((0001:0.1,0002:0.2)98/100:0.3,(0003:0.1,0004:0.2)95/99:0.3);\n"


class _FakeIQTree:
    """Stage 1 (--fast) writes a treefile and report; stage 2 writes a
    labelled treefile. With finished_checkpoint=True, a stage 2 call
    WITHOUT -redo behaves like IQ-TREE 2.3.6 on a finished checkpoint:
    exit code 2 and the 'successfully finished' message, no output."""

    commands = []
    finished_checkpoint = False

    def __init__(self, cmd, **kwargs):
        type(self).commands.append(list(cmd))
        self.cmd = cmd
        self.returncode = 0

    def communicate(self):
        prefix = self.cmd[self.cmd.index("--prefix") + 1]
        if "--fast" in self.cmd:
            with open(prefix + ".treefile", "w") as fh:
                fh.write("((0001:0.1,0002:0.2)98:0.3,(0003:0.1,0004:0.2)95:0.3);\n")
            with open(prefix + ".iqtree", "w") as fh:
                fh.write("Gamma shape alpha: 0.42\n")
            return ("stage1", None)
        if type(self).finished_checkpoint and "-redo" not in self.cmd:
            self.returncode = 2
            return ("Checkpoint (" + prefix + ".ckp.gz) indicates that a previous run "
                    "successfully finished\n", None)
        with open(prefix + ".treefile", "w") as fh:
            fh.write(LABELLED)
        return ("stage2", None)


def _dirs(tmp_path):
    tree_dir, concat_dir, out_dir, log_dir = (str(tmp_path / d) for d in ("tree", "concat", "out", "logs"))
    for d in (tree_dir, concat_dir, out_dir, log_dir):
        os.makedirs(d, exist_ok=True)
    return tree_dir, concat_dir, out_dir, log_dir


def _run(tmp_path, out, tracker, resume, seed=42):
    tree_dir, concat_dir, out_dir, log_dir = _dirs(tmp_path)
    _FakeIQTree.commands = []
    with mock.patch.object(gp.subprocess, "Popen", _FakeIQTree):
        info = gp.Run_IQTree(tree_dir, concat_dir, "iqtree3", 2, log_dir, out_dir, out,
                             Seed=seed, Tracker=tracker, Resume=resume)
    return info, tree_dir


@pytest.fixture(autouse=True)
def _reset_fake():
    _FakeIQTree.finished_checkpoint = False
    yield
    _FakeIQTree.finished_checkpoint = False


def test_invalidate_from_removes_stage_and_later_markers(tmp_path):
    tracker = gp._StageTracker(str(tmp_path))
    for stage in gp._StageTracker.ORDER:
        tracker.Mark(stage, {})
    tracker.Invalidate_From("iqtree_stage1")
    remaining = {stage for stage in gp._StageTracker.ORDER if tracker.Read(stage) is not None}
    assert remaining == {"input_processing", "family_identification", "alignment",
                         "filtering_concatenation"}


def test_both_stages_write_markers(tmp_path, out):
    tracker = gp._StageTracker(str(tmp_path / "logs"))
    _run(tmp_path, out, tracker, resume=False)
    stage1 = tracker.Read("iqtree_stage1")
    assert stage1["alpha"] == "0.42" and stage1["seed"] == 42
    assert tracker.Read("iqtree_stage2") is not None


def test_interrupted_stage2_continues_from_checkpoint(tmp_path, out):
    tracker = gp._StageTracker(str(tmp_path / "logs"))
    _, tree_dir = _run(tmp_path, out, tracker, resume=False, seed=None)
    seed_used = tracker.Read("iqtree_stage1")["seed"]
    # Simulate a kill during stage 2: no stage 2 marker, a checkpoint
    # and a supportless treefile on disk.
    os.remove(os.path.join(str(tmp_path / "logs"), "Stage_Markers", "iqtree_stage2.json"))
    with open(os.path.join(tree_dir, "IQTree.ckp.gz"), "w") as fh:
        fh.write("checkpoint")
    with open(os.path.join(tree_dir, "IQTree.treefile"), "w") as fh:
        fh.write("((0001,0002),(0003,0004));\n")
    info, _ = _run(tmp_path, out, tracker, resume=True, seed=None)
    assert len(_FakeIQTree.commands) == 1  # stage 1 not rerun
    cmd = _FakeIQTree.commands[0]
    assert "-B" in cmd and "-redo" not in cmd  # IQ-TREE continues its checkpoint
    # The random seed drawn by the interrupted attempt is reused, so the
    # continued run matches the checkpoint.
    assert cmd[cmd.index("--seed") + 1] == str(seed_used)
    assert info["Seed"] == seed_used
    assert tracker.Read("iqtree_stage2") is not None


def test_stage1_rerun_discards_stage2_checkpoint(tmp_path, out):
    tracker = gp._StageTracker(str(tmp_path / "logs"))
    tree_dir, *_ = _dirs(tmp_path)
    with open(os.path.join(tree_dir, "IQTree.ckp.gz"), "w") as fh:
        fh.write("stale checkpoint from an older stage 1 tree")
    _run(tmp_path, out, tracker, resume=True)  # no stage 1 marker
    assert len(_FakeIQTree.commands) == 2
    assert "-redo" in _FakeIQTree.commands[1]
    assert not os.path.exists(os.path.join(tree_dir, "IQTree.ckp.gz"))


def test_finished_checkpoint_is_accepted(tmp_path, out):
    tracker = gp._StageTracker(str(tmp_path / "logs"))
    _, tree_dir = _run(tmp_path, out, tracker, resume=False)
    # Stage 2 finished but the run died before its marker was written.
    os.remove(os.path.join(str(tmp_path / "logs"), "Stage_Markers", "iqtree_stage2.json"))
    with open(os.path.join(tree_dir, "IQTree.ckp.gz"), "w") as fh:
        fh.write("finished checkpoint")
    _FakeIQTree.finished_checkpoint = True
    _run(tmp_path, out, tracker, resume=True)
    assert tracker.Read("iqtree_stage2") is not None
    with open(os.path.join(str(tmp_path / "out"), "Final_Tree.nwk")) as fh:
        assert "/" in fh.read()


def test_finished_checkpoint_without_labels_still_fails(tmp_path, out):
    tracker = gp._StageTracker(str(tmp_path / "logs"))
    _, tree_dir = _run(tmp_path, out, tracker, resume=False)
    os.remove(os.path.join(str(tmp_path / "logs"), "Stage_Markers", "iqtree_stage2.json"))
    with open(os.path.join(tree_dir, "IQTree.ckp.gz"), "w") as fh:
        fh.write("finished checkpoint")
    with open(os.path.join(tree_dir, "IQTree.treefile"), "w") as fh:
        fh.write("((0001,0002),(0003,0004));\n")
    _FakeIQTree.finished_checkpoint = True
    with pytest.raises(gp.PipelineError, match="no SH-aLRT/UFBoot"):
        _run(tmp_path, out, tracker, resume=True)


def test_concordance_failure_keeps_the_finished_tree(tmp_path):
    calls = []
    mocks = _resume_mocks(calls)

    def failing_concordance(*args, **kwargs):
        calls.append("concordance")
        raise gp.PipelineError("simulated concordance failure")

    with mock.patch.multiple(gp, **dict(mocks, Run_Concordance=failing_concordance)):
        with pytest.raises(gp.PipelineError, match="simulated concordance"):
            gp.Core_Pipeline(_mocked_modern_config(tmp_path, Concordance=True))
    assert (tmp_path / "logs" / "Stage_Markers" / "tree.json").exists()
    calls.clear()
    with mock.patch.multiple(gp, **mocks):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Concordance=True, Resume=True))
    assert "iqtree" not in calls  # the finished tree is reused
    assert "concordance" in calls


def test_rerun_stage_invalidates_later_markers(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
        # A family file disappears: the family stage reruns, so the
        # alignment, concatenation and tree built from the old family
        # set must be rebuilt too.
        os.remove(tmp_path / "proteins" / "Protein_Family_1.fasta")
        calls.clear()
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True))
    for stage in ("filter", "align", "concat", "iqtree"):
        assert stage in calls


def test_changed_tool_warns_but_resumes(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
        manifest_path = tmp_path / "Run_Manifest.json"
        manifest = json.loads(manifest_path.read_text())
        manifest["tools"]["MAFFT"] = ["/old/mafft", 1, 1]
        manifest_path.write_text(json.dumps(manifest))
        calls.clear()
        written = []
        with mock.patch.object(gp.GLIMPS_Writer, "write", lambda self, s: written.append(s)):
            gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True))
    assert any("tools changed" in line and "MAFFT" in line for line in written)
    assert "align" not in calls  # resume proceeded


def test_resume_log_explains_partial_total(tmp_path):
    calls = []
    mocks = _resume_mocks(calls)
    mocks.pop("GLIMPSe_log")
    with mock.patch.multiple(gp, **mocks):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True))
    log = (tmp_path / "logs" / "Pipeline Log.txt").read_text()
    assert "Resumed run" in log


def test_concordance_reads_alignments_already_renamed_to_genome_names(tmp_path, out):
    # After a completed run the output step has renamed alignment headers
    # from protein IDs to genome names; a resumed concordance rerun must
    # still find the families.
    genomes = {"0001": "Alpha", "0002": "Beta", "0003": "Gamma", "0004": "Delta"}
    alignment_dir = tmp_path / "alignments"; alignment_dir.mkdir()
    tree_dir = tmp_path / "trees"; tree_dir.mkdir()
    (alignment_dir / "Protein_Family_1.fasta").write_text(
        "".join(">%s\nACDEFG\n" % name for name in genomes.values()))
    jobs = []

    def fake_pool(threads):
        pool = mock.Mock()
        pool.map.side_effect = lambda fn, js: (jobs.extend(js), [False] * len(js))[1]
        return pool

    with mock.patch.object(gp.multiprocessing, "Pool", fake_pool):
        with pytest.raises(gp.PipelineError, match="every gene tree build failed"):
            gp.Run_Concordance(str(tree_dir), str(tmp_path), str(alignment_dir),
                               ["Protein_Family_1.fasta"], genomes, "FastTreeMP", "iqtree3",
                               1, str(tmp_path), out, Use_Raw=True)
    assert len(jobs) == 1  # the family was found (not "no family in >= 4 genomes")


# --- Alignments left behind by an interrupted run -----------------------------

PROTEINS = ">0001000001\nMKVLAA\n>0002000001\nMKLAA\n>0003000001\nMKVLA\n"
ALIGNED = ">0001000001\nMKV\nLAA\n>0002000001\nMK-\nLAA\n>0003000001\nMKV\nLA-\n"


@pytest.mark.parametrize("text, complete", [
    (ALIGNED, True),
    (ALIGNED.lower(), True),                                # residue case is not a difference
    ("", False),                                            # nothing reached the disk
    (ALIGNED[:ALIGNED.index(">0003")], False),              # cut between two proteins
    (ALIGNED[:-6], False),                                  # cut inside a protein
    (ALIGNED[:ALIGNED.index(">0003") + 5], False),          # cut inside a header
    (ALIGNED.replace("0003000001", "0004000001"), False),   # another family's alignment
    ("\0" * 40, False),                                     # blank blocks after a power cut
])
def test_incomplete_alignments_are_removed_on_resume(tmp_path, out, text, complete):
    proteins, alignments = tmp_path / "proteins", tmp_path / "alignments"
    proteins.mkdir(), alignments.mkdir()
    (proteins / "Protein_Family_1.fasta").write_text(PROTEINS)
    (alignments / "Protein_Family_1.fasta").write_text(text)
    (alignments / "Trimmed_Protein_Family_1.fasta").write_text("not an alignment to check")
    gp.Remove_Incomplete_Alignments(str(proteins), str(alignments), out)
    assert (alignments / "Protein_Family_1.fasta").exists() == complete
    assert (alignments / "Trimmed_Protein_Family_1.fasta").exists()


def _interrupt(tmp_path, stage):
    """A finished mocked run with one stage's marker removed."""
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
    (tmp_path / "logs" / "Stage_Markers" / (stage + ".json")).unlink()


@pytest.mark.parametrize("stage, cleared", [("family_identification", True), ("alignment", False)])
def test_rerunning_family_identification_clears_old_alignments(tmp_path, stage, cleared):
    # v1 renumbers families between rounds, so an alignment or profile
    # kept from the interrupted attempt could belong to another family.
    _interrupt(tmp_path, stage)
    (aligned,) = [os.path.join(folder, "Protein_Family_1.fasta") for folder, _, files in os.walk(tmp_path)
                  if "Protein_Family_1.fasta" in files and "align" in os.path.basename(folder).lower()]
    leftovers = [os.path.join(os.path.dirname(aligned), name) for name in ("Protein_Family_99.fasta", "Protein_Family_99")]
    for path in leftovers:
        with open(path, "w") as handle:
            handle.write(">0001000001\nACD\n")
    with mock.patch.multiple(gp, **_resume_mocks([])):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True))
    assert [os.path.exists(path) for path in leftovers] == [not cleared] * 2
    assert os.path.exists(aligned)
