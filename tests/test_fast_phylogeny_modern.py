"""2026-12-19 (BJ's directive, later that day): on the modern engine
--Fast_Phylogeny is its own mode — a single IQ-TREE stage 1 search
(--fast) with SH-aLRT — and --No_UFBoot is a separate setting that only
removes UFBoot from the default path's stage 2. This replaces the
round-6 rewrite of the same morning, which ran the flag as
--No_UFBoot. The legacy engine keeps FastTree without RAxML."""
import json
import os
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp
from test_phase7_changes import _mocked_modern_config, _resume_mocks


# --- The fast command and the single-invocation run --------------------

def test_fast_command_shape():
    cmd = gp._IQTree_Fast_Command("iqtree2", "aln.fasta", 42, 4, "/tree/IQTree")
    assert cmd.count("iqtree2") == 1
    assert "--fast" in cmd
    assert cmd[cmd.index("--alrt") + 1] == "1000"
    assert cmd[cmd.index("-m") + 1] == "LG+F+G4"
    # --fast cannot produce UFBoot, and there is no second step at all:
    # no bootstrap flag, no fixed-tree or seed-tree flag, no alpha braces.
    assert "-B" not in cmd and "-te" not in cmd and "-t" not in cmd
    assert not any("{" in token for token in cmd)
    capped = gp._IQTree_Fast_Command("iqtree2", "aln.fasta", 42, 4, "/tree/IQTree", Max_Memory="6G")
    assert capped[capped.index("-mem") + 1] == "6G"


class _FakeIQTreeFast:
    """Records commands; a --fast run WITH --alrt writes a treefile
    carrying single SH-aLRT labels, like the real IQ-TREE."""

    commands = []

    def __init__(self, cmd, **kwargs):
        type(self).commands.append(list(cmd))
        self.cmd = cmd
        self.returncode = 0

    def communicate(self):
        prefix = self.cmd[self.cmd.index("--prefix") + 1]
        assert "--fast" in self.cmd and "--alrt" in self.cmd
        with open(prefix + ".treefile", "w") as fh:
            fh.write("((0001:0.1,0002:0.2)98.5:0.3,(0003:0.1,0004:0.2)95:0.3);\n")
        with open(prefix + ".log", "w") as fh:
            fh.write("Alignment has 4 sequences with 100 columns, 50 distinct patterns\n")
        return ("", None)


def test_fast_run_is_a_single_invocation(tmp_path, out):
    dirs = [str(tmp_path / d) for d in ("tree", "concat", "out", "logs")]
    for d in dirs:
        os.makedirs(d, exist_ok=True)
    _FakeIQTreeFast.commands = []
    with mock.patch.object(gp.subprocess, "Popen", _FakeIQTreeFast):
        info = gp.Run_IQTree_Fast(dirs[0], dirs[1], "iqtree2", 2, dirs[3], dirs[2], out, Seed=1)
    assert len(_FakeIQTreeFast.commands) == 1
    cmd = _FakeIQTreeFast.commands[0]
    assert "--fast" in cmd and "-B" not in cmd and "-te" not in cmd
    final = (tmp_path / "out" / "Final_Tree.nwk").read_text()
    assert "98.5" in final and "/" not in final  # SH-aLRT only
    assert info["Seed"] == 1 and "stage 1 only" in info["Command"]


# --- Core_Pipeline dispatch and flag independence ----------------------

def _run_recording(tmp_path, **overrides):
    calls, seen = [], {}
    mocks = _resume_mocks(calls)
    original_concordance = mocks["Run_Concordance"]

    def fast(*args, **kwargs):
        calls.append("iqtree_fast")
        seen["fast_kwargs"] = kwargs
        with open(os.path.join(kwargs.get("GLIMPSe_Output_Dir", args[5]), "Final_Tree.nwk"), "w") as fh:
            fh.write("((Alpha,Beta)90,(Gamma,Delta)90);\n")
        return {"Tool": "IQ-TREE", "Seed": 42, "Command": "fastcmd"}

    def concordance(*args, **kwargs):
        seen["Support_Fields"] = kwargs.get("Support_Fields")
        return original_concordance(*args, **kwargs)

    forbidden = mock.Mock(side_effect=AssertionError("the two-stage Run_IQTree must not run for a fast run"))
    fasttree_full = mock.Mock(side_effect=AssertionError("FastTree must not run on modern"))
    with mock.patch.multiple(gp, **dict(mocks, Run_IQTree=forbidden, Run_IQTree_Fast=fast,
                                         Run_FastTree_Full=fasttree_full, Run_Concordance=concordance)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, **overrides))
    return calls, seen


def test_modern_fast_phylogeny_runs_the_single_stage1_search(tmp_path):
    calls, seen = _run_recording(tmp_path, Fast_Phylogeny=True)
    assert "iqtree_fast" in calls and "iqtree" not in calls


@pytest.mark.parametrize("extra", [{"No_UFBoot": True}, {"Max_Memory": "8G"}, {"Concordance": True}])
def test_modern_fast_phylogeny_combines_with_the_other_iqtree_options(tmp_path, extra):
    # --No_UFBoot is a separate setting now: accepted alongside the flag
    # (it simply has no stage 2 to act on), as are --Max_Memory and
    # --Concordance.
    calls, seen = _run_recording(tmp_path, Fast_Phylogeny=True, **extra)
    assert "iqtree_fast" in calls
    if "Max_Memory" in extra:
        assert seen["fast_kwargs"]["Max_Memory"] == "8G"
    if "Concordance" in extra:
        assert "concordance" in calls
        assert seen["Support_Fields"] == 1  # the fast tree carries SH-aLRT only


def test_legacy_fast_phylogeny_still_runs_fasttree_only(tmp_path):
    calls = []
    mocks = _resume_mocks(calls)

    def recorder(name, result):
        def _fn(*args, **kwargs):
            calls.append(name)
            return result
        return _fn

    forbidden = mock.Mock(side_effect=AssertionError("IQ-TREE must not run for legacy --Fast_Phylogeny"))
    with mock.patch.multiple(gp, **dict(
            mocks,
            ClusterCoreProts=recorder("cluster", ([[">0001000001"]], {">0001000001": "ACD"})),
            Create_Trimmed_Alignments=recorder("trim", None),
            Run_FastTree_Full=recorder("fasttree_full", None),
            Run_RAxML=forbidden, Run_IQTree=forbidden, Run_IQTree_Fast=forbidden)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Engine="legacy", Fast_Phylogeny=True))
    assert "fasttree_full" in calls


# --- Manifest values and the migration refusals -------------------------

def test_manifest_records_the_stage1_mode_and_both_flags_as_passed(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **dict(_resume_mocks(calls),
                                        Run_IQTree_Fast=lambda *a, **k: {"Tool": "IQ-TREE", "Seed": 42,
                                                                         "Command": "fastcmd"})):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True, No_UFBoot=True))
        manifest = json.loads((tmp_path / "Run_Manifest.json").read_text())
        assert manifest["fast_phylogeny"] == "iqtree-stage1"
        assert manifest["no_ufboot"] is True  # recorded as passed; it just has no stage 2 here


@pytest.mark.parametrize("stored", ["iqtree-no-ufboot", True])
def test_manifest_refuses_resuming_earlier_fast_modes(tmp_path, stored):
    # A run interrupted under the round-6 meaning ("iqtree-no-ufboot")
    # or the FastTree era (True) must not be finished by this mode.
    calls = []
    with mock.patch.multiple(gp, **dict(_resume_mocks(calls),
                                        Run_IQTree_Fast=lambda *a, **k: {"Tool": "IQ-TREE", "Seed": 42,
                                                                         "Command": "fastcmd"})):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True))
        manifest_path = tmp_path / "Run_Manifest.json"
        manifest = json.loads(manifest_path.read_text())
        assert manifest["fast_phylogeny"] == "iqtree-stage1"
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True, Resume=True))
        manifest["fast_phylogeny"] = stored
        manifest_path.write_text(json.dumps(manifest))
        with pytest.raises(gp.PipelineError, match="fast_phylogeny"):
            gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True, Resume=True))


def test_legacy_and_flag_off_manifest_values_unchanged(tmp_path):
    assert gp._Manifest_Fast_Phylogeny(_mocked_modern_config(tmp_path)) is False
    assert gp._Manifest_Fast_Phylogeny(_mocked_modern_config(tmp_path, Engine="legacy", Fast_Phylogeny=True)) is True


def test_help_describes_both_engines():
    help_text = " ".join(gp.build_parser().format_help().split())
    assert "GLIMPS v2: a single IQ-TREE fast search" in help_text
    assert "the same as --No_UFBoot" not in help_text
