"""2026-12-20 (BJ's merge): on the modern engine --Fast_Phylogeny is
the quick tree mode — the two-stage IQ-TREE run whose stage 2 scores
SH-aLRT on the stage 1 tree held fixed (-te), with no UFBoot and no
second search. The method began as a separate SH-aLRT-only flag
(review round 3, 2026-12-17); BJ retired that flag and gave the
method this name, for consistency with GLIMPS v1, whose
--Fast_Phylogeny is FastTree without RAxML. A single-search variant
of the v2 flag existed for part of 2026-12-20 and was replaced the
same day; its runs refuse resume (see the manifest tests below).
IQ-TREE is mocked except in the real-tool test, which runs when
iqtree2 is on PATH.
"""
import json
import os
import shutil
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp
from test_phase7_changes import _mocked_modern_config, _resume_mocks


class _FakeIQTree:
    """Records commands; writes what each stage checks for: a --fast
    stage 1 (plain tree + alpha report), a -B stage 2 (SH-aLRT/UFBoot
    pairs), a -te stage 2 (SH-aLRT only)."""

    commands = []

    def __init__(self, cmd, **kwargs):
        type(self).commands.append(list(cmd))
        self.cmd = cmd
        self.returncode = 0

    def communicate(self):
        prefix = self.cmd[self.cmd.index("--prefix") + 1]
        if "--fast" in self.cmd:
            open(prefix + ".treefile", "w").write("((0001:0.1,0002:0.2):0.3,(0003:0.1,0004:0.2):0.3);\n")
            open(prefix + ".iqtree", "w").write("Gamma shape alpha: 0.42\n")
        elif "-B" in self.cmd:
            open(prefix + ".treefile", "w").write("((0001:0.1,0002:0.2)98/100:0.3,(0003:0.1,0004:0.2)95/99:0.3);\n")
        else:
            open(prefix + ".treefile", "w").write("((0001:0.1,0002:0.2)98.5:0.3,(0003:0.1,0004:0.2)95:0.3);\n")
        return ("", None)


def _run(tmp_path, out, fast):
    dirs = [str(tmp_path / d) for d in ("tree", "concat", "out", "logs")]
    for d in dirs:
        os.makedirs(d, exist_ok=True)
    _FakeIQTree.commands = []
    with mock.patch.object(gp.subprocess, "Popen", _FakeIQTree):
        gp.Run_IQTree(dirs[0], dirs[1], "iqtree2", 2, dirs[3], dirs[2], out, Seed=1, Fast_Phylogeny=fast)
    return _FakeIQTree.commands


# --- The two stage 2 shapes ---------------------------------------------

def test_fast_stage2_scores_shalrt_on_the_stage1_tree(tmp_path, out):
    stage2 = _run(tmp_path, out, True)[1]
    assert "-B" not in stage2 and "-t" not in stage2
    # No second search: SH-aLRT on the stage 1 tree held fixed.
    assert stage2[stage2.index("-te") + 1].endswith("IQTree_stage1_stripped.nwk")
    assert stage2[stage2.index("--alrt") + 1] == "1000"
    assert "--fast" not in stage2
    final = (tmp_path / "out" / "Final_Tree.nwk").read_text()
    assert "98.5" in final and "/" not in final


def test_default_stage2_still_searches_with_ufboot(tmp_path, out):
    stage2 = _run(tmp_path, out, False)[1]
    assert stage2[stage2.index("-B") + 1] == "1000"
    assert "-t" in stage2 and "-te" not in stage2


def test_label_check_by_scheme():
    assert gp._Tree_Has_Support_Labels("((A,B)98.5,(C,D)95);", 1)
    assert not gp._Tree_Has_Support_Labels("((A,B)98/100,(C,D)95/99);", 1)
    assert not gp._Tree_Has_Support_Labels("((A,B),(C,D));", 1)  # interrupted run
    assert gp._Tree_Has_Support_Labels("((A,B)98/100,(C,D)95/99);")
    assert not gp._Tree_Has_Support_Labels("((A,B)98.5,(C,D)95);")


def test_concordance_labels_shalrt_only():
    gcf = "(A:0.1,B:0.1,(C:0.1,D:0.1)99.1/98.3:0.05);"
    scf = "(A:0.1,B:0.1,(C:0.1,D:0.1)99.1/76:0.05);"
    assert gp._Merge_Concordance_Trees(gcf, scf, 1) == "(A:0.1,B:0.1,(C:0.1,D:0.1)99.1/98.3/76:0.05);"


@pytest.mark.skipif(shutil.which("iqtree2") is None, reason="needs iqtree2 on PATH")
def test_real_iqtree_fast_labels(tmp_path, out):
    # IQ-TREE 2 writes one SH-aLRT value per internal node without -B.
    concat = tmp_path / "concat"; concat.mkdir()
    seqs = {"0001": "MKVLAAGLLLSTAPAQAEDNKPLSRSEVLEAI", "0002": "MKVLAAGLLLSTAPAQAEDNKPLSRAEVLEAL",
            "0003": "MKVLSAGLLLATAPAQAEDNKPISRAEVIEAL", "0004": "MKILSAGLLVATAPSQAEDTKPISRAEIIEAL",
            "0005": "MRILSAGLMVATAPSQSEDTKPLSKAEIIDAL"}
    (concat / "Concatenated_Alignment.fasta").write_text("".join(">%s\n%s\n" % kv for kv in seqs.items()))
    for d in ("tree", "logs", "out"):
        (tmp_path / d).mkdir()
    gp.Run_IQTree(str(tmp_path / "tree"), str(concat), "iqtree2", 1, str(tmp_path / "logs"),
                  str(tmp_path / "out"), out, Seed=1, Fast_Phylogeny=True)
    tree = (tmp_path / "tree" / "IQTree.treefile").read_text()
    assert gp._Tree_Has_Support_Labels(tree, 1)


# --- Core_Pipeline dispatch ----------------------------------------------

def _run_recording(tmp_path, **overrides):
    calls, seen = [], {}
    mocks = _resume_mocks(calls)
    original_iqtree = mocks["Run_IQTree"]
    original_concordance = mocks["Run_Concordance"]

    def iqtree(*args, **kwargs):
        calls.append("iqtree")
        seen["iqtree_kwargs"] = kwargs
        return original_iqtree(*args, **kwargs)

    def concordance(*args, **kwargs):
        seen["Support_Fields"] = kwargs.get("Support_Fields")
        return original_concordance(*args, **kwargs)

    fasttree_full = mock.Mock(side_effect=AssertionError("FastTree must not run on modern"))
    with mock.patch.multiple(gp, **dict(mocks, Run_IQTree=iqtree,
                                         Run_FastTree_Full=fasttree_full, Run_Concordance=concordance)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, **overrides))
    return calls, seen


def test_modern_fast_phylogeny_uses_the_fixed_tree_stage2(tmp_path):
    calls, seen = _run_recording(tmp_path, Fast_Phylogeny=True)
    assert seen["iqtree_kwargs"]["Fast_Phylogeny"] is True


def test_modern_default_uses_the_searching_stage2(tmp_path):
    calls, seen = _run_recording(tmp_path)
    assert seen["iqtree_kwargs"]["Fast_Phylogeny"] is False


@pytest.mark.parametrize("extra", [{"Max_Memory": "8G"}, {"Concordance": True}])
def test_modern_fast_phylogeny_combines_with_max_memory_and_concordance(tmp_path, extra):
    calls, seen = _run_recording(tmp_path, Fast_Phylogeny=True, **extra)
    assert seen["iqtree_kwargs"]["Fast_Phylogeny"] is True
    if "Max_Memory" in extra:
        assert seen["iqtree_kwargs"]["Max_Memory"] == "8G"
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
            Run_RAxML=forbidden, Run_IQTree=forbidden)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Engine="legacy", Fast_Phylogeny=True))
    assert "fasttree_full" in calls


# --- Manifest values and the cross-era resume rules -----------------------

def test_manifest_records_the_merged_fast_method(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True))
        manifest = json.loads((tmp_path / "Run_Manifest.json").read_text())
        # The method identifier is the retired flag's, kept because the
        # method is unchanged; the flag itself is no longer recorded.
        assert manifest["fast_phylogeny"] == "iqtree-no-ufboot"
        assert "no_ufboot" not in manifest


def test_nouf_era_manifest_resumes_under_fast_phylogeny(tmp_path):
    # A run interrupted under the retired SH-aLRT-only flag recorded
    # that flag and no fast-method marker. Its method is
    # --Fast_Phylogeny now: it resumes under the flag, and is still
    # refused as a default run.
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
        manifest_path = tmp_path / "Run_Manifest.json"
        manifest = json.loads(manifest_path.read_text())
        assert manifest["fast_phylogeny"] is False and "no_ufboot" not in manifest
        manifest["no_ufboot"] = True
        manifest_path.write_text(json.dumps(manifest))
        with pytest.raises(gp.PipelineError, match="fast_phylogeny"):
            gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True))
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True, Resume=True))


def test_round6_era_manifest_resumes_under_fast_phylogeny(tmp_path):
    # The round-6 rewrite recorded the same method marker, with the
    # retired flag recorded alongside it: the marker matches, so the
    # run resumes under --Fast_Phylogeny.
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True))
        manifest_path = tmp_path / "Run_Manifest.json"
        manifest = json.loads(manifest_path.read_text())
        assert manifest["fast_phylogeny"] == "iqtree-no-ufboot"
        manifest["no_ufboot"] = True
        manifest_path.write_text(json.dumps(manifest))
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True, Resume=True))


@pytest.mark.parametrize("mutation", [{"fast_phylogeny": "iqtree-stage1"},
                                      {"fast_phylogeny": "iqtree-stage1", "no_ufboot": True}])
def test_single_run_era_manifest_refuses_resume(tmp_path, mutation):
    # The single-search variant of 2026-12-20 recorded "iqtree-stage1"
    # (with the retired flag alongside it in the second case): a
    # different tree method, refused — the retired flag's presence
    # must not reclassify it as the two-stage method.
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True))
        manifest_path = tmp_path / "Run_Manifest.json"
        manifest = json.loads(manifest_path.read_text())
        manifest.update(mutation)
        manifest_path.write_text(json.dumps(manifest))
        with pytest.raises(gp.PipelineError, match="fast_phylogeny"):
            gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True, Resume=True))


def test_fasttree_era_manifest_refuses_resume(tmp_path):
    # A run interrupted under the FastTree-era meaning (True) must not
    # be finished by the IQ-TREE fast mode.
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True))
        manifest_path = tmp_path / "Run_Manifest.json"
        manifest = json.loads(manifest_path.read_text())
        manifest["fast_phylogeny"] = True
        manifest_path.write_text(json.dumps(manifest))
        with pytest.raises(gp.PipelineError, match="fast_phylogeny"):
            gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True, Resume=True))


def test_legacy_and_flag_off_manifest_values_unchanged(tmp_path):
    assert gp._Manifest_Fast_Phylogeny(_mocked_modern_config(tmp_path)) is False
    assert gp._Manifest_Fast_Phylogeny(_mocked_modern_config(tmp_path, Engine="legacy", Fast_Phylogeny=True)) is True
    assert gp._Manifest_Fast_Phylogeny(_mocked_modern_config(tmp_path, Fast_Phylogeny=True)) == "iqtree-no-ufboot"


def test_help_describes_the_fast_modes():
    # Normalise argparse line-wrap hyphen breaks ("SH- aLRT") so the
    # assertions do not depend on where the help text happens to wrap.
    help_text = " ".join(gp.build_parser().format_help().split()).replace("- ", "-")
    assert "then SH-aLRT supports scored on that tree" in help_text
    assert "a single IQ-TREE fast search" not in help_text
