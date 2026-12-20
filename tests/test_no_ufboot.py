"""Review round 3 (2026-12-17): --No_UFBoot drops the ultrafast
bootstrap from the IQ-TREE support search (SH-aLRT only), for large
trees. IQ-TREE is mocked; a real-tool test runs when iqtree2 is on PATH.
"""
import json
import os
import shutil
import subprocess
import sys
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp
from test_phase7_changes import _mocked_modern_config, _resume_mocks


class _FakeIQTree:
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


def _run(tmp_path, out, no_ufboot):
    dirs = [str(tmp_path / d) for d in ("tree", "concat", "out", "logs")]
    for d in dirs:
        os.makedirs(d, exist_ok=True)
    _FakeIQTree.commands = []
    with mock.patch.object(gp.subprocess, "Popen", _FakeIQTree):
        gp.Run_IQTree(dirs[0], dirs[1], "iqtree2", 2, dirs[3], dirs[2], out, Seed=1, No_UFBoot=no_ufboot)
    return _FakeIQTree.commands


def test_stage2_scores_shalrt_on_the_stage1_tree(tmp_path, out):
    stage2 = _run(tmp_path, out, True)[1]
    assert "-B" not in stage2 and "-t" not in stage2
    # No second search: SH-aLRT on the stage 1 tree held fixed.
    assert stage2[stage2.index("-te") + 1].endswith("IQTree_stage1_stripped.nwk")
    assert stage2[stage2.index("--alrt") + 1] == "1000"
    assert "--fast" not in stage2
    final = (tmp_path / "out" / "Final_Tree.nwk").read_text()
    assert "98.5" in final and "/" not in final


def test_default_still_runs_ufboot(tmp_path, out):
    stage2 = _run(tmp_path, out, False)[1]
    assert stage2[stage2.index("-B") + 1] == "1000"
    assert "-t" in stage2 and "-te" not in stage2


def test_label_check_by_scheme():
    assert gp._Tree_Has_Support_Labels("((A,B)98.5,(C,D)95);", 1)
    assert not gp._Tree_Has_Support_Labels("((A,B)98/100,(C,D)95/99);", 1)
    assert not gp._Tree_Has_Support_Labels("((A,B),(C,D));", 1)  # interrupted run
    assert gp._Tree_Has_Support_Labels("((A,B)98/100,(C,D)95/99);")
    assert not gp._Tree_Has_Support_Labels("((A,B)98.5,(C,D)95);")


def test_concordance_labels_without_ufboot():
    gcf = "(A:0.1,B:0.1,(C:0.1,D:0.1)99.1/98.3:0.05);"
    scf = "(A:0.1,B:0.1,(C:0.1,D:0.1)99.1/76:0.05);"
    assert gp._Merge_Concordance_Trees(gcf, scf, 1) == "(A:0.1,B:0.1,(C:0.1,D:0.1)99.1/98.3/76:0.05);"


@pytest.mark.parametrize("overrides,message", [
    ({"Engine": "legacy"}, "only available with the modern engine"),
    ({"No_Tree": True}, "requires the modern IQ-TREE tree stage"),
    ({"Engine": "legacy", "Fast_Phylogeny": True}, "only available with the modern engine"),
])
def test_invalid_combinations_refused(tmp_path, overrides, message):
    with pytest.raises(gp.PipelineError, match=message):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, No_UFBoot=True, **overrides))


def test_core_pipeline_passes_flag(tmp_path):
    calls, seen = [], {}
    mocks = _resume_mocks(calls)
    original = mocks["Run_IQTree"]

    def iqtree(*args, **kwargs):
        seen["No_UFBoot"] = kwargs.get("No_UFBoot")
        return original(*args, **kwargs)

    with mock.patch.multiple(gp, **dict(mocks, Run_IQTree=iqtree)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, No_UFBoot=True))
    assert seen["No_UFBoot"] is True


def test_manifest_records_flag_and_accepts_older_manifests(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
        manifest_path = tmp_path / "Run_Manifest.json"
        manifest = json.loads(manifest_path.read_text())
        assert manifest["no_ufboot"] is False
        # A manifest written before the flag existed has no such key.
        del manifest["no_ufboot"]
        manifest_path.write_text(json.dumps(manifest))
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True))
        # Changing the flag on resume is refused like any other setting.
        with pytest.raises(gp.PipelineError, match="no_ufboot"):
            gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True, No_UFBoot=True))


def test_cli_flag(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["GLIMPS_Pipeline.py", "-i", "in", "-o", "out", "--No_UFBoot"])
    assert gp.check_arguments().No_UFBoot is True


@pytest.mark.skipif(shutil.which("iqtree2") is None, reason="needs iqtree2 on PATH")
def test_real_iqtree_shalrt_only_labels(tmp_path, out):
    # IQ-TREE 2 writes one SH-aLRT value per internal node without -B.
    concat = tmp_path / "concat"; concat.mkdir()
    seqs = {"0001": "MKVLAAGLLLSTAPAQAEDNKPLSRSEVLEAI", "0002": "MKVLAAGLLLSTAPAQAEDNKPLSRAEVLEAL",
            "0003": "MKVLSAGLLLATAPAQAEDNKPISRAEVIEAL", "0004": "MKILSAGLLVATAPSQAEDTKPISRAEIIEAL",
            "0005": "MRILSAGLMVATAPSQSEDTKPLSKAEIIDAL"}
    (concat / "Concatenated_Alignment.fasta").write_text("".join(">%s\n%s\n" % kv for kv in seqs.items()))
    for d in ("tree", "logs", "out"):
        (tmp_path / d).mkdir()
    gp.Run_IQTree(str(tmp_path / "tree"), str(concat), "iqtree2", 1, str(tmp_path / "logs"),
                  str(tmp_path / "out"), out, Seed=1, No_UFBoot=True)
    tree = (tmp_path / "tree" / "IQTree.treefile").read_text()
    assert gp._Tree_Has_Support_Labels(tree, 1)
