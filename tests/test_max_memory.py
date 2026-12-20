"""2026-12-18: --Max_Memory passes IQ-TREE's -mem cap, and a memory
estimate is printed after stage 1. IQ-TREE is mocked except in the
real-tool test, which runs when iqtree2 is on PATH."""
import os
import shutil
import sys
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


@pytest.mark.parametrize("text,expected", [("12G", "12G"), ("900m", "900M"), ("1.5G", "1.5G"), ("", "")])
def test_memory_values_accepted(text, expected):
    assert gp.check_memory_limit(text) == expected


@pytest.mark.parametrize("bad", ["12", "12GB", "G", "-1G", "lots"])
def test_memory_values_rejected(bad):
    with pytest.raises(SystemExit):
        gp.build_parser().parse_args(["--Max_Memory", bad])


def _run(tmp_path, out, **kwargs):
    dirs = [str(tmp_path / d) for d in ("tree", "concat", "out", "logs")]
    for d in dirs:
        os.makedirs(d, exist_ok=True)
    _FakeIQTree.commands = []
    with mock.patch.object(gp.subprocess, "Popen", _FakeIQTree):
        gp.Run_IQTree(dirs[0], dirs[1], "iqtree2", 2, dirs[3], dirs[2], out, Seed=1, **kwargs)
    return _FakeIQTree.commands


def test_cap_reaches_both_stages_and_redo_stays_last(tmp_path, out):
    stage1, stage2 = _run(tmp_path, out, Max_Memory="12G")
    for cmd in (stage1, stage2):
        assert cmd[cmd.index("-mem") + 1] == "12G"
        assert cmd[-1] == "-redo"  # a checkpoint continuation drops the last element


def test_no_cap_by_default(tmp_path, out):
    assert all("-mem" not in cmd for cmd in _run(tmp_path, out))


def test_site_concordance_gets_the_cap():
    cmd = gp._Site_Concordance_Command("iqtree2", "t", "s", "LG+F+G4", "p", 2, Seed=1, Max_Memory="8G")
    assert cmd[cmd.index("-mem") + 1] == "8G"


LOG = "Alignment has 50 sequences with 731606 columns, 356462 distinct patterns\n"


def test_estimate_matches_the_50_taxon_calibration(tmp_path):
    log = tmp_path / "s1.log"
    log.write_text(LOG)
    written = []
    out = mock.Mock(write=lambda s: written.append(s))
    with mock.patch.object(gp, "_Available_Memory_Bytes", return_value=16 * 2 ** 30):
        estimate = gp._Report_Memory_Estimate(str(log), "", out)
    # 48 x 356,462 x 805 B = 13.77e9 B = 13,137 MiB, the measured mod50 peak.
    assert abs(estimate / 2 ** 20 - 13137.2) < 5
    assert "13.8 GB" in written[0] and "WARNING" not in "".join(written)


def test_warning_and_suggestion_when_memory_is_short(tmp_path):
    log = tmp_path / "s1.log"
    log.write_text(LOG)
    written = []
    out = mock.Mock(write=lambda s: written.append(s))
    with mock.patch.object(gp, "_Available_Memory_Bytes", return_value=12 * 2 ** 30):
        gp._Report_Memory_Estimate(str(log), "", out)
    text = "".join(written)
    assert "WARNING" in text and "--Max_Memory 9G" in text
    written.clear()
    with mock.patch.object(gp, "_Available_Memory_Bytes", return_value=12 * 2 ** 30):
        gp._Report_Memory_Estimate(str(log), "9G", out)
    assert "WARNING" not in "".join(written) and "capped at 9G" in "".join(written)


def test_missing_log_is_silent(tmp_path, out):
    assert gp._Report_Memory_Estimate(str(tmp_path / "none.log"), "", out) is None


@pytest.mark.parametrize("overrides", [{"Engine": "legacy"}, {"No_Tree": True},
                                       {"Engine": "legacy", "Fast_Phylogeny": True}])
def test_refused_without_the_iqtree_stage(tmp_path, overrides):
    with pytest.raises(gp.PipelineError, match="--Max_Memory"):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Max_Memory="8G", **overrides))


def test_core_pipeline_passes_the_cap(tmp_path):
    calls, seen = [], {}
    mocks = _resume_mocks(calls)
    original = mocks["Run_IQTree"]

    def iqtree(*args, **kwargs):
        seen["Max_Memory"] = kwargs.get("Max_Memory")
        return original(*args, **kwargs)

    with mock.patch.multiple(gp, **dict(mocks, Run_IQTree=iqtree)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Max_Memory="8G"))
    assert seen["Max_Memory"] == "8G"


@pytest.mark.skipif(shutil.which("iqtree2") is None, reason="needs iqtree2 on PATH")
def test_real_iqtree_accepts_the_cap(tmp_path, out):
    concat = tmp_path / "concat"
    concat.mkdir()
    seqs = {"0001": "MKVLAAGLLLSTAPAQAEDNKPLSRSEVLEAI", "0002": "MKVLAAGLLLSTAPAQAEDNKPLSRAEVLEAL",
            "0003": "MKVLSAGLLLATAPAQAEDNKPISRAEVIEAL", "0004": "MKILSAGLLVATAPSQAEDTKPISRAEIIEAL",
            "0005": "MRILSAGLMVATAPSQSEDTKPLSKAEIIDAL"}
    (concat / "Concatenated_Alignment.fasta").write_text("".join(">%s\n%s\n" % kv for kv in seqs.items()))
    for d in ("tree", "logs", "out"):
        (tmp_path / d).mkdir()
    gp.Run_IQTree(str(tmp_path / "tree"), str(concat), "iqtree2", 1, str(tmp_path / "logs"),
                  str(tmp_path / "out"), out, Seed=1, Max_Memory="200M")
    assert (tmp_path / "out" / "Final_Tree.nwk").exists()


def test_help_says_how_to_choose_a_cap():
    help_text = " ".join(gp.build_parser().format_help().split())
    assert "about 8% above the cap" in help_text and "about 90%" in help_text


def test_capped_run_says_to_expect_the_overshoot(tmp_path):
    log = tmp_path / "s1.log"
    log.write_text(LOG)
    written = []
    out = mock.Mock(write=lambda s: written.append(s))
    with mock.patch.object(gp, "_Available_Memory_Bytes", return_value=12 * 2 ** 30):
        gp._Report_Memory_Estimate(str(log), "9G", out)
    assert "about 8% above the cap" in "".join(written)


def test_fast_estimate_matches_its_own_calibration(tmp_path):
    log = tmp_path / "s1.log"
    log.write_text(LOG)
    out = mock.Mock()
    with mock.patch.object(gp, "_Available_Memory_Bytes", return_value=16 * 2 ** 30):
        default = gp._Report_Memory_Estimate(str(log), "", out)
        fast = gp._Report_Memory_Estimate(str(log), "", out, Fast_Phylogeny=True)
    # mod50nouf: 11,675.7 MiB measured peak for 48 x 356,462 patterns.
    assert abs(fast / 2 ** 20 - 11675.7) < 15
    assert abs(default / fast - 1.125) < 0.002


def test_run_iqtree_passes_fast_phylogeny_to_the_estimate(tmp_path, out):
    seen = []
    real = gp._Report_Memory_Estimate
    def spy(*args, **kwargs):
        seen.append(kwargs.get("Fast_Phylogeny", False))
        return real(*args, **kwargs)
    with mock.patch.object(gp, "_Report_Memory_Estimate", spy):
        _run(tmp_path, out, Fast_Phylogeny=True)
    assert seen == [True]
