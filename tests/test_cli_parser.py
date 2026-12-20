"""2026-12-17: build_parser() split from check_arguments(), and -d
accepts every proportion from 0 to 1."""
import sys

import pytest

import GLIMPS_Pipeline as gp


@pytest.mark.parametrize("percent", range(0, 101))
def test_every_whole_percentage_is_accepted(percent):
    text = "%.2f" % (percent / 100.0)
    args = gp.build_parser().parse_args(["-d", text])
    assert args.Protein_Distribution == pytest.approx(percent / 100.0)


@pytest.mark.parametrize("bad", ["1.5", "-0.1", "abc"])
def test_out_of_range_distribution_is_rejected(bad):
    with pytest.raises(SystemExit):
        gp.build_parser().parse_args(["-d", bad])


def test_check_arguments_parses_sys_argv(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["GLIMPS_Pipeline.py", "-d", "0.95", "--engine", "legacy"])
    args = gp.check_arguments()
    assert args.Protein_Distribution == 0.95 and args.engine == "legacy"


# GLIMPS v1 / v2 naming (2026-12-20): --engine takes v1/v2, keeps
# legacy/modern as aliases, and normalises to the internal values.
@pytest.mark.parametrize("given,engine", [("v2", "modern"), ("V2", "modern"), ("modern", "modern"),
                                           ("v1", "legacy"), ("legacy", "legacy")])
def test_engine_accepts_v1_v2_and_the_older_names(given, engine):
    args = gp.build_parser().parse_args(["-i", "in", "-o", "out", "--engine", given])
    assert args.engine == engine


def test_engine_default_is_v2_and_bad_names_are_refused():
    assert gp.build_parser().parse_args(["-i", "in", "-o", "out"]).engine == "modern"
    with pytest.raises(SystemExit):
        gp.build_parser().parse_args(["-i", "in", "-o", "out", "--engine", "v3"])


def test_library_callers_may_pass_v1_v2(tmp_path):
    from test_phase7_changes import _mocked_modern_config
    with pytest.raises(gp.PipelineError, match="only available with GLIMPS v2"):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Engine="v1", Concordance=True))


def test_no_ufboot_is_an_unknown_argument():
    # The SH-aLRT-only flag was retired in the 2026-12-20 merge; its
    # method is --Fast_Phylogeny now. The old name must not parse.
    with pytest.raises(SystemExit):
        gp.build_parser().parse_args(["-i", "in", "-o", "out", "--No_UFBoot"])
