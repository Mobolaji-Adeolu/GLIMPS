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


# --No_UFBoot alias (2026-12-23): the SH-aLRT-only flag retired in the
# 2026-12-20 merge is back as an exact alias of --Fast_Phylogeny. Both
# names write the same dest, so the run config, the manifest method
# marker ("iqtree-no-ufboot") and resume behaviour are identical under
# either name — including nouf-era and round-6-era manifests resuming,
# and single-run-era ("iqtree-stage1") manifests refusing, as pinned in
# test_fast_phylogeny_modern.py.
@pytest.mark.parametrize("engine", ["v1", "v2"])
def test_no_ufboot_is_an_exact_alias_of_fast_phylogeny(engine):
    base = ["-i", "in", "-o", "out", "--engine", engine]
    alias = gp.build_parser().parse_args(base + ["--No_UFBoot"])
    fast = gp.build_parser().parse_args(base + ["--Fast_Phylogeny"])
    assert alias.Fast_Phylogeny is True
    assert vars(alias) == vars(fast)


def test_no_ufboot_and_fast_phylogeny_together():
    args = gp.build_parser().parse_args(
        ["-i", "in", "-o", "out", "--Fast_Phylogeny", "--No_UFBoot"])
    assert args.Fast_Phylogeny is True


def test_help_lists_the_no_ufboot_alias():
    help_text = " ".join(gp.build_parser().format_help().split())
    assert "--Fast_Phylogeny, --No_UFBoot" in help_text
    assert "--No_UFBoot is an alias" in help_text
