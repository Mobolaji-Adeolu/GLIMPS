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


# Pre-publication fix pass (2026-12-23): default folders in the
# working directory, --version, and warnings for options the chosen
# mode/engine ignores.
def test_default_folders_are_in_the_working_directory():
    import os
    args = gp.build_parser().parse_args([])
    assert args.Input_Directory == os.path.join(".", "Input")
    assert args.Output_Directory == os.path.join(".", "Output")


def test_version_flag_prints_release_version_and_exits(capsys):
    from glimps import __version__
    with pytest.raises(SystemExit) as excinfo:
        gp.build_parser().parse_args(["--version"])
    assert excinfo.value.code == 0
    assert capsys.readouterr().out.strip() == "GLIMPS %s" % __version__


def _config(**overrides):
    config = gp.PipelineConfig()
    for key, value in overrides.items():
        setattr(config, key, value)
    return config


@pytest.mark.parametrize("mode", [{"Target_Proteins": "targets.fasta"},
                                  {"Marker_Proteins": "bac120"}])
@pytest.mark.parametrize("flag,field", [("--POCP", "POCP"),
                                        ("--Single_Copy", "Single_Copy"),
                                        ("--Fast_Cluster", "Fast_Cluster")])
def test_core_only_options_warn_outside_core_mode(mode, flag, field):
    warnings = gp.Inapplicable_Option_Warnings(_config(**mode, **{field: True}))
    assert len(warnings) == 1 and warnings[0].startswith(flag)


@pytest.mark.parametrize("overrides", [
    {},  # core mode, modern: everything below applies or is off
    {"POCP": True, "Single_Copy": True, "Fast_Cluster": True},
    {"Engine": "legacy", "Alignment_Filtering": "Trim", "Polymorphic": True},
])
def test_applicable_options_do_not_warn(overrides):
    assert gp.Inapplicable_Option_Warnings(_config(**overrides)) == []


@pytest.mark.parametrize("overrides", [
    {"Engine": "modern", "Polymorphic": True},
    {"Engine": "legacy", "Alignment_Filtering": "Weight", "Polymorphic": True},
])
def test_polymorphic_warns_outside_v1_trim(overrides):
    warnings = gp.Inapplicable_Option_Warnings(_config(**overrides))
    assert len(warnings) == 1 and warnings[0].startswith("--Polymorphic")


def test_removed_gpu_option_is_refused(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["prog", "-i", "in", "-o", "out", "--gpu"])
    with pytest.raises(SystemExit) as stop:
        gp.check_arguments()
    assert stop.value.code != 0 and "--gpu" in capsys.readouterr().err


def test_only_an_old_gpu_run_is_refused_on_resume():
    current = gp._Run_Manifest(gp.PipelineConfig(Input_Directory="tests"))
    assert gp._Manifest_Mismatches(dict(current, gpu=False), current) == []
    assert gp._Manifest_Mismatches(current, current) == []
    assert "gpu" in gp._Manifest_Mismatches(dict(current, gpu=True), current)[0]
