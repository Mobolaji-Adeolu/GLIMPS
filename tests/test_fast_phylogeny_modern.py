"""2026-12-19 (BJ's decision): on the modern engine --Fast_Phylogeny runs
the --No_UFBoot IQ-TREE path instead of a FastTree-only tree. The legacy
engine keeps FastTree without RAxML. Stage functions are mocked."""
import json
import sys
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp
from test_phase7_changes import _mocked_modern_config, _resume_mocks


def _run_recording(tmp_path, **overrides):
    calls, seen = [], {}
    mocks = _resume_mocks(calls)
    original = mocks["Run_IQTree"]

    def iqtree(*args, **kwargs):
        seen["No_UFBoot"] = kwargs.get("No_UFBoot")
        seen["Max_Memory"] = kwargs.get("Max_Memory")
        return original(*args, **kwargs)

    fasttree_full = mock.Mock(side_effect=AssertionError("FastTree-only path must not run on modern"))
    with mock.patch.multiple(gp, **dict(mocks, Run_IQTree=iqtree, Run_FastTree_Full=fasttree_full)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, **overrides))
    return seen


def test_modern_fast_phylogeny_runs_iqtree_without_ufboot(tmp_path):
    seen = _run_recording(tmp_path, Fast_Phylogeny=True)
    assert seen["No_UFBoot"] is True


@pytest.mark.parametrize("extra", [{"No_UFBoot": True}, {"Max_Memory": "8G"}, {"Concordance": True}])
def test_modern_fast_phylogeny_accepts_the_iqtree_options(tmp_path, extra):
    # Previously each of these was refused alongside --Fast_Phylogeny.
    seen = _run_recording(tmp_path, Fast_Phylogeny=True, **extra)
    assert seen["No_UFBoot"] is True
    if "Max_Memory" in extra:
        assert seen["Max_Memory"] == "8G"


def test_manifest_refuses_resuming_a_pre_change_fast_run(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True))
        manifest_path = tmp_path / "Run_Manifest.json"
        manifest = json.loads(manifest_path.read_text())
        assert manifest["fast_phylogeny"] == "iqtree-no-ufboot"
        assert manifest["no_ufboot"] is False  # the flag as passed, not as applied
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True, Resume=True))
        # A modern fast run interrupted before the change built a FastTree tree.
        manifest["fast_phylogeny"] = True
        manifest_path.write_text(json.dumps(manifest))
        with pytest.raises(gp.PipelineError, match="fast_phylogeny"):
            gp.Core_Pipeline(_mocked_modern_config(tmp_path, Fast_Phylogeny=True, Resume=True))


def test_legacy_and_flag_off_manifest_values_unchanged(tmp_path):
    assert gp._Manifest_Fast_Phylogeny(_mocked_modern_config(tmp_path)) is False
    assert gp._Manifest_Fast_Phylogeny(_mocked_modern_config(tmp_path, Engine="legacy", Fast_Phylogeny=True)) is True


def test_help_describes_both_engines():
    help_text = " ".join(gp.build_parser().format_help().split())
    assert "Modern engine: the same as --No_UFBoot" in help_text
