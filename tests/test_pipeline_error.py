"""Phase 2 item 2: PipelineError entry-point behaviour.

Helpers raise PipelineError (same messages legacy code printed before
sys.exit()); the CLI main() catches it and exits with status 1 — legacy
behaviour exited 0 on failure.
"""
import sys
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp


def test_main_exits_nonzero_on_pipeline_error(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["GLIMPS_Pipeline.py"])
    with mock.patch.object(gp, "Build_Output_Dirs",
                           side_effect=gp.PipelineError("\nUnable to access directory: X")):
        with pytest.raises(SystemExit) as excinfo:
            gp.main()
    assert excinfo.value.code == 1


def test_main_exits_nonzero_from_prepare_dependencies(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["GLIMPS_Pipeline.py"])
    dirs = tuple("dir%d" % i for i in range(9))
    with mock.patch.object(gp, "Build_Output_Dirs", return_value=dirs), \
         mock.patch.object(gp, "Prepare_Dependencies",
                           side_effect=gp.PipelineError("\nOperating system unrecognized.\n")):
        with pytest.raises(SystemExit) as excinfo:
            gp.main()
    assert excinfo.value.code == 1


def test_pipeline_error_is_exception_with_message():
    err = gp.PipelineError("\nRAxML Error. Check Logs.\n")
    assert isinstance(err, Exception)
    assert str(err) == "\nRAxML Error. Check Logs.\n"
