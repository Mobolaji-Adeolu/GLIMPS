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
