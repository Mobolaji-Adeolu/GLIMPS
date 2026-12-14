"""Minimal smoke tests (original port brief) — pure functions only."""
import argparse

import pytest

import GLIMPS_Pipeline as gp


def test_replace_chars_smoke():
    assert gp.Replace_Chars("a b:c") == "a_b_c"


def test_check_negative_smoke():
    assert gp.check_negative("3") == 3
    with pytest.raises(argparse.ArgumentTypeError):
        gp.check_negative("-1")


def test_parse_fasta_smoke(tmp_path):
    f = tmp_path / "tiny.fasta"
    f.write_text(">seq1\nACDE\n")
    assert gp.Parse_Fasta(str(f)) == {">seq1": "ACDE"}


def test_parse_hmm_smoke(tmp_path):
    f = tmp_path / "tiny.hmm"
    f.write_text("NAME  Alpha\nACC   PF00001\n")
    assert gp.Parse_HMM(str(f)) == ["Alpha"]
