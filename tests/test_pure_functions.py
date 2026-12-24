"""Pure-function characterisation tests."""
import argparse
import os
import sys

import pytest

import GLIMPS_Pipeline as gp


# --- Replace_Chars -------------------------------------------------------
@pytest.mark.parametrize("given,expected", [
    ("genome one", "genome_one"),
    ("a'b", "ab"),                 # apostrophe is deleted, not replaced
    ("a:b/c,d(e)f", "a_b_c_d_e_f"),
    ("plain_name-1.5", "plain_name-1.5"),  # untouched characters stay
    ("", ""),
])
def test_replace_chars(given, expected):
    assert gp.Replace_Chars(given) == expected


# --- check_negative ------------------------------------------------------
def test_check_negative_valid():
    assert gp.check_negative("5") == 5
    assert gp.check_negative(7) == 7


def test_check_negative_zero_is_allowed_legacy():
    # Legacy behaviour (misnamed function): 0 does NOT raise.
    assert gp.check_negative("0") == 0


def test_check_negative_negative_raises():
    with pytest.raises(argparse.ArgumentTypeError):
        gp.check_negative("-2")


def test_check_negative_non_integer_raises_value_error():
    with pytest.raises(ValueError):
        gp.check_negative("abc")


# --- Parse_Fasta ---------------------------------------------------------
def test_parse_fasta_normal_and_multiline(tmp_path):
    f = tmp_path / "a.fasta"
    f.write_text(">seq1 description\nACD\nEFG\n>seq2\nHHHH\n")
    assert gp.Parse_Fasta(str(f)) == {
        ">seq1 description": "ACDEFG",
        ">seq2": "HHHH",
    }


def test_parse_fasta_pipe_and_bracket_header(tmp_path):
    # Legacy rule: with a '|', key is text after the last '|', up to '['.
    f = tmp_path / "b.fasta"
    f.write_text(">gi|12345|protA [Some organism]\nACDE\n")
    assert gp.Parse_Fasta(str(f)) == {"protA": "ACDE"}


def test_parse_fasta_duplicate_header_overwrites_legacy(tmp_path):
    # Legacy behaviour as-is: a repeated header resets the entry.
    f = tmp_path / "c.fasta"
    f.write_text(">seq1\nAAAA\n>seq1\nCCCC\n")
    assert gp.Parse_Fasta(str(f)) == {">seq1": "CCCC"}


# --- Parse_HMM -----------------------------------------------------------
def test_parse_hmm(tmp_path):
    f = tmp_path / "m.hmm"
    f.write_text("HMMER3/f\nNAME  Alpha\nACC   PF1\nNAME  Beta\nLENG  100\n")
    assert gp.Parse_HMM(str(f)) == ["Alpha", "Beta"]


def test_parse_hmm_ignores_non_name_lines(tmp_path):
    f = tmp_path / "m.hmm"
    f.write_text("NAMEX  Nope\nNAME SingleSpace\nDESC  NAME  NotThis\n")
    assert gp.Parse_HMM(str(f)) == []


# --- Remove_Singletons ---------------------------------------------------
def test_remove_singletons():
    src = [[">a"], [">a", ">b"], [">c"], [], [">d", ">e", ">f"]]
    assert gp.Remove_Singletons(src) == [[">a", ">b"], [">d", ">e", ">f"]]
    # Input list / inner lists are not mutated (function copies first).
    assert src == [[">a"], [">a", ">b"], [">c"], [], [">d", ">e", ">f"]]


# --- Parse_Clusters ------------------------------------------------------
def test_parse_clusters(tmp_path):
    # Synthetic CD-HIT .clstr: representative lines end in '*'.
    # The trailing header line is retained from the pre-fix fixture
    # (when only a following header flushed a cluster); since the
    # 2026-12-16 EOF-flush fix it is redundant, and the result must be
    # identical with or without it.
    base = tmp_path / "clusters"
    (tmp_path / "clusters.clstr").write_text(
        ">Cluster 0\n"
        "0\t100aa, >0001000001... *\n"
        "1\t100aa, >0002000001... \n"
        ">Cluster 1\n"
        "0\t100aa, >0001000002... *\n"
        "1\t100aa, >0002000002... \n"
        ">Cluster 2\n"
    )
    result = gp.Parse_Clusters([], str(base))
    assert result == [
        [">0001000001", ">0002000001"],
        [">0001000002", ">0002000002"],
    ]


# --- check_arguments -----------------------------------------------------
def test_check_arguments_defaults(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["GLIMPS_Pipeline.py"])
    args = gp.check_arguments()
    # Defaults are in the current working directory (2026-12-23),
    # not beside the script/executable.
    assert args.Input_Directory == os.path.join(".", "Input")
    assert args.Output_Directory == os.path.join(".", "Output")
    assert args.Protein_Distribution == 0.8
    assert args.Threads == 0
    assert args.Alignment_Filtering == "Trim"
    assert args.Target_Proteins == ""
    assert args.Marker_Proteins == ""
    assert args.Single_Copy is False
    assert args.PAMatrix is False
    assert args.POCP is False
    assert args.AAI is False
    assert args.Fast_Cluster is False
    assert args.Fast_Phylogeny is False
    assert args.No_Tree is False
    assert args.Polymorphic is False
    assert args.cdhit == "cd-hit"
    assert args.jackhmmer == "jackhmmer"
    assert args.hmmbuild == "hmmbuild"
    assert args.hmmsearch == "hmmsearch"
    assert args.mafft == "mafft"
    assert args.trimal == "trimal"
    assert args.fasttree == "FastTreeMP"
    assert args.raxml == "raxmlHPC-PTHREADS"  # Bioconda name; bundled "raxml" is the fallback
    assert args.seed is None  # Phase 2: --seed defaults to legacy random behaviour


def test_check_arguments_explicit(monkeypatch):
    monkeypatch.setattr(sys, "argv", [
        "prog", "-i", "in_dir", "-o", "out_dir", "-d", "0.5",
        "-t", "4", "--AAI", "--Single_Copy", "-m", "bac120",
        "--seed", "12345",
    ])
    args = gp.check_arguments()
    assert args.Input_Directory == "in_dir"
    assert args.Output_Directory == "out_dir"
    assert args.Protein_Distribution == 0.5
    assert args.Threads == 4
    assert args.AAI is True
    assert args.Single_Copy is True
    assert args.Marker_Proteins == "bac120"
    assert args.seed == 12345
