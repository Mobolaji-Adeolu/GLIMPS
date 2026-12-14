"""File-based function characterisation tests (synthetic fixtures only)."""
import os

import pytest

import GLIMPS_Pipeline as gp


# --- Create_Prot_Files ---------------------------------------------------
def test_create_prot_files(tmp_path):
    seqs = {">0001000001": "AAAA", ">0002000001": "CCCC", ">0001000002": "GGGG"}
    clusters = [[">0001000001", ">0002000001"], [">0001000002"]]
    gp.Create_Prot_Files(str(tmp_path), seqs, clusters)
    assert (tmp_path / "Protein_Family_1.fasta").read_text() == \
        ">0001000001\nAAAA\n>0002000001\nCCCC\n"
    assert (tmp_path / "Protein_Family_2.fasta").read_text() == \
        ">0001000002\nGGGG\n"


def test_create_prot_files_does_not_overwrite_existing_legacy(tmp_path):
    existing = tmp_path / "Protein_Family_1.fasta"
    existing.write_text("KEEP\n")
    gp.Create_Prot_Files(str(tmp_path), {">x": "AAAA"}, [[">x"]])
    assert existing.read_text() == "KEEP\n"


# --- Remove_Changed_Clusters ---------------------------------------------
def test_remove_changed_clusters_mixed_key_renames(tmp_path):
    """Regression test (found by BJ's real-genome run, 2026-12-14):
    when families change index between clustering rounds, Rename_Dict
    holds int keys (.fasta entries) and str keys (extensionless HMM
    profile entries) for the same indices. Python 2 sorted the mixed
    keys; Python 3 raised TypeError: '<' not supported between
    instances of 'str' and 'int', killing the run after the HMMSEARCH
    stage. Scenario: family A is dropped, B/C/D each shift down one
    index, and every family has both file types present."""
    fams = {"A": [">a1", ">a2"], "B": [">b1", ">b2"],
            "C": [">c1", ">c2"], "D": [">d1", ">d2"]}
    old = [fams["A"], fams["B"], fams["C"], fams["D"]]
    new = [fams["B"], fams["C"], fams["D"]]
    for i, tag in enumerate(["A", "B", "C", "D"], 1):
        (tmp_path / ("Protein_Family_%d.fasta" % i)).write_text(tag + "-fasta")
        (tmp_path / ("Protein_Family_%d" % i)).write_text(tag + "-profile")
    gp.Remove_Changed_Clusters(str(tmp_path), old, new)
    assert (tmp_path / "Protein_Family_1.fasta").read_text() == "B-fasta"
    assert (tmp_path / "Protein_Family_1").read_text() == "B-profile"
    assert (tmp_path / "Protein_Family_2.fasta").read_text() == "C-fasta"
    assert (tmp_path / "Protein_Family_2").read_text() == "C-profile"
    assert (tmp_path / "Protein_Family_3.fasta").read_text() == "D-fasta"
    assert (tmp_path / "Protein_Family_3").read_text() == "D-profile"
    assert not (tmp_path / "Protein_Family_4.fasta").exists()
    assert not (tmp_path / "Protein_Family_4").exists()


# --- Process_Genome_Files ------------------------------------------------
def test_process_genome_files_ids_wrapping_and_ambiguous_chars(tmp_path, out):
    in_dir = tmp_path / "in"; genome_dir = tmp_path / "genomes"; log_dir = tmp_path / "logs"
    for d in (in_dir, genome_dir, log_dir):
        d.mkdir()
    long_seq = "A" * 65
    (in_dir / "genome one.fasta").write_text(
        ">prot1 description\n"
        "acdeou\n"                # legacy: lower-case letters are upper-cased
        ">prot2\n"
        + long_seq + "\n"         # wrapped at 60 characters
        ">prot3\n"
        "bzjx\n"                  # legacy: lower-case b/z/j/x are upper-cased too
        ">prot4\n"
        "AOUBZJXK\n"              # legacy quirk: UPPER-case O/U/B/Z/J/X are
                                  # replaced by '-' and then dropped (non-alpha)
    )
    (in_dir / "notes.txt").write_text("not a genome\n")

    result = gp.Process_Genome_Files(str(in_dir), str(genome_dir), str(log_dir), out)

    assert result == {"0001": "genome_one"}
    expected = (
        ">0001000001\n"
        "ACDEOU\n"
        ">0001000002\n"
        + "A" * 60 + "\n" + "A" * 5
        + "\n>0001000003\n"
        "BZJX"
        + "\n>0001000004\n"
        "AK"
    )
    assert (genome_dir / "genome_one.fasta").read_text() == expected
    # Concatenated file is the (single) processed genome, unchanged.
    assert (genome_dir / "ConcatenatedGenomeFiles").read_text() == expected
    assert (log_dir / "Genome_ID.tsv").read_text() == \
        "Genome ID\tGenome Name\n0001\tgenome_one\n"
    # Unsupported file was reported and excluded.
    assert any("notes.txt" in e and "unsupported" in e for e in out.errors)


# --- Insert_Filler_Sequences --------------------------------------------
def test_insert_filler_sequences(tmp_path):
    align = tmp_path / "Trimmed_Fam.fasta"
    align.write_text(">0001\nACDE\n>0002\nACDF\n")
    genomes = {"0001": "G1", "0002": "G2", "0003": "G3"}
    gp.Insert_Filler_Sequences(["Fam.fasta"], str(tmp_path), genomes)
    assert align.read_text() == ">0001\nACDE\n>0002\nACDF\n>0003\n----\n"


# --- Concatenate_Alignments ---------------------------------------------
def test_concatenate_alignments_with_filler(tmp_path):
    align_dir = tmp_path / "align"; concat_dir = tmp_path / "concat"; out_dir = tmp_path / "out"
    for d in (align_dir, concat_dir, out_dir):
        d.mkdir()
    (align_dir / "Trimmed_Fam1.fasta").write_text(">0001\nAC\n>0002\nAD\n")
    (align_dir / "Trimmed_Fam2.fasta").write_text(">0001\nEF\n")
    genomes = {"0001": "G1", "0002": "G2"}

    class Out:
        def __init__(self): self.written = []
        def write(self, s): self.written.append(s)
        def error(self, s): raise AssertionError(s)

    length = gp.Concatenate_Alignments(
        ["Fam1.fasta", "Fam2.fasta"], str(align_dir), str(concat_dir),
        genomes, str(out_dir), Out())
    assert length == 4
    expected = ">G1\nACEF\n>G2\nAD--\n"
    assert (concat_dir / "Concatenated_Alignment.fasta").read_text() == expected
    assert (out_dir / "Concatenated_Alignment.fasta").read_text() == expected


# --- Calculate_AIs --------------------------------------------------------
def test_calculate_ais_identical_fraction(tmp_path):
    (tmp_path / "aln.fasta").write_text(">0001000001\nACDE\n>0002000001\nACDF\n")
    result = gp.Calculate_AIs(str(tmp_path), "aln.fasta", {("0001", "0002"): []})
    assert result == ["aln.fasta", {("0001", "0002"): 0.75}]


def test_calculate_ais_gaps_use_shorter_non_gap_length(tmp_path):
    # Legacy denominator: min(non-gap length of seq1, seq2) = min(3, 4) = 3;
    # identical non-gap positions = 3 -> 1.0.
    (tmp_path / "aln.fasta").write_text(">0001000001\nA-DE\n>0002000001\nACDE\n")
    result = gp.Calculate_AIs(str(tmp_path), "aln.fasta", {("0001", "0002"): []})
    assert result == ["aln.fasta", {("0001", "0002"): 1.0}]
