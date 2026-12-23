"""RAxML input sanitization tests.

The OUBZJX fix (Phase 7) stopped deleting the O, U, B, Z, J and X
residues from input proteomes, so the legacy supermatrix can now
contain them — and RAxML 8.2.12, the legacy tree stage's second step,
aborts on some of them ("ERROR: Bad base (U)"; legacy re-validation,
2026-12-17). BJ's decision (2026-12-17): map the residues RAxML
rejects to X in the copy of the alignment RAxML reads, and nowhere
else — the canonical supermatrix, the alignments and the matrices
keep the true residues, and FastTree (which accepts U) keeps reading
the canonical file.

The rejected set was verified empirically against raxmlHPC-PTHREADS
8.2.12 (PROTCATLG, the exact binary/model the pipeline invokes):
U, O and J each abort with "ERROR: Bad base (<letter>)", in either
case; B, Z and X are accepted.
"""
import os
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp


# --- Sanitize_RAxML_Sequence ------------------------------------------------

def test_rejected_residues_map_to_x():
    assert gp.Sanitize_RAxML_Sequence("UOJ") == "XXX"
    assert gp.Sanitize_RAxML_Sequence("AAUAAOAAJAA") == "AAXAAXAAXAA"


def test_rejected_residues_map_in_lowercase_too():
    # RAxML case-normalizes before validating (a lowercase u aborts
    # with "Bad base (U)"), so lowercase bearers must be mapped too;
    # they map to lowercase x, preserving the sequence's case style.
    assert gp.Sanitize_RAxML_Sequence("uoj") == "xxx"
    assert gp.Sanitize_RAxML_Sequence("aUoJ") == "aXxX"


def test_standard_amino_acids_untouched():
    standard = "ACDEFGHIKLMNPQRSTVWY"
    assert gp.Sanitize_RAxML_Sequence(standard) == standard
    assert gp.Sanitize_RAxML_Sequence(standard.lower()) == standard.lower()


def test_accepted_ambiguity_codes_untouched():
    # B (Asx), Z (Glx) and X itself are accepted by RAxML 8.2.12 and
    # must NOT be rewritten.
    assert gp.Sanitize_RAxML_Sequence("BZX") == "BZX"
    assert gp.Sanitize_RAxML_Sequence("bzx") == "bzx"


def test_gaps_and_other_characters_untouched():
    assert gp.Sanitize_RAxML_Sequence("AC--DE--FG") == "AC--DE--FG"
    assert gp.Sanitize_RAxML_Sequence("AC*DE.") == "AC*DE."
    assert gp.Sanitize_RAxML_Sequence("0123 ?!") == "0123 ?!"


def test_empty_and_clean_sequences_byte_identical():
    assert gp.Sanitize_RAxML_Sequence("") == ""
    clean = "ACDEFGHIKLMNPQRSTVWYBZX---"
    assert gp.Sanitize_RAxML_Sequence(clean) == clean


def test_rejected_set_constant_matches_evidence():
    assert gp.RAXML_REJECTED_RESIDUES == "UOJ"


# --- Write_RAxML_Alignment ----------------------------------------------------

def test_write_raxml_alignment_sanitizes_copy_only(tmp_path):
    concat_dir = tmp_path / "Concat"; concat_dir.mkdir()
    tree_dir = tmp_path / "Tree"; tree_dir.mkdir()
    canonical = concat_dir / "Concatenated_Alignment.fasta"
    canonical_text = (">Genome1\nACDUO--JBZX\n"
                      ">Genome2\nUUUU\nOOOO\nJJJJ\n")
    canonical.write_text(canonical_text)

    result = gp.Write_RAxML_Alignment(str(canonical), str(tree_dir))

    assert result == os.path.join(str(tree_dir),
                                   "Concatenated_Alignment_RAxML.fasta")
    sanitized = (tree_dir / "Concatenated_Alignment_RAxML.fasta").read_text()
    # U->X, O->X, J->X; B, Z, X and the gaps pass through unchanged.
    assert sanitized == (">Genome1\nACDXX--XBZX\n"
                         ">Genome2\nXXXX\nXXXX\nXXXX\n")
    # The canonical supermatrix is byte-identical afterwards.
    assert canonical.read_text() == canonical_text


def test_write_raxml_alignment_clean_input_copies_verbatim(tmp_path):
    concat_dir = tmp_path / "Concat"; concat_dir.mkdir()
    tree_dir = tmp_path / "Tree"; tree_dir.mkdir()
    canonical = concat_dir / "Concatenated_Alignment.fasta"
    canonical_text = ">Genome1\nACDE--BZX\n>Genome2\nACDE--BZX\n"
    canonical.write_text(canonical_text)

    gp.Write_RAxML_Alignment(str(canonical), str(tree_dir))

    assert (tree_dir / "Concatenated_Alignment_RAxML.fasta").read_text() \
        == canonical_text
    assert canonical.read_text() == canonical_text


# --- Run_RAxML regression: both searches read the sanitized copy -------------

class _FakePopen:
    def __init__(self, cmd, **kwargs):
        self.cmd = cmd
        self.returncode = 0

    def communicate(self):
        return ("fake-raxml-out", None)


def test_run_raxml_feeds_sanitized_copy_to_both_searches(tmp_path, out):
    tree_dir = tmp_path / "Tree"; tree_dir.mkdir()
    concat_dir = tmp_path / "Concat"; concat_dir.mkdir()
    log_dir = tmp_path / "Logs"; log_dir.mkdir()
    out_dir = tmp_path / "Final"; out_dir.mkdir()
    canonical_text = ">Genome1\nACDU--J\n>Genome2\nACDO--B\n"
    (concat_dir / "Concatenated_Alignment.fasta").write_text(canonical_text)
    (tree_dir / "FastTree.nwk").write_text("(Genome1,Genome2);\n")
    (tree_dir / "RAxML_result.ML").write_text("(Genome1,Genome2);\n")
    (tree_dir / "RAxML_fastTreeSH_Support.SH").write_text(
        "(Genome1,Genome2):0.9;\n")

    popen_cmds = []

    class RecordingPopen(_FakePopen):
        def __init__(self, cmd, **kwargs):
            super().__init__(cmd, **kwargs)
            popen_cmds.append(cmd)

    with mock.patch.object(gp.subprocess, "Popen", RecordingPopen), \
            mock.patch.object(gp.subprocess, "check_output",
                              return_value="sh-out") as co:
        gp.Run_RAxML(str(tree_dir), str(concat_dir), "raxml", 2,
                     str(log_dir), str(out_dir), out, Seed=42)

    expected_copy = os.path.join(str(tree_dir),
                                 "Concatenated_Alignment_RAxML.fasta")
    ml_cmd = popen_cmds[0]
    sh_cmd = co.call_args[0][0]
    assert ml_cmd[ml_cmd.index("-s") + 1] == expected_copy
    assert sh_cmd[sh_cmd.index("-s") + 1] == expected_copy
    # The copy carries X where the canonical file carries U/O/J...
    assert (tree_dir / "Concatenated_Alignment_RAxML.fasta").read_text() \
        == ">Genome1\nACDX--X\n>Genome2\nACDX--B\n"
    # ...and the canonical supermatrix is untouched.
    assert (concat_dir / "Concatenated_Alignment.fasta").read_text() \
        == canonical_text


def test_raxml_working_directory_is_absolute_for_a_relative_output(tmp_path, monkeypatch):
    # RAxML 8 turns a relative -w into "/<path>" and cannot write its
    # files, so GLIMPS v1 with a relative -o stopped at RAxML
    # (2026-12-23). The -w argument must be absolute.
    monkeypatch.chdir(tmp_path)
    os.makedirs(os.path.join("my_results", "trees"))
    os.makedirs(os.path.join("my_results", "concat"))
    os.makedirs(os.path.join("my_results", "logs"))
    with open(os.path.join("my_results", "concat", "Concatenated_Alignment.fasta"), "w") as handle:
        handle.write(">A\nMKV\n>B\nMKV\n>C\nMKI\n>D\nMRI\n")
    seen = []

    class FakeProc:
        returncode = 1

        def __init__(self, cmd, **kwargs):
            seen.append(cmd)

        def communicate(self):
            return ("stopped by test", None)

    monkeypatch.setattr(gp.subprocess, "Popen", FakeProc)
    with pytest.raises(gp.PipelineError):
        gp.Run_RAxML(os.path.join("my_results", "trees"), os.path.join("my_results", "concat"),
                     "raxmlHPC-PTHREADS", 1, os.path.join("my_results", "logs"), "unused", None, Seed=1)
    work_dir = seen[0][seen[0].index("-w") + 1]
    assert os.path.isabs(work_dir)
    assert work_dir == os.path.abspath(os.path.join("my_results", "trees"))
