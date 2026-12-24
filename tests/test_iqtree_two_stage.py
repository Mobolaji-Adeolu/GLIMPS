"""Phase 6 follow-up: the modern engine's two-stage IQ-TREE tree stage
(BJ's decision 2026-12-16, implementing the configuration validated by
the Phase 6 IQ-TREE scaling study — 25-taxon confirmation plus the
subsampled-testbed fidelity runs).

Unit tests only; IQ-TREE itself is mocked, following the suite's
standing pattern. Covered:
- Strip_Newick_Support_Labels: labelled / unlabelled / partially
  labelled trees, branch lengths preserved;
- Parse_IQTree_Gamma_Alpha: a realistic .iqtree report snippet and
  its failure cases;
- Run_IQTree's constructed stage 1 / stage 2 command lines: --fast,
  -B 1000, --alrt 1000, the LG+F+G4{alpha} model string, the seed,
  and the ABSENCE of every capped-search ("lean") flag — the lean
  variants were falsified by the fidelity study and must never come
  back as flags.
"""
import os
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp


# --- Strip_Newick_Support_Labels ---------------------------------------------

def test_strip_single_field_labels():
    # Stage 1 (--fast --alrt) treefiles carry one SH-aLRT value per
    # internal node, including decimals.
    labelled = ("((Ecoli_Sakai:0.0051439460,Shigella_flexneri_301:0.0082794103)40:0.0013204154,"
                "(Yersinia_pestis_CO92:0.0019868307,Yersinia_pseudotuberculosis:0.0004512713)99.8:0.0711004776);")
    assert gp.Strip_Newick_Support_Labels(labelled) == (
        "((Ecoli_Sakai:0.0051439460,Shigella_flexneri_301:0.0082794103):0.0013204154,"
        "(Yersinia_pestis_CO92:0.0019868307,Yersinia_pseudotuberculosis:0.0004512713):0.0711004776);")


def test_strip_two_field_labels():
    labelled = "((0001:0.1,0002:0.2)98/100:0.3,(0003:0.1,0004:0.2)95/99:0.3);"
    assert gp.Strip_Newick_Support_Labels(labelled) == \
        "((0001:0.1,0002:0.2):0.3,(0003:0.1,0004:0.2):0.3);"


def test_strip_unlabelled_tree_unchanged():
    unlabelled = "((0001:0.1,0002:0.2):0.3,(0003:0.1,0004:0.2):0.3);\n"
    assert gp.Strip_Newick_Support_Labels(unlabelled) == unlabelled


def test_strip_partially_labelled_tree():
    partial = "((0001:0.1,0002:0.2)88:0.3,(0003:0.1,0004:0.2):0.3);"
    assert gp.Strip_Newick_Support_Labels(partial) == \
        "((0001:0.1,0002:0.2):0.3,(0003:0.1,0004:0.2):0.3);"


def test_strip_root_label_and_missing_branch_lengths():
    assert gp.Strip_Newick_Support_Labels("((a,b)90,(c,d)85)100;") == "((a,b),(c,d));"
    assert gp.Strip_Newick_Support_Labels("(a,(b,c)100:1e-05);") == "(a,(b,c):1e-05);"


def test_strip_preserves_tip_labels_and_lengths():
    tree = "((Genome_1:0.001,Genome_2:0.0025)100:0.0008934739,Genome_3:0.0044610933);\n"
    stripped = gp.Strip_Newick_Support_Labels(tree)
    assert stripped == "((Genome_1:0.001,Genome_2:0.0025):0.0008934739,Genome_3:0.0044610933);\n"


# --- Parse_IQTree_Gamma_Alpha --------------------------------------------------

# Snippet in the shape of a real IQ-TREE 2.3.6 .iqtree report (the
# 25-taxon testbed stage 1 run, alpha 0.3557).
REALISTIC_REPORT = """Input data: 25 taxa with 5000 amino-acid sites

Model of substitution: LG+F+G4

Model of rate heterogeneity: Gamma with 4 categories
Gamma shape alpha: 0.3557

Relative rates are computed as MEAN of the portion of the Gamma distribution falling in the category.
"""


def test_parse_alpha_realistic_report():
    assert gp.Parse_IQTree_Gamma_Alpha(REALISTIC_REPORT) == "0.3557"


def test_parse_alpha_missing_line():
    assert gp.Parse_IQTree_Gamma_Alpha("Model of substitution: LG+F\n") is None
    assert gp.Parse_IQTree_Gamma_Alpha("") is None


def test_parse_alpha_invalid_values():
    assert gp.Parse_IQTree_Gamma_Alpha("Gamma shape alpha: not-a-number\n") is None
    assert gp.Parse_IQTree_Gamma_Alpha("Gamma shape alpha: 0\n") is None
    assert gp.Parse_IQTree_Gamma_Alpha("Gamma shape alpha: -0.5\n") is None


# --- Run_IQTree command construction -------------------------------------------

class _CapturingIQTreePopen:
    """Records every command; stage 1 (--fast) writes a treefile and a
    report with the given alpha line (or none), stage 2 a treefile."""

    commands = []
    alpha_line = "Gamma shape alpha: 0.42\n"
    # Run_IQTree inspects the exit code since the 2026-12-16 fix.
    returncode = 0

    def __init__(self, cmd, **kwargs):
        type(self).commands.append(list(cmd))
        self.cmd = cmd

    def communicate(self):
        prefix = self.cmd[self.cmd.index("--prefix") + 1]
        if "--fast" in self.cmd:
            with open(prefix + ".treefile", "w") as fh:
                fh.write("((0001:0.1,0002:0.2)98:0.3,(0003:0.1,0004:0.2)95:0.3);\n")
            with open(prefix + ".iqtree", "w") as fh:
                fh.write("Model of rate heterogeneity: Gamma with 4 categories\n")
                fh.write(type(self).alpha_line)
        else:
            with open(prefix + ".treefile", "w") as fh:
                fh.write("((0001:0.1,0002:0.2)98/100:0.3,(0003:0.1,0004:0.2)95/99:0.3);\n")
        return ("iqtree-out", None)


LEAN_FLAGS = ("--ninit", "--nstop", "--nstep", "--nmax", "--ntop", "--nbest", "--bnni")


def _run_two_stage(tmp_path, out, seed=42):
    _CapturingIQTreePopen.commands = []
    tree_dir = str(tmp_path / "tree")
    concat_dir = str(tmp_path / "concat")
    out_dir = str(tmp_path / "out")
    for d in (tree_dir, concat_dir, out_dir):
        os.makedirs(d)
    with mock.patch.object(gp.subprocess, "Popen", _CapturingIQTreePopen):
        info = gp.Run_IQTree(tree_dir, concat_dir, "iqtree2", 4, str(tmp_path),
                             out_dir, out, Seed=seed)
    return info, tree_dir


def test_stage1_command(tmp_path, out):
    _run_two_stage(tmp_path, out)
    cmd = _CapturingIQTreePopen.commands[0]
    assert cmd[0] == "iqtree2"
    assert cmd[cmd.index("-s") + 1].endswith("Concatenated_Alignment.fasta")
    assert cmd[cmd.index("-m") + 1] == "LG+F+G4"
    assert "--fast" in cmd
    assert "-t" not in cmd  # no starting tree: the validated runs used none
    assert "-B" not in cmd  # --fast cannot produce UFBoot
    # No SH-aLRT either: stage 1 labels are stripped and never reported,
    # and computing them cost 32% of stage 1's time (2026-12-17).
    assert "--alrt" not in cmd
    assert cmd[cmd.index("--seed") + 1] == "42"
    assert cmd[cmd.index("-T") + 1] == "4"
    for flag in LEAN_FLAGS:
        assert flag not in cmd


def test_stage2_command(tmp_path, out):
    _run_two_stage(tmp_path, out)
    cmd = _CapturingIQTreePopen.commands[1]
    assert cmd[cmd.index("-m") + 1] == "LG+F+G4{0.42}"
    assert cmd[cmd.index("-t") + 1].endswith("IQTree_stage1_stripped.nwk")
    assert cmd[cmd.index("-B") + 1] == "1000"
    assert cmd[cmd.index("--alrt") + 1] == "1000"
    assert cmd[cmd.index("--seed") + 1] == "42"
    assert cmd[cmd.index("-T") + 1] == "4"
    assert "--fast" not in cmd
    # Default stopping: no capped-search flag may appear, ever.
    for flag in LEAN_FLAGS:
        assert flag not in cmd


def test_stage2_seed_tree_is_stripped(tmp_path, out):
    _, tree_dir = _run_two_stage(tmp_path, out)
    with open(os.path.join(tree_dir, "IQTree_stage1_stripped.nwk")) as fh:
        assert fh.read() == "((0001:0.1,0002:0.2):0.3,(0003:0.1,0004:0.2):0.3);\n"


def test_unparseable_alpha_stops_the_run(tmp_path, out):
    _CapturingIQTreePopen.alpha_line = "Gamma shape alpha: \n"
    try:
        with pytest.raises(gp.PipelineError) as excinfo:
            _run_two_stage(tmp_path, out)
        assert "gamma shape alpha" in str(excinfo.value)
        # Stage 2 must not have been attempted with a guessed model.
        assert len(_CapturingIQTreePopen.commands) == 1
    finally:
        _CapturingIQTreePopen.alpha_line = "Gamma shape alpha: 0.42\n"
