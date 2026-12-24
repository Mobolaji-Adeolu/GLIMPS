"""2026-12-18: legacy Final_Tree.nwk keeps RAxML's SH-like supports.

The input below is verbatim `raxmlHPC -f J` output (RAxML 8, PROTGAMMALG,
simulated 6-genome data): supports are in square brackets after the
branch lengths, which DendroPy treats as comments and drops.
"""
import pytest

import GLIMPS_Pipeline as gp

RAXML_SH = ("(g2:0.04779454267198168099,((g6_outgrou:0.56072701309001726777,(g4:0.06003057225239671890,"
            "g5:0.05743469901121388971):0.07053155325758257710[100]):0.02483063863625295867[99],"
            "g3:0.07349058213277978591):0.03055527309627001017[100],g1:0.04361530335337403946):0.0;\n")


def test_brackets_become_node_labels():
    converted = gp.RAxML_Brackets_To_Labels(RAXML_SH)
    assert "[" not in converted
    assert ")100:0.0705315532575825771" in converted and ")99:0.02483063863625295867" in converted


def test_final_tree_keeps_supports_through_dendropy(tmp_path):
    dendropy = pytest.importorskip("dendropy")
    tree = dendropy.Tree.get_from_string(gp.RAxML_Brackets_To_Labels(RAXML_SH), "newick")
    tree.ladderize(ascending=False)
    written = tree.as_string(schema="newick")
    labels = sorted(n.label for n in tree.internal_nodes() if n.label)
    assert labels == ["100", "100", "99"]
    assert written.count("100") >= 2 and "99" in written


def test_without_the_fix_dendropy_drops_them():
    dendropy = pytest.importorskip("dendropy")
    tree = dendropy.Tree.get_from_string(RAXML_SH, "newick")
    assert not [n.label for n in tree.internal_nodes() if n.label]  # the bug this fixes
