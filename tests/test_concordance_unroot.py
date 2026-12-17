"""Concordance gene-tree unrooting (BJ's instruction, 2026-12-17).

Latent Phase 7 bug: FastTreeMP roots some near-star gene trees onto
a single outlier, leaving a degree-2 (bifurcating) root. IQ-TREE
2.3.6 reads such a tree as rooted and its --gcf aborts with 'Taxon
not found in full tree: __root__' — on the canonical 6-genome set
10 of 2,679 gene trees are affected, so --Concordance could never
complete there (Phase 7's verification used a 3-family synthetic set
that never produced a degree-2 root). Run_Concordance now writes
the pooled gene-trees file through _Unroot_Gene_Tree, which
dissolves a degree-2 root into the unrooted trifurcation: one child
subtree is promoted to root and the other re-attached on an edge
whose length is the sum of the two dissolved edges (every pairwise
taxon distance preserved). All other trees are byte-identical.
"""
import re
import shutil

import pytest

import GLIMPS_Pipeline as gp


# --- the transform -------------------------------------------------------

def test_degree2_root_leaf_and_subtree():
    # The canonical shape: a subtree and one outlier leaf at the root.
    assert gp._Unroot_Gene_Tree("((A:0.1,B:0.2):0.3,C:0.4);") == \
        "(A:0.1,B:0.2,C:0.7);"


def test_degree2_root_two_subtrees():
    assert gp._Unroot_Gene_Tree("((A:0.1,B:0.2):0.3,(C:0.4,D:0.5):0.6);") == \
        "(A:0.1,B:0.2,(C:0.4,D:0.5):0.9);"


def test_degree2_root_leaf_first():
    # The internal child is promoted whichever side it is on; the
    # leaf keeps its name and gains the summed edge.
    assert gp._Unroot_Gene_Tree("(C:0.4,(A:0.1,B:0.2):0.3);") == \
        "(A:0.1,B:0.2,C:0.7);"


def test_degree2_root_promoted_children_verbatim():
    # The promoted subtree's own children (edges included) are
    # spliced in untouched; only the two root edges merge.
    assert gp._Unroot_Gene_Tree("(((A:0.1,B:0.2):0.05,C:0.3):0.3,D:0.4);") == \
        "((A:0.1,B:0.2):0.05,C:0.3,D:0.7);"


def test_real_fasttree_shape():
    # Protein_Family_1452 from the canonical run: FastTreeMP split
    # the root edge evenly between the 5-genome subtree and the
    # Yersinia outlier.
    rooted = ("((Ecoli_MG1655:0.0,Ecoli_Sakai:0.0,Klebsiella_pneumoniae_HS11286:0.0,"
              "Salmonella_LT2:0.0,Shigella_flexneri_301:0.0):0.009821786,"
              "Yersinia_pestis_CO92:0.009821786);")
    assert gp._Unroot_Gene_Tree(rooted) == \
        ("(Ecoli_MG1655:0.0,Ecoli_Sakai:0.0,Klebsiella_pneumoniae_HS11286:0.0,"
         "Salmonella_LT2:0.0,Shigella_flexneri_301:0.0,"
         "Yersinia_pestis_CO92:0.019643572);")


def test_degree3_root_unchanged_byte_for_byte():
    tree = "(A:0.1,(B:0.2,C:0.3):0.05,D:0.4);"
    assert gp._Unroot_Gene_Tree(tree) == tree


def test_bifurcating_internal_nodes_unchanged():
    # Only the root is rewritten; a fully bifurcating tree whose
    # root already has three children is untouched.
    tree = "((A:0.1,B:0.2):0.3,(C:0.4,D:0.5):0.6,E:0.7);"
    assert gp._Unroot_Gene_Tree(tree) == tree


# --- label rule ----------------------------------------------------------
# Gene trees are built with FastTreeMP -nosupport, so internal
# labels do not occur in practice (0 of 2,679 canonical trees). The
# stated rule for a labelled tree: the promoted child's node label
# is dropped with its dissolved edge (an unrooted root carries no
# label); the re-attached child keeps its label; a root suffix after
# the closing paren is dropped (it lies on no inter-taxon path).

def test_promoted_child_label_dropped():
    assert gp._Unroot_Gene_Tree("((A:0.1,B:0.2)90:0.3,C:0.4);") == \
        "(A:0.1,B:0.2,C:0.7);"


def test_reattached_child_label_kept():
    assert gp._Unroot_Gene_Tree("((A:0.1,B:0.2):0.3,(C:0.4,D:0.5)85:0.6);") == \
        "(A:0.1,B:0.2,(C:0.4,D:0.5)85:0.9);"


def test_root_suffix_dropped():
    assert gp._Unroot_Gene_Tree("((A:0.1,B:0.2):0.3,C:0.4)Root:0.05;") == \
        "(A:0.1,B:0.2,C:0.7);"


# --- degenerate cases ----------------------------------------------------

def test_three_taxon_tree():
    # A 3-taxon tree is the smallest gene tree the stage can meet
    # (families need >= 4 genomes, but the transform must be safe at
    # every size): the rooted writing dissolves to the trifurcation.
    assert gp._Unroot_Gene_Tree("((A:0.1,B:0.2):0.3,C:0.4);") == \
        "(A:0.1,B:0.2,C:0.7);"
    star = "(A:0.1,B:0.2,C:0.3);"
    assert gp._Unroot_Gene_Tree(star) == star


def test_two_taxon_tree_unchanged():
    # No trifurcation exists to rewrite to.
    tree = "(A:0.1,B:0.2);"
    assert gp._Unroot_Gene_Tree(tree) == tree


def test_root_edge_lengths_absent():
    # Neither dissolved edge has a length: the merged edge gets none.
    assert gp._Unroot_Gene_Tree("((A,B),C);") == "(A,B,C);"


def test_one_root_edge_length_absent():
    # A missing length counts as 0 in the sum.
    assert gp._Unroot_Gene_Tree("((A:0.1,B:0.2):0.3,C);") == \
        "(A:0.1,B:0.2,C:0.3);"
    assert gp._Unroot_Gene_Tree("((A,B),C:0.4);") == \
        "(A,B,C:0.4);"


def test_non_tree_input_unchanged():
    assert gp._Unroot_Gene_Tree("") == ""
    assert gp._Unroot_Gene_Tree("A;") == "A;"


# --- the pooled file Run_Concordance writes ------------------------------

_IQTREE = shutil.which("iqtree2")


@pytest.mark.skipif(_IQTREE is None,
                    reason="IQ-TREE not on PATH (activate the environment.yml env to run)")
def test_concordance_collection_unroots_degree2_gene_trees(tmp_path, out):
    """Run_Concordance writes the pooled gene-trees file with
    degree-2 roots dissolved, leaves the per-family files as the
    builder wrote them, and the concordance run completes. The gene
    trees come from a stand-in FastTree executable emitting the
    rooted near-star shape real FastTreeMP produces for such
    families (its output on the canonical set is covered end-to-end
    by the canonical re-verification); IQ-TREE is the real binary."""
    import os
    import random
    rng = random.Random(7)
    aas = "ACDEFGHIKLMNPQRSTVWY"
    genomes = {"0001": "Alpha", "0002": "Beta", "0003": "Gamma",
               "0004": "Delta", "0005": "Epsilon"}
    alignment_dir = tmp_path / "alignments"; alignment_dir.mkdir()
    concat_dir = tmp_path / "concat"; concat_dir.mkdir()
    tree_dir = tmp_path / "trees"; tree_dir.mkdir()
    log_dir = tmp_path / "logs"; log_dir.mkdir()

    def rand_seq(n):
        return "".join(rng.choice(aas) for _ in range(n))

    def mutate(seq, rate=0.1):
        return "".join(rng.choice(aas) if rng.random() < rate else ch for ch in seq)

    consensus = rand_seq(100)
    fam_seqs = {g: mutate(consensus) for g in genomes}
    with open(alignment_dir / "Protein_Family_1.fasta", "w") as fh:
        for g in genomes:
            fh.write(">%s000001\n%s\n" % (g, fam_seqs[g]))
    with open(concat_dir / "Concatenated_Alignment.fasta", "w") as fh:
        for g, name in genomes.items():
            fh.write(">%s\n%s\n" % (name, fam_seqs[g]))
    with open(tree_dir / "IQTree.treefile", "w") as fh:
        fh.write("((Alpha:0.1,Beta:0.1)90/95:0.05,(Gamma:0.1,(Delta:0.1,Epsilon:0.1)90/95:0.05)90/95:0.05);\n")

    rooted = "((Alpha:0.05,Beta:0.05,Gamma:0.05,Delta:0.05):0.02,Epsilon:0.02);"
    fake_fasttree = tmp_path / "FakeFastTreeMP"
    fake_fasttree.write_text(
        "#!/bin/sh\n"
        "out=\"\"; prev=\"\"\n"
        "for a in \"$@\"; do if [ \"$prev\" = \"-out\" ]; then out=\"$a\"; fi; prev=\"$a\"; done\n"
        "printf '%s\\n' '" + rooted + "' > \"$out\"\n")
    fake_fasttree.chmod(0o755)

    info = gp.Run_Concordance(str(tree_dir), str(concat_dir), str(alignment_dir),
                              ["Protein_Family_1.fasta"], genomes,
                              str(fake_fasttree), _IQTREE, 2, str(log_dir), out,
                              Use_Raw=True)
    assert info["Gene_Trees"] == 1
    # The per-family file stays exactly as the builder left it...
    per_family = (tree_dir / "Concordance_Gene_Trees" / "Protein_Family_1.nwk").read_text().strip()
    assert per_family == rooted
    # ...while the pooled file carries the unrooted trifurcation with
    # the summed edge (0.02 + 0.02).
    pooled = (tree_dir / "Concordance_Gene_Trees.nwk").read_text().strip()
    assert pooled == "(Alpha:0.05,Beta:0.05,Gamma:0.05,Delta:0.05,Epsilon:0.04);"
    # And IQ-TREE accepted the pooled file: four-field labels.
    cf_tree = (tree_dir / "Concordance.cf.tree").read_text()
    labels = [l for l in re.findall(r"\)([^:(),;]*)", cf_tree) if l]
    assert labels and all(len(l.split("/")) == 4 for l in labels)
