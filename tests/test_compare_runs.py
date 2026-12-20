"""scripts/compare_runs.py (2026-12-18): reads finished GLIMPS output
folders and reports stage 1 vs stage 2 trees, how stage 2 stopped,
IQ-TREE's RAM notes, support counts, and GLIMPS v2-vs-v1 agreement."""
import os
import subprocess
import sys

SCRIPT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts", "compare_runs.py")
TREES = "Data/Phylogenetic Trees"


def _write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as handle:
        handle.write(text)


def _modern(root, stage1, stage2):
    _write(os.path.join(root, TREES, "IQTree_stage1.treefile"), stage1)
    _write(os.path.join(root, TREES, "IQTree.treefile"), stage2)
    _write(os.path.join(root, TREES, "IQTree_stage1.iqtree"), "Log-likelihood of the tree: -1000.500\n")
    _write(os.path.join(root, TREES, "IQTree_stage1.log"), "NOTE: 120 MB RAM (0 GB) is required!\n")
    _write(os.path.join(root, TREES, "IQTree.log"),
           "NOTE: 150 MB RAM (0 GB) is required!\nBETTER TREE FOUND at iteration 3: -1000.4\n"
           "TREE SEARCH COMPLETED AFTER 103 ITERATIONS / Time: 0h:1m:0s\nBEST SCORE FOUND : -1000.400\n"
           "Total wall-clock time used: 60.0 sec\n")
    _write(os.path.join(root, "GLIMPSe Output", "Final_Tree.nwk"), stage2)


def _run(*args):
    return subprocess.run([sys.executable, SCRIPT] + list(args), capture_output=True, text=True, check=True).stdout


def test_same_trees_and_legacy_brackets(tmp_path):
    tree = "((A:1,B:1)99/100:1,(C:1,D:1)95/98:1,(E:1,F:1)70/80:1);\n"
    _modern(str(tmp_path / "mod"), tree.replace("99/100", "").replace("95/98", "").replace("70/80", ""), tree)
    legacy = str(tmp_path / "leg")
    _write(os.path.join(legacy, "GLIMPSe Output", "Final_Tree.nwk"), "((A:1,B:1):1,(C:1,D:1):1,(E:1,F:1):1);\n")
    _write(os.path.join(legacy, TREES, "RAxML_fastTreeSH_Support.SH"),
           "((A:1,B:1):1[100],(C:1,D:1):1[90],(E:1,F:1):1[60]);\n")
    out = _run("--modern", str(tmp_path / "mod"), "--legacy", legacy)
    assert "IDENTICAL topology" in out
    assert "iterations: 103 | last improvement at iteration: 3" in out
    assert "stage 2: 150 MB" in out
    assert "SH-aLRT >= 80: 2 | UFBoot >= 95: 2 | both: 2" in out
    assert "NO support labels" in out and ">= 80: 2" in out  # read from RAxML's bracketed file
    assert "RF distance 0" in out.split("6. GLIMPS v2 vs GLIMPS v1")[1]


def test_different_trees_are_reported(tmp_path):
    stage1 = "((A:1,B:1):1,(C:1,D:1):1,(E:1,F:1):1);\n"
    stage2 = "((A:1,C:1)90/96:1,(B:1,D:1)85/97:1,(E:1,F:1)99/100:1);\n"
    _modern(str(tmp_path / "mod"), stage1, stage2)
    out = _run("--v2", str(tmp_path / "mod"))  # the older --modern name is used in the test above
    assert "DIFFERENT topology" in out and "only in stage 2" in out
