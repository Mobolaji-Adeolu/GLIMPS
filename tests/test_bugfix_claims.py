"""Regression tests for the seven verified bugs fixed 2026-12-16
(BJ's decision: claims 1-7, from the external code review, each
verified against the code with reproductions before fixing).

Acceptance constructions are taken from the verification
reproductions (~/workspace/glimps-phase6/claude_verify/). No test
invokes a real external tool; subprocess boundaries are stubbed
following the suite's standing pattern.
"""
import os
import sys
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp


def _write_tool(tmp_path, name, body):
    path = tmp_path / name
    path.write_text("#!%s\n%s" % (sys.executable, body))
    path.chmod(0o755)
    return str(path)


# --- Claim 1: merge predicate (disjoint-completion rule, both engines) ------

def _merge_side_effect(hits_text):
    def fake_run(MMseqs, Args, Log_Dir):
        if Args[0] == "convertalis":
            with open(Args[4], "w") as fh:
                fh.write(hits_text)
        return ""
    return fake_run


def _seqs(*ids):
    return {pid: "A" * 40 for pid in ids}


def _modern_merge(tmp_path, clusters, hits, genome_num=6):
    seqs = _seqs(*[pid for cluster in clusters for pid in cluster])
    with mock.patch.object(gp, "_mmseqs_run", side_effect=_merge_side_effect(hits)):
        return gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                     [c[:] for c in clusters], seqs, genome_num,
                                     1, "cpu", mock.Mock(), 1)


def test_merge_allowed_helper_truth_table():
    assert gp._Merge_Allowed({1, 2, 3, 4, 5}, {6}, 6) is True        # disjoint completion
    assert gp._Merge_Allowed({1, 2, 3, 4}, {5, 6}, 6) is True        # disjoint completion
    assert gp._Merge_Allowed({1, 2, 3, 4}, {5}, 6) is True           # below total
    assert gp._Merge_Allowed({1, 2, 3, 4, 5}, {5}, 6) is False       # exact total, overlapping
    assert gp._Merge_Allowed({1, 2, 3, 4}, {4, 5}, 6) is False       # exact total, overlapping
    assert gp._Merge_Allowed({1, 2, 3, 4, 5}, {5, 6}, 6) is False    # above total
    assert gp._Merge_Allowed({1, 2}, {3, 4}, 6) is True              # well below total


def test_modern_merge_disjoint_completion_merges(tmp_path):
    # Verifier's repro: 5-genome primary + 1-genome secondary covering
    # the missing genome — refused by the old rule, admitted now.
    primary = [">000%d000001" % i for i in range(1, 6)]
    secondary = [">0006000001"]
    hits = "0001000001\t0006000001\t0.0\n"
    merged = _modern_merge(tmp_path, [primary, secondary], hits)
    assert merged == [primary + secondary]


def test_modern_merge_below_total_still_merges(tmp_path):
    primary = [">000%d000001" % i for i in range(1, 5)]
    secondary = [">0005000001"]
    hits = "0001000001\t0005000001\t0.0\n"
    merged = _modern_merge(tmp_path, [primary, secondary], hits)
    assert merged == [primary + secondary]


def test_modern_merge_overlapping_exact_total_refused(tmp_path):
    # Secondary is a second protein from a genome the primary already
    # covers: combined count is exactly 6 but the sets overlap, so the
    # merge would still leave a genome missing — refused.
    primary = [">000%d000001" % i for i in range(1, 6)]
    secondary = [">0005000002"]
    hits = "0001000001\t0005000002\t0.0\n"
    merged = _modern_merge(tmp_path, [primary, secondary], hits)
    assert merged == [primary, secondary]


def test_modern_merge_above_total_refused(tmp_path):
    primary = [">000%d000001" % i for i in range(1, 6)]
    secondary = [">0005000002", ">0006000001"]
    hits = "0001000001\t0005000002\t0.0\n"
    merged = _modern_merge(tmp_path, [primary, secondary], hits)
    assert merged == [primary, secondary]


class _FakeResult:
    def __init__(self, value):
        self._value = value

    def get(self):
        return self._value


class _FakePool:
    """Synchronous stand-in for multiprocessing.Pool (legacy HMM test)."""

    def __init__(self, *args, **kwargs):
        pass

    def apply_async(self, func, args=()):
        return _FakeResult(func(*args))

    def close(self):
        pass

    def join(self):
        pass


def _legacy_clustering(tmp_path, monkeypatch, clusters, only_multi, hit_texts):
    """Runs HMM_Clustering with stubbed HMM tools. hit_texts maps a
    profile index (0-based, Only_Multi order) to its fake hmmsearch
    output text."""
    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    for i in range(1, 7):
        (genome_dir / ("Genome%d.fasta" % i)).write_text("")
    aln_dir = tmp_path / "alns"
    aln_dir.mkdir()
    for i in range(1, len(only_multi) + 1):
        (aln_dir / ("Protein_Family_%d.fasta" % i)).write_text("")
    log_dir = tmp_path / "logs"
    log_dir.mkdir()
    monkeypatch.chdir(tmp_path)

    def fake_build(*args):
        return ""

    def fake_search(Alignment_Dir, Protein_Alignment, index, Genome_Dir,
                    Representative_File, HMMSEARCH, Output):
        return (index, hit_texts.get(index, ""))

    with mock.patch.object(gp.multiprocessing, "Pool", _FakePool), \
            mock.patch.object(gp, "Run_HMMBUILD", fake_build), \
            mock.patch.object(gp, "Run_HMMSEARCH", fake_search):
        return gp.HMM_Clustering(str(genome_dir), str(aln_dir), "hmmbuild",
                                 "hmmsearch", [c[:] for c in clusters],
                                 [c[:] for c in only_multi], str(log_dir),
                                 "Reps", 1, mock.Mock())


def _hit_line(target_id_digits):
    # A structurally valid HMMER hit row for _hmmer_hit_target_id:
    # float fields at 0, 1, 3 and a >=10-digit protein ID field.
    return "1e-30 50.0 0.0 1e-30 %s\n------ inclusion threshold ------\n" % target_id_digits


def test_legacy_merge_disjoint_completion_merges(tmp_path, monkeypatch):
    primary = [">000%d000001" % i for i in range(1, 6)]   # genomes 1-5
    secondary = [">0006000001"]                            # genome 6
    other = [">0001000002", ">0002000002"]                 # untouched multi
    clusters = [primary, secondary, other]
    only_multi = [primary, other]
    result = _legacy_clustering(tmp_path, monkeypatch, clusters, only_multi,
                                {0: _hit_line("0006000001")})
    assert primary + secondary in result
    assert other in result


def test_legacy_merge_overlapping_exact_total_refused(tmp_path, monkeypatch):
    primary = [">000%d000001" % i for i in range(1, 6)]   # genomes 1-5
    secondary = [">0005000002"]                            # genome 5 again
    other = [">0001000002", ">0002000002"]
    clusters = [primary, secondary, other]
    only_multi = [primary, other]
    result = _legacy_clustering(tmp_path, monkeypatch, clusters, only_multi,
                                {0: _hit_line("0005000002")})
    assert result == [primary, secondary, other]


# --- Claim 2: tree-tool exit codes + IQ-TREE support-label verification -----

_FAKE_IQTREE = '''
import os, sys
args = sys.argv[1:]
prefix = args[args.index("--prefix") + 1]
mode = os.environ.get("FAKE_IQTREE_MODE", "good")
if "stage1" in prefix:
    if mode == "fail_stage1":
        sys.exit(3)
    with open(prefix + ".treefile", "w") as f:
        f.write("(Taxon00:0.1,(Taxon01:0.1,Taxon02:0.1)80:0.05);\\n")
    with open(prefix + ".iqtree", "w") as f:
        f.write("Gamma shape alpha: 0.5000\\n")
else:
    if mode == "fail_stage2":
        sys.exit(3)
    with open(prefix + ".treefile", "w") as f:
        if mode == "supportless":
            # the end state of an interrupted support run: a complete
            # treefile written before bootstrapping, no labels
            f.write("(Taxon00:0.1,(Taxon01:0.1,Taxon02:0.1):0.05);\\n")
        else:
            f.write("(Taxon00:0.1,(Taxon01:0.1,Taxon02:0.1)90/95:0.05);\\n")
sys.exit(0)
'''


def _iqtree_dirs(tmp_path):
    dirs = {}
    for name in ("Tree", "Concat", "Logs", "Out"):
        d = tmp_path / name
        d.mkdir()
        dirs[name] = str(d)
    (tmp_path / "Concat" / "Concatenated_Alignment.fasta").write_text(">Taxon00\nAAAA\n")
    return dirs


def test_iqtree_supportless_treefile_rejected(tmp_path, monkeypatch, out):
    # The verifier's repro_kill construction: stage 2 "succeeds"
    # (exit 0) but its treefile has no support labels.
    monkeypatch.setenv("FAKE_IQTREE_MODE", "supportless")
    fake = _write_tool(tmp_path, "iqtree2_fake", _FAKE_IQTREE)
    d = _iqtree_dirs(tmp_path)
    with pytest.raises(gp.PipelineError):
        gp.Run_IQTree(d["Tree"], d["Concat"], fake, 1, d["Logs"], d["Out"], out, Seed=42)


def test_iqtree_nonzero_stage1_rejected(tmp_path, monkeypatch, out):
    monkeypatch.setenv("FAKE_IQTREE_MODE", "fail_stage1")
    fake = _write_tool(tmp_path, "iqtree2_fake", _FAKE_IQTREE)
    d = _iqtree_dirs(tmp_path)
    with pytest.raises(gp.PipelineError):
        gp.Run_IQTree(d["Tree"], d["Concat"], fake, 1, d["Logs"], d["Out"], out, Seed=42)


def test_iqtree_nonzero_stage2_rejected(tmp_path, monkeypatch, out):
    monkeypatch.setenv("FAKE_IQTREE_MODE", "fail_stage2")
    fake = _write_tool(tmp_path, "iqtree2_fake", _FAKE_IQTREE)
    d = _iqtree_dirs(tmp_path)
    with pytest.raises(gp.PipelineError):
        gp.Run_IQTree(d["Tree"], d["Concat"], fake, 1, d["Logs"], d["Out"], out, Seed=42)


def test_iqtree_good_run_still_succeeds(tmp_path, monkeypatch, out):
    monkeypatch.setenv("FAKE_IQTREE_MODE", "good")
    fake = _write_tool(tmp_path, "iqtree2_fake", _FAKE_IQTREE)
    d = _iqtree_dirs(tmp_path)
    info = gp.Run_IQTree(d["Tree"], d["Concat"], fake, 1, d["Logs"], d["Out"], out, Seed=42)
    assert info["Tool"] == "IQ-TREE"
    final = os.path.join(d["Out"], "Final_Tree.nwk")
    assert os.path.exists(final)
    assert "/" in open(final).read()


def test_support_label_helper():
    assert gp._Tree_Has_Support_Labels("((a:0.1,b:0.2)90/95:0.3,c:0.4);") is True
    assert gp._Tree_Has_Support_Labels("((a:0.1,b:0.2):0.3,c:0.4);") is False
    assert gp._Tree_Has_Support_Labels("((a:0.1,b:0.2)90:0.3,c:0.4);") is False  # single-field
    assert gp._Tree_Has_Support_Labels("(a:0.1,b:0.2);") is False               # no internal labels


_FAKE_FASTTREE = '''
import sys
args = sys.argv[1:]
out_path = args[args.index("-out") + 1]
with open(out_path, "w") as f:
    f.write("(A:0.1,B:0.2);\\n")
sys.exit(1)
'''


def test_fasttree_nonzero_rejected_despite_output(tmp_path, out):
    # Pre-fix this returned success: the tree file exists and is
    # non-empty, and the exit code was never inspected.
    fake = _write_tool(tmp_path, "fasttree_fake", _FAKE_FASTTREE)
    tree_dir = tmp_path / "Tree"; tree_dir.mkdir()
    concat_dir = tmp_path / "Concat"; concat_dir.mkdir()
    log_dir = tmp_path / "Logs"; log_dir.mkdir()
    (concat_dir / "Concatenated_Alignment.fasta").write_text(">A\nAA\n")
    with pytest.raises(gp.PipelineError):
        gp.Run_FastTree(str(tree_dir), str(concat_dir), fake, str(log_dir), out)
    with pytest.raises(gp.PipelineError):
        gp.Run_FastTree_Full(str(tree_dir), str(concat_dir), fake, str(log_dir), out, str(tmp_path))


_FAKE_RAXML = '''
import os, sys
args = sys.argv[1:]
wdir = args[args.index("-w") + 1]
with open(os.path.join(wdir, "RAxML_result.ML"), "w") as f:
    f.write("(A:0.1,B:0.2);\\n")
sys.exit(1)
'''


def test_raxml_nonzero_rejected_despite_output(tmp_path, out):
    fake = _write_tool(tmp_path, "raxml_fake", _FAKE_RAXML)
    tree_dir = tmp_path / "Tree"; tree_dir.mkdir()
    concat_dir = tmp_path / "Concat"; concat_dir.mkdir()
    log_dir = tmp_path / "Logs"; log_dir.mkdir()
    (concat_dir / "Concatenated_Alignment.fasta").write_text(">A\nAA\n")
    (tree_dir / "FastTree.nwk").write_text("(A:0.1,B:0.2);\n")
    with pytest.raises(gp.PipelineError):
        gp.Run_RAxML(str(tree_dir), str(concat_dir), fake, 1, str(log_dir),
                     str(tmp_path), out, Seed=42)


# --- Claim 3: GUI-built configuration reaches the modern engine -------------

def test_gui_style_config_gets_modern_tool_defaults(tmp_path):
    # The GUI calls Core_Pipeline with the legacy positional arguments
    # only (glimps/ui.py) — no Engine/MMseqs/IQTree — which used to
    # hand the modern engine empty tool paths. Mirror that call shape
    # exactly and capture what reaches the modern stages.
    import queue
    captured = {}

    def fake_cluster(Genome_Dir, Protein_Dir, MMseqs, Log_Dir, Threads,
                     Output, Fast_Cluster, GPU_Mode="cpu"):
        captured["MMseqs"] = MMseqs
        return ([], {})

    def fake_iqtree(Tree_Dir, Concatenated_Dir, IQTree, Threads, Log_Dir,
                    GLIMPSe_Output_Dir, Output, Seed=None, **_kwargs):
        captured["IQTree"] = IQTree
        return {"Tool": "IQ-TREE", "Seed": 1, "Command": "fake"}

    with mock.patch.object(gp, "Process_Genome_Files", return_value={"0001": "G1"}), \
            mock.patch.object(gp, "ClusterCoreProts_MMseqs", fake_cluster), \
            mock.patch.object(gp, "Protein_Family_Filter", return_value=[]), \
            mock.patch.object(gp, "Determine_Protein_Distribution",
                              return_value=["Protein_Family_1.fasta"]), \
            mock.patch.object(gp, "ParallelAlignment", return_value=None), \
            mock.patch.object(gp, "Concatenate_Alignments", return_value=100), \
            mock.patch.object(gp, "Run_IQTree", fake_iqtree), \
            mock.patch.object(gp, "GenomeID2GenomeName", return_value=None), \
            mock.patch.object(gp, "GLIMPSe_log", return_value=None):
        gp.Core_Pipeline(str(tmp_path), "", 0.8, "Trim", False, False, False,
                         False, "", False, False, False, False,
                         *[str(tmp_path / d) for d in ("g", "p", "a", "c", "t", "l", "o", "m")],
                         "cd-hit", "jackhmmer", "hmmbuild", "hmmsearch",
                         "mafft", "trimal", "FastTreeMP", "raxmlHPC-PTHREADS",
                         1, queue.Queue(), queue.Queue())
    # The CLI argparse defaults, non-empty — the modern path is reached
    # with resolvable tool names instead of "".
    assert captured["MMseqs"] == "mmseqs"
    assert captured["IQTree"] == "iqtree2"


# --- Claim 4: MAFFT failures propagate ---------------------------------------

_FAKE_MAFFT = '''
import sys
# succeeds (prints a fake alignment) unless the input path names
# Protein_Family_2
if "Protein_Family_2" in sys.argv[-1]:
    sys.exit(1)
sys.stdout.write(">0001000001\\nAAAA\\n>0002000001\\nAAAA\\n")
'''

_FAKE_MAFFT_FAIL_ALL = '''
import sys
sys.exit(1)
'''


def _mafft_dirs(tmp_path):
    pdir = tmp_path / "proteins"; pdir.mkdir()
    adir = tmp_path / "aligns"; adir.mkdir()
    ldir = tmp_path / "logs"; ldir.mkdir()
    for fam in ("Protein_Family_1", "Protein_Family_2"):
        (pdir / (fam + ".fasta")).write_text(">0001000001\nAAAA\n>0002000001\nAAAA\n")
    return str(pdir), str(adir), str(ldir)


def test_mafft_total_failure_raises(tmp_path, out):
    fake = _write_tool(tmp_path, "mafft_fake", _FAKE_MAFFT_FAIL_ALL)
    pdir, adir, ldir = _mafft_dirs(tmp_path)
    with pytest.raises(gp.PipelineError) as excinfo:
        gp.ParallelAlignment(pdir, adir, fake, ldir, 1, False,
                             ["Protein_Family_1.fasta", "Protein_Family_2.fasta"], out)
    assert "Protein_Family_1" in str(excinfo.value)
    assert "Protein_Family_2" in str(excinfo.value)


def test_mafft_partial_failure_raises_and_names_family(tmp_path, out):
    # Pre-fix this returned normally and the failed family was
    # silently dropped from the supermatrix (verifier's repro).
    fake = _write_tool(tmp_path, "mafft_fake", _FAKE_MAFFT)
    pdir, adir, ldir = _mafft_dirs(tmp_path)
    with pytest.raises(gp.PipelineError) as excinfo:
        gp.ParallelAlignment(pdir, adir, fake, ldir, 1, False,
                             ["Protein_Family_1.fasta", "Protein_Family_2.fasta"], out)
    assert "Protein_Family_2" in str(excinfo.value)
    assert "Protein_Family_1" not in str(excinfo.value)


def test_mafft_success_unchanged(tmp_path, out):
    fake = _write_tool(tmp_path, "mafft_fake", _FAKE_MAFFT)
    pdir, adir, ldir = _mafft_dirs(tmp_path)
    gp.ParallelAlignment(pdir, adir, fake, ldir, 1, False,
                         ["Protein_Family_1.fasta"], out)
    assert os.path.exists(os.path.join(adir, "Protein_Family_1.fasta"))


# --- Claim 5: AAI paralog contamination --------------------------------------

def _aai_dir(tmp_path, files):
    adir = tmp_path / "aai"
    adir.mkdir()
    for name, text in files.items():
        (adir / name).write_text(text)
    return str(adir)


def test_aai_paralog_value_never_stored(tmp_path):
    # Verifier's airtight construction: cross pairs A-B1 = 0.8 and
    # A-B2 = 0.0; the paralog pair B1-B2 = 0.2 is processed last and
    # used to be what landed under the cross-genome key.
    adir = _aai_dir(tmp_path, {"Protein_Family_1.fasta":
                               ">0001000001\n" + "A" * 50 + "\n"
                               ">0002000001\n" + "A" * 40 + "C" * 10 + "\n"
                               ">0002000002\n" + "C" * 50 + "\n"})
    result = gp.Calculate_AIs(adir, "Protein_Family_1.fasta", {("0001", "0002"): []})
    assert result[1] == {("0001", "0002"): 0.8}


def test_aai_best_cross_pair_wins_the_1_0_case(tmp_path):
    # Verifier's second construction: genome 1 has two copies
    # (paralogs, 0.0 apart); against genome 2 the copies score 1.0
    # and 0.0. The stored value must be the best cross-genome pair.
    adir = _aai_dir(tmp_path, {"Protein_Family_2.fasta":
                               ">0001000001\n" + "A" * 50 + "\n"
                               ">0001000002\n" + "C" * 50 + "\n"
                               ">0002000001\n" + "A" * 50 + "\n"})
    result = gp.Calculate_AIs(adir, "Protein_Family_2.fasta", {("0001", "0002"): []})
    assert result[1] == {("0001", "0002"): 1.0}


def test_aai_paralog_only_alignment_contributes_nothing(tmp_path):
    adir = _aai_dir(tmp_path, {"Protein_Family_1.fasta":
                               ">0001000001\n" + "A" * 50 + "\n"
                               ">0001000002\n" + "C" * 50 + "\n"})
    result = gp.Calculate_AIs(adir, "Protein_Family_1.fasta", {("0001", "0002"): []})
    assert result[1] == {}


# --- Claim 6: PA matrix row labels vs family files ---------------------------

def test_pa_matrix_labels_match_family_files_after_filter_drop(tmp_path, out):
    # Verifier's 3-family repro: family 1 is a same-genome paralog
    # pair the filter dedups to a singleton and drops. Pre-fix, the
    # deletion renumbered the files, so PA row Protein_Family_2
    # described the family in file Protein_Family_1.fasta.
    pdir = tmp_path / "proteins"; pdir.mkdir()
    adir = tmp_path / "aligns"; adir.mkdir()
    odir = tmp_path / "out"; odir.mkdir()
    gd = {"0001": "GenomeA", "0002": "GenomeB", "0003": "GenomeC"}
    concat = {}

    def prot(g, n):
        pid = ">" + g + str(n).zfill(6)
        concat[pid] = "A" * 30
        return pid

    fam_a = [prot("0001", 1), prot("0001", 2)]                       # dropped
    fam_b = [prot("0001", 3), prot("0002", 1)]                       # genomes 1,2
    fam_c = [prot("0001", 4), prot("0002", 2), prot("0003", 1)]      # all three
    clusters = [fam_a, fam_b, fam_c]
    gp.Create_Prot_Files(str(pdir), concat, clusters)
    accepted = gp.Protein_Family_Filter(str(pdir), str(adir), concat, clusters,
                                        str(odir), gd, True, False, False, out)
    # Files keep their original numbering; the dropped family has none.
    assert sorted(os.listdir(pdir)) == ["Protein_Family_2.fasta", "Protein_Family_3.fasta"]
    file_ids = {}
    for fn in ("Protein_Family_2.fasta", "Protein_Family_3.fasta"):
        file_ids[fn] = [line.strip() for line in
                        open(os.path.join(str(pdir), fn)) if line.startswith(">")]
    assert file_ids["Protein_Family_2.fasta"] == fam_b
    assert file_ids["Protein_Family_3.fasta"] == fam_c
    # PA rows: the row NAMED Protein_Family_N must carry the presence
    # pattern of the family in file Protein_Family_N.fasta.
    rows = {}
    for line in (odir / "PA_Matrix.tsv").read_text().splitlines():
        parts = line.split("\t")
        if parts and parts[0].startswith("Protein_Family_"):
            rows[parts[0]] = parts[1:]
    assert rows["Protein_Family_2"] == ["1", "1", "0"]
    assert rows["Protein_Family_3"] == ["1", "1", "1"]
    # The returned cluster list keeps its slots (blank tombstone), so
    # downstream numbering (Determine_Protein_Distribution) agrees.
    assert accepted[0] == []
    assert accepted[1] == fam_b
    assert accepted[2] == fam_c


# --- Claim 7: -d threshold floating-point rounding ---------------------------

def _family(n_proteins):
    return [">" + str(i).zfill(4) + "000001" for i in range(1, n_proteins + 1)]


_GD25 = {str(i).zfill(4): "G%d" % i for i in range(1, 26)}


def test_distribution_exact_boundary_accepted(out):
    # 25 * 0.56 == 14.000000000000002 in floating point: a family in
    # exactly 14 of 25 genomes must pass -d 0.56 (verifier's repro).
    accepted = gp.Determine_Protein_Distribution(0.56, [_family(14)], _GD25, out)
    assert accepted == ["Protein_Family_1.fasta"]


def test_distribution_below_boundary_still_rejected(out):
    with pytest.raises(gp.PipelineError):
        gp.Determine_Protein_Distribution(0.56, [_family(13)], _GD25, out)


def test_distribution_control_threshold(out):
    accepted = gp.Determine_Protein_Distribution(0.55, [_family(14)], _GD25, out)
    assert accepted == ["Protein_Family_1.fasta"]
