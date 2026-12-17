"""Phase 7 changes (BJ's decisions, 2026-12-16):

1. PoCP computed by the published method (Qin et al. 2014) —
   protein-level conserved counts over total proteome sizes.
2. Dependency checks are engine- and mode-aware: only the tools the
   selected configuration will execute are demanded.
3. Opt-in --resume: stage-level resume from a run manifest + stage
   markers; without --resume the historical fresh-run wipe stands.
4. --Concordance (modern engine, opt-in): per-family gene trees +
   IQ-TREE 2 gene/site concordance factors (gCF/sCF) as additional
   tree outputs.
5. The legacy OUBZJX drop is fixed: upper-case O/U/B/Z/J/X are valid
   residue codes and are retained by the shared input processing.
"""
import json
import os
import shutil
import subprocess
from types import SimpleNamespace

import pytest

import GLIMPS_Pipeline as gp


# --- 5. OUBZJX residues are retained -------------------------------------

def test_oubzjx_residues_retained(tmp_path, out):
    in_dir = tmp_path / "in"; genome_dir = tmp_path / "genomes"; log_dir = tmp_path / "logs"
    for d in (in_dir, genome_dir, log_dir):
        d.mkdir()
    (in_dir / "G1.fasta").write_text(
        ">p1\n"
        "ACDBZXJUOACD\n"          # every formerly-dropped code, upper-case
        ">p2\n"
        "acdbzxjuoacd\n"          # lower-case forms were always kept
    )
    result = gp.Process_Genome_Files(str(in_dir), str(genome_dir), str(log_dir), out)
    assert result == {"0001": "G1"}
    processed = (genome_dir / "G1.fasta").read_text()
    assert "ACDBZXJUOACD" in processed
    assert processed.count("ACDBZXJUOACD") == 2  # both proteins, upper-cased
    concat = (genome_dir / "ConcatenatedGenomeFiles").read_text()
    assert concat.count("ACDBZXJUOACD") == 2


@pytest.mark.skipif(any(shutil.which(t) is None for t in ("cd-hit", "mafft", "hmmbuild")),
                    reason="real tools not on PATH (activate the environment.yml env to run)")
def test_oubzjx_residues_pass_legacy_tool_preparation(tmp_path, out):
    """The retained residues must flow into the legacy engine's tools
    (CD-HIT clustering, MAFFT alignment, hmmbuild) without new errors."""
    in_dir = tmp_path / "in"; genome_dir = tmp_path / "genomes"; log_dir = tmp_path / "logs"
    protein_dir = tmp_path / "proteins"; alignment_dir = tmp_path / "alignments"
    for d in (in_dir, genome_dir, log_dir, protein_dir, alignment_dir):
        d.mkdir()
    seq = "ACDBZXJUO" * 8
    other = "MKKRSTVGLA" * 7 + "MK"  # an unrelated second family
    (in_dir / "G1.fasta").write_text(">p1\n%s\n>p2\n%s\n>p3\n%s\n"
                                     % (seq, seq.replace("B", "N", 1), other))
    (in_dir / "G2.fasta").write_text(">p1\n%s\n>p2\n%s\n" % (seq, other))
    gp.Process_Genome_Files(str(in_dir), str(genome_dir), str(log_dir), out)
    concat = str(genome_dir / "ConcatenatedGenomeFiles")
    assert "BZXJUO" in (genome_dir / "ConcatenatedGenomeFiles").read_text()
    # CD-HIT (legacy clustering entry point) accepts the residues.
    # (Two families are used so the clustering has real structure to
    # find. When this test was written, Parse_Clusters also dropped a
    # lone final cluster — a Python 2 behaviour fixed by the EOF
    # flush on 2026-12-16; it was unrelated to the residue fix.)
    clusters, _cluster_file = gp.Run_CDHIT(str(genome_dir), shutil.which("cd-hit"),
                                           str(log_dir), concat, out)
    assert clusters  # at least one cluster produced
    assert any(">0001000001" in cluster for cluster in clusters)
    # MAFFT aligns two residue-bearing proteins; hmmbuild profiles it.
    (protein_dir / "Protein_Family_1.fasta").write_text(
        ">0001000001\n%s\n>0002000001\n%s\n" % (seq, seq))
    gp.Align_Proteins(str(protein_dir), "Protein_Family_1.fasta", str(alignment_dir),
                      shutil.which("mafft"), 1, True, out)
    alignment = alignment_dir / "Protein_Family_1.fasta"
    assert alignment.exists() and alignment.stat().st_size > 0
    gp.Run_HMMBUILD(str(alignment_dir), "Protein_Family_1.fasta",
                    shutil.which("hmmbuild"), out)
    hmm = alignment_dir / "Protein_Family_1"  # Run_HMMBUILD's output name
    assert hmm.exists() and hmm.stat().st_size > 0

# --- 1. PoCP by the published method (Qin et al. 2014) --------------------

def test_pocp_unclustered_proteins_count_in_denominators(tmp_path):
    # Totals (from the proteomes): G1 = 5 (4 clustered + 1 not),
    # G2 = 2 (1 clustered + 1 not), G3 = 2 (1 in a singleton family
    # + 1 not). F1 is the only cross-genome family: it holds 2 G1
    # proteins and 1 G2 protein, so C1(2) = 2 and C2(1) = 1 and
    # PoCP(G1, G2) = (2 + 1) / (5 + 2) = 3/7. G3 shares no family
    # with anyone -> 0.0. The old family-based computation would
    # have used family counts (3 / 1 / 1) and reported 1.0 for G1-G2.
    clusters = [
        [">0001000001", ">0001000002", ">0002000001"],
        [">0001000003", ">0001000006"],
        [">0003000001"],
    ]
    concat = {pid: "ACD" for pid in (
        ">0001000001", ">0001000002", ">0001000003", ">0001000006", ">0001000004",
        ">0002000001", ">0002000002",
        ">0003000001", ">0003000002")}
    genomes = {"0001": "G1", "0002": "G2", "0003": "G3"}
    gp.Build_POCP(str(tmp_path), genomes, clusters, concat, "\tG1\tG2\tG3")
    assert (tmp_path / "PoCP_Matrix.tsv").read_text() == (
        "\tG1\tG2\tG3"
        "\nG1\t1.0\t0.42857142857142855\t0.0"
        "\nG2\t0.42857142857142855\t1.0\t0.0"
        "\nG3\t0.0\t0.0\t1.0"
    )


def test_pocp_no_shared_families_is_zero(tmp_path):
    genomes = {"0001": "A", "0002": "B"}
    clusters = [[">0001000001", ">0001000002"], [">0002000001"]]
    concat = {">0001000001": "ACD", ">0001000002": "ACD", ">0001000003": "ACD",
              ">0002000001": "ACD", ">0002000002": "ACD"}
    gp.Build_POCP(str(tmp_path), genomes, clusters, concat, "\tA\tB")
    assert (tmp_path / "PoCP_Matrix.tsv").read_text() == \
        "\tA\tB\nA\t1.0\t0.0\nB\t0.0\t1.0"


# --- 2. Engine- and mode-aware dependency checks --------------------------

import sys

pytestmark_linux = pytest.mark.skipif(not sys.platform.startswith("linux"),
                                      reason="fake tools are POSIX shell scripts")

DEP_ATTRS = ["cdhit", "jackhmmer", "hmmbuild", "hmmsearch",
             "mafft", "trimal", "fasttree", "raxml"]
DEP_NAMES = {"cdhit": "cd-hit", "jackhmmer": "jackhmmer", "hmmbuild": "hmmbuild",
             "hmmsearch": "hmmsearch", "mafft": "mafft", "trimal": "trimal",
             "fasttree": "fasttree", "raxml": "raxml"}


def _dep_args(**overrides):
    args = SimpleNamespace(Threads=2, engine="modern", Alignment_Filtering="Trim",
                           Target_Proteins="", Marker_Proteins="", Fast_Cluster=False,
                           Fast_Phylogeny=False, No_Tree=False,
                           **{attr: DEP_NAMES[attr] for attr in DEP_ATTRS})
    for key, value in overrides.items():
        setattr(args, key, value)
    return args


def test_required_tools_matrix():
    rt = gp.Required_Tools
    assert rt(_dep_args()) == {"mmseqs", "mafft", "iqtree"}
    assert rt(_dep_args(Alignment_Filtering="Weight")) == {"mmseqs", "mafft", "trimal", "iqtree"}
    assert rt(_dep_args(Fast_Phylogeny=True)) == {"mmseqs", "mafft", "fasttree"}
    assert rt(_dep_args(No_Tree=True)) == {"mmseqs", "mafft"}
    assert rt(_dep_args(Target_Proteins="/x/targets.fasta")) == {"jackhmmer", "mafft", "iqtree"}
    assert rt(_dep_args(Marker_Proteins="bacteria")) == {"hmmsearch", "mafft", "iqtree"}
    assert rt(_dep_args(engine="legacy")) == {"cdhit", "hmmbuild", "hmmsearch", "mafft",
                                               "trimal", "fasttree", "raxml"}
    assert rt(_dep_args(engine="legacy", Fast_Cluster=True)) == {"cdhit", "mafft", "trimal",
                                                                  "fasttree", "raxml"}
    assert rt(_dep_args(engine="legacy", Alignment_Filtering="Weight")) == \
        {"cdhit", "hmmbuild", "hmmsearch", "mafft", "trimal", "fasttree", "raxml"}
    assert rt(_dep_args(engine="legacy", Target_Proteins="/x/t.fasta")) == \
        {"jackhmmer", "mafft", "trimal", "fasttree", "raxml"}
    assert rt(_dep_args(engine="legacy", Marker_Proteins="bacteria")) == \
        {"hmmsearch", "mafft", "trimal", "fasttree", "raxml"}
    assert rt(_dep_args(engine="legacy", No_Tree=True)) == \
        {"cdhit", "hmmbuild", "hmmsearch", "mafft", "trimal"}
    # A namespace with no run description demands everything (the
    # pre-Phase-7 behaviour for such callers).
    bare = SimpleNamespace(Threads=1, **{attr: DEP_NAMES[attr] for attr in DEP_ATTRS})
    assert rt(bare) == {"cdhit", "jackhmmer", "hmmbuild", "hmmsearch", "mafft",
                        "trimal", "fasttree", "raxml", "mmseqs", "iqtree"}


def _make_tool(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\nexit 3\n")
    path.chmod(0o755)
    return str(path)


class _StubMessenger:
    def __init__(self):
        self.items = []

    def put(self, item):
        self.items.append(item)


@pytestmark_linux
def test_modern_run_does_not_demand_cdhit(tmp_path):
    # Only MAFFT exists; every legacy-only tool path is bogus. A
    # modern core-genome configuration must prepare successfully.
    mafft = _make_tool(tmp_path / "bin" / "mafft")
    bogus = str(tmp_path / "nope")
    args = _dep_args(mafft=mafft, cdhit=bogus, jackhmmer=bogus, hmmbuild=bogus,
                     hmmsearch=bogus, trimal=bogus, fasttree=bogus, raxml=bogus)
    result = gp.Prepare_Dependencies(str(tmp_path), _StubMessenger(), _StubMessenger(), args)
    assert result[4] == mafft          # MAFFT resolved
    assert result[0] == ""             # CD-HIT unresolved but not demanded
    assert result[8] == 2              # Threads passed through


@pytestmark_linux
def test_legacy_run_still_demands_cdhit(tmp_path):
    mafft = _make_tool(tmp_path / "bin" / "mafft")
    bogus = str(tmp_path / "nope")
    args = _dep_args(engine="legacy", mafft=mafft, cdhit=bogus)
    with pytest.raises(gp.PipelineError, match="Unable to execute CD-Hit dependency"):
        gp.Prepare_Dependencies(str(tmp_path), _StubMessenger(), _StubMessenger(), args)


@pytestmark_linux
def test_legacy_core_does_not_demand_jackhmmer(tmp_path):
    # JACKHMMER is bogus but legacy core mode never invokes it; all
    # genuinely required tools exist.
    bindir = tmp_path / "bin"
    paths = {attr: _make_tool(bindir / DEP_NAMES[attr]) for attr in DEP_ATTRS}
    paths["jackhmmer"] = str(tmp_path / "nope")
    args = _dep_args(engine="legacy", **paths)
    result = gp.Prepare_Dependencies(str(tmp_path), _StubMessenger(), _StubMessenger(), args)
    assert result[1] == ""             # JACKHMMER unresolved, not demanded
    assert result[0] == paths["cdhit"]


@pytestmark_linux
def test_modern_weight_mode_demands_trimal(tmp_path):
    mafft = _make_tool(tmp_path / "bin" / "mafft")
    bogus = str(tmp_path / "nope")
    args = _dep_args(Alignment_Filtering="Weight", mafft=mafft, trimal=bogus)
    with pytest.raises(gp.PipelineError, match="Unable to execute TrimAl dependency"):
        gp.Prepare_Dependencies(str(tmp_path), _StubMessenger(), _StubMessenger(), args)


# --- 4. --Concordance: gCF/sCF for the modern engine ----------------------

import multiprocessing
from unittest import mock


def test_concordance_command_shape():
    cmd = gp._Concordance_Command("iqtree2", "/t/IQTree.treefile", "/t/genes.nwk",
                                  "/c/Concatenated_Alignment.fasta", "/t/Concordance", 4)
    assert cmd == ["iqtree2", "-t", "/t/IQTree.treefile", "--gcf", "/t/genes.nwk",
                   "-s", "/c/Concatenated_Alignment.fasta", "--scf", "100",
                   "--prefix", "/t/Concordance", "-redo", "-T", "4"]


def _manager_queues():
    return multiprocessing.Manager().Queue(), multiprocessing.Manager().Queue()


def test_concordance_refused_for_legacy_engine(tmp_path):
    stdout_q, stderr_q = _manager_queues()
    config = gp.PipelineConfig(
        Input_Directory=str(tmp_path), Genome_Dir=str(tmp_path), Protein_Dir=str(tmp_path),
        Alignment_Dir=str(tmp_path), Concatenated_Dir=str(tmp_path), Tree_Dir=str(tmp_path),
        Log_Dir=str(tmp_path), GLIMPSe_Output_Dir=str(tmp_path), Marker_Dir=str(tmp_path),
        Threads=1, stdout_messenger=stdout_q, stderr_messenger=stderr_q,
        Engine="legacy", Concordance=True)
    with pytest.raises(gp.PipelineError, match="only available with the modern engine"):
        gp.Core_Pipeline(config)


def test_concordance_refused_without_iqtree_stage(tmp_path):
    stdout_q, stderr_q = _manager_queues()
    config = gp.PipelineConfig(
        Input_Directory=str(tmp_path), Genome_Dir=str(tmp_path), Protein_Dir=str(tmp_path),
        Alignment_Dir=str(tmp_path), Concatenated_Dir=str(tmp_path), Tree_Dir=str(tmp_path),
        Log_Dir=str(tmp_path), GLIMPSe_Output_Dir=str(tmp_path), Marker_Dir=str(tmp_path),
        Threads=1, stdout_messenger=stdout_q, stderr_messenger=stderr_q,
        Engine="modern", Concordance=True, No_Tree=True)
    with pytest.raises(gp.PipelineError, match="requires the modern IQ-TREE tree stage"):
        gp.Core_Pipeline(config)


def _mocked_modern_config(tmp_path, **overrides):
    stdout_q, stderr_q = _manager_queues()
    dirs = {}
    for name in ("genomes", "proteins", "alignments", "concat", "trees", "logs", "out"):
        dirs[name] = tmp_path / name
        dirs[name].mkdir(exist_ok=True)
    config = gp.PipelineConfig(
        Input_Directory=str(tmp_path / "input"), Protein_Distribution=0.8,
        Alignment_Filtering="Trim", Genome_Dir=str(dirs["genomes"]),
        Protein_Dir=str(dirs["proteins"]), Alignment_Dir=str(dirs["alignments"]),
        Concatenated_Dir=str(dirs["concat"]), Tree_Dir=str(dirs["trees"]),
        Log_Dir=str(dirs["logs"]), GLIMPSe_Output_Dir=str(dirs["out"]),
        Marker_Dir=str(tmp_path), MAFFT="mafft", FastTree="FastTreeMP",
        Threads=2, stdout_messenger=stdout_q, stderr_messenger=stderr_q,
        Seed=42, Engine="modern")
    for key, value in overrides.items():
        setattr(config, key, value)
    return config


def _modern_stage_mocks(calls):
    """Patches every Core_Pipeline stage function with a recorder."""
    def recorder(name, result):
        def _fn(*args, **kwargs):
            calls.append(name)
            return result
        return _fn
    genomes = {"0001": "Alpha", "0002": "Beta", "0003": "Gamma",
               "0004": "Delta", "0005": "Epsilon"}
    clusters = [[">0001000001", ">0002000001", ">0003000001", ">0004000001", ">0005000001"]]
    return {
        "Process_Genome_Files": recorder("input", genomes),
        "ClusterCoreProts_MMseqs": recorder("cluster", (clusters, {">0001000001": "ACD"})),
        "Protein_Family_Filter": recorder("filter", clusters),
        "Determine_Protein_Distribution": recorder("distribution",
                                                  ["Protein_Family_1.fasta", "Protein_Family_2.fasta"]),
        "ParallelAlignment": recorder("align", None),
        "Calculate_AAI": recorder("aai", None),
        "Concatenate_Alignments": recorder("concat", 900),
        "Run_IQTree": recorder("iqtree", {"Tool": "IQ-TREE", "Seed": 42, "Command": "cmd"}),
        "Run_Concordance": recorder("concordance",
                                     {"Tool": "IQ-TREE concordance", "Command": "ccmd", "Gene_Trees": 2}),
        "GenomeID2GenomeName": recorder("rename", None),
        "GLIMPSe_log": recorder("log", None),
    }


def test_concordance_runs_after_iqtree_when_enabled(tmp_path):
    calls = []
    config = _mocked_modern_config(tmp_path, Concordance=True)
    with mock.patch.multiple(gp, **_modern_stage_mocks(calls)):
        gp.Core_Pipeline(config)
    assert calls.index("concordance") > calls.index("iqtree")
    assert calls.index("concordance") < calls.index("log")


def test_concordance_off_by_default(tmp_path):
    calls = []
    config = _mocked_modern_config(tmp_path)
    with mock.patch.multiple(gp, **_modern_stage_mocks(calls)):
        gp.Core_Pipeline(config)
    assert "concordance" not in calls
    assert "iqtree" in calls


_FASTTREE = shutil.which("FastTreeMP") or shutil.which("fasttree")
_IQTREE = shutil.which("iqtree2")


@pytest.mark.skipif(_FASTTREE is None or _IQTREE is None,
                    reason="FastTree/IQ-TREE not on PATH (activate the environment.yml env to run)")
def test_concordance_real_small_run(tmp_path, out):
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

    # Family 1: all 5 genomes. Family 2: 4 real + 1 all-gap filler.
    # Family 3: only 3 genomes -> excluded from the gene trees.
    fam_seqs = {}
    for fam, present in (("Protein_Family_1.fasta", ["0001", "0002", "0003", "0004", "0005"]),
                         ("Protein_Family_2.fasta", ["0001", "0002", "0003", "0004"]),
                         ("Protein_Family_3.fasta", ["0001", "0002", "0003"])):
        consensus = rand_seq(100)
        fam_seqs[fam] = {g: mutate(consensus) for g in present}
    for fam, seqs in fam_seqs.items():
        with open(alignment_dir / fam, "w") as fh:
            for g in ("0001", "0002", "0003", "0004", "0005"):
                if g in seqs:
                    fh.write(">%s000001\n%s\n" % (g, seqs[g]))
                elif fam == "Protein_Family_2.fasta":
                    fh.write(">%s000001\n%s\n" % (g, "-" * 100))
    # Supermatrix over the 5 genome names (families 1+2 concatenated).
    with open(concat_dir / "Concatenated_Alignment.fasta", "w") as fh:
        for g, name in genomes.items():
            seq = fam_seqs["Protein_Family_1.fasta"][g] + \
                fam_seqs["Protein_Family_2.fasta"].get(g, "-" * 100)
            fh.write(">%s\n%s\n" % (name, seq))
    with open(tree_dir / "IQTree.treefile", "w") as fh:
        fh.write("((Alpha:0.1,Beta:0.1)90/95:0.05,(Gamma:0.1,(Delta:0.1,Epsilon:0.1)90/95:0.05)90/95:0.05);\n")
    info = gp.Run_Concordance(str(tree_dir), str(concat_dir), str(alignment_dir),
                              ["Protein_Family_1.fasta", "Protein_Family_2.fasta",
                               "Protein_Family_3.fasta"],
                              genomes, _FASTTREE, _IQTREE, 2, str(log_dir), out,
                              Use_Raw=True)
    assert info["Gene_Trees"] == 2  # family 3 excluded (<4 genomes)
    gene_trees = (tree_dir / "Concordance_Gene_Trees.nwk").read_text().strip().splitlines()
    assert len(gene_trees) == 2
    cf_tree = (tree_dir / "Concordance.cf.tree").read_text()
    assert "Alpha" in cf_tree and ")" in cf_tree
    # The annotated tree carries numeric gCF labels on internal nodes.
    import re
    assert re.search(r"\)\d", cf_tree)
    assert (tree_dir / "Concordance.cf.branch").exists()
    assert (log_dir / "Concordance.txt").exists()


# --- 3. --resume: manifest + stage markers --------------------------------

def _resume_mocks(calls):
    """Stage mocks that also produce the artefacts the resume skip
    logic checks for, recording every invocation in `calls`."""
    genomes = {"0001": "Alpha", "0002": "Beta", "0003": "Gamma",
               "0004": "Delta", "0005": "Epsilon"}
    clusters = [[">0001000001", ">0002000001", ">0003000001", ">0004000001", ">0005000001"]]
    families = ("Protein_Family_1.fasta", "Protein_Family_2.fasta")

    def recorder(name, result):
        def _fn(*args, **kwargs):
            calls.append(name)
            return result
        return _fn

    def process(Input_Directory, Genome_Dir, Log_Dir, Output):
        calls.append("input")
        with open(os.path.join(Log_Dir, "Genome_ID.tsv"), "w") as fh:
            fh.write("Genome ID\tGenome Name\n")
            for gid, name in genomes.items():
                fh.write(gid + "\t" + name + "\n")
        with open(os.path.join(Genome_Dir, "ConcatenatedGenomeFiles"), "w") as fh:
            fh.write(">0001000001\nACD\n")
        return genomes

    def filter_(Protein_Dir, *args, **kwargs):
        calls.append("filter")
        for fam in families:
            with open(os.path.join(Protein_Dir, fam), "w") as fh:
                fh.write(">0001000001\nACD\n")
        return clusters

    def align(Protein_Dir, Alignment_Dir, *args, **kwargs):
        calls.append("align")
        for fam in families:
            with open(os.path.join(Alignment_Dir, fam), "w") as fh:
                fh.write(">0001000001\nACD\n")
        return None

    def concat(Accepted, Alignment_Dir, Concatenated_Dir, Genome_Dictionary,
               GLIMPSe_Output_Dir, Output, Use_Raw=False):
        calls.append("concat")
        for directory in (Concatenated_Dir, GLIMPSe_Output_Dir):
            with open(os.path.join(directory, "Concatenated_Alignment.fasta"), "w") as fh:
                fh.write(">Alpha\nACD\n")
        return 900

    def iqtree(Tree_Dir, Concatenated_Dir, IQTree, Threads, Log_Dir,
               GLIMPSe_Output_Dir, Output, Seed=None):
        calls.append("iqtree")
        with open(os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk"), "w") as fh:
            fh.write("((Alpha,Beta)90/95,(Gamma,Delta)90/95);\n")
        return {"Tool": "IQ-TREE", "Seed": 42, "Command": "cmd"}

    return {
        "Process_Genome_Files": process,
        "ClusterCoreProts_MMseqs": recorder("cluster", (clusters, {">0001000001": "ACD"})),
        "Protein_Family_Filter": filter_,
        "Determine_Protein_Distribution": recorder("distribution", list(families)),
        "ParallelAlignment": align,
        "Calculate_AAI": recorder("aai", None),
        "Concatenate_Alignments": concat,
        "Run_IQTree": iqtree,
        "Run_Concordance": recorder("concordance", {"Tool": "x", "Command": "y", "Gene_Trees": 1}),
        "GenomeID2GenomeName": recorder("rename", None),
        "GLIMPSe_log": recorder("log", None),
    }


def test_resume_skips_completed_stages(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
        first_run_calls = list(calls)
        calls.clear()
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True))
    for stage in ("input", "cluster", "filter", "distribution", "align", "concat", "iqtree"):
        assert first_run_calls.count(stage) == 1
        assert stage not in calls  # nothing re-executed on resume
    # The final writing stage always runs (it is idempotent).
    assert "rename" in calls and "log" in calls
    # The fresh run wrote a manifest and all five stage markers.
    manifest = json.loads((tmp_path / "Run_Manifest.json").read_text())
    assert manifest["engine"] == "modern" and manifest["seed"] == 42
    markers = {p.name for p in (tmp_path / "logs" / "Stage_Markers").glob("*.json")}
    assert markers == {"input_processing.json", "family_identification.json",
                       "alignment.json", "filtering_concatenation.json", "tree.json"}


def test_resume_mismatched_manifest_raises(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
        calls.clear()
        with pytest.raises(gp.PipelineError, match="different run"):
            gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True,
                                                   Protein_Distribution=0.9))
    assert calls == []  # nothing executed against the foreign run


def test_resume_reruns_only_the_interrupted_stage(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
        # Simulate a kill during the tree stage: its marker and final
        # tree are gone, everything upstream is intact.
        os.remove(tmp_path / "logs" / "Stage_Markers" / "tree.json")
        os.remove(tmp_path / "out" / "Final_Tree.nwk")
        alignment_artefact = tmp_path / "alignments" / "Protein_Family_1.fasta"
        alignment_bytes = alignment_artefact.read_bytes()
        calls.clear()
        gp.Core_Pipeline(_mocked_modern_config(tmp_path, Resume=True))
    assert "iqtree" in calls
    for stage in ("input", "cluster", "filter", "distribution", "align", "concat"):
        assert stage not in calls
    assert alignment_artefact.read_bytes() == alignment_bytes  # untouched


def test_fresh_run_ignores_existing_markers(tmp_path):
    calls = []
    with mock.patch.multiple(gp, **_resume_mocks(calls)):
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))
        calls.clear()
        gp.Core_Pipeline(_mocked_modern_config(tmp_path))  # no Resume
    for stage in ("input", "cluster", "filter", "distribution", "align", "concat", "iqtree"):
        assert stage in calls


def test_resume_refuses_unmanifested_directory(tmp_path):
    config = _mocked_modern_config(tmp_path, Resume=True)
    (tmp_path / "genomes" / "stray.fasta").write_text(">x\nACD\n")
    with pytest.raises(gp.PipelineError, match="no manifest"):
        gp.Core_Pipeline(config)


@pytest.mark.skipif(any(shutil.which(t) is None for t in ("mmseqs", "mafft", "iqtree2")),
                    reason="modern-engine tools not on PATH (activate the environment.yml env to run)")
def test_resume_real_run_killed_at_tree_stage(tmp_path, monkeypatch):
    """Real tools, tiny dataset: a first run whose tree stage dies,
    then a --resume run that completes without redoing early stages."""
    import sys as _sys
    from test_e2e import _write_dataset
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    _write_dataset(input_dir)
    argv = ["GLIMPS_Pipeline.py", "-i", input_dir, "-o", output_dir,
            "--engine", "modern", "-t", "2", "--seed", "42"]

    def dying_iqtree(*args, **kwargs):
        raise gp.PipelineError("simulated kill at the tree stage")

    monkeypatch.setattr(_sys, "argv", argv)
    with mock.patch.object(gp, "Run_IQTree", dying_iqtree):
        with pytest.raises(SystemExit) as excinfo:
            gp.main()
    assert excinfo.value.code == 1
    logs = tmp_path / "output" / "Logs"
    markers = {p.name for p in (logs / "Stage_Markers").glob("*.json")}
    assert "tree.json" not in markers
    assert {"input_processing.json", "family_identification.json",
            "alignment.json", "filtering_concatenation.json"} <= markers
    assert (tmp_path / "output" / "Run_Manifest.json").exists()
    mafft_log = (logs / "MAFFT.txt").read_bytes()
    genome_id = (logs / "Genome_ID.tsv").read_bytes()

    monkeypatch.setattr(_sys, "argv", argv + ["--resume"])
    gp.main()  # real Run_IQTree this time; must complete
    tree = (tmp_path / "output" / "GLIMPSe Output" / "Final_Tree.nwk").read_text()
    assert "/" in tree  # SH-aLRT/UFBoot labels present
    # Early stages were NOT re-executed: their logs are byte-identical.
    assert (logs / "MAFFT.txt").read_bytes() == mafft_log
    assert (logs / "Genome_ID.tsv").read_bytes() == genome_id
    assert (logs / "Stage_Markers" / "tree.json").exists()
