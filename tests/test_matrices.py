"""PA / POCP matrix and distribution-filter characterisation tests.

Expected matrices below were hand-computed from the fixture clusters.
"""
from unittest import mock
import pytest

import GLIMPS_Pipeline as gp

GENOMES = {"0001": "G1", "0002": "G2", "0003": "G3"}
# Family 1: genomes 1,2 | Family 2: genomes 1,2,3 | Family 3: genome 1 only
CLUSTERS = [
    [">0001000001", ">0002000001"],
    [">0001000002", ">0002000002", ">0003000001"],
    [">0001000003"],
]


def test_build_pa_matrix(tmp_path, out):
    prot_matrix, header = gp.Build_PAMatrix(CLUSTERS, str(tmp_path), GENOMES, out)
    assert header == "\tG1\tG2\tG3"
    # Rows are ordered by descending distribution (family 2, then 1, then 3)
    # in the returned per-genome strings, including the singleton family.
    assert prot_matrix == {"0001": "111", "0002": "110", "0003": "100"}
    # ...but only families present in >1 genome are written to the file.
    assert (tmp_path / "PA_Matrix.tsv").read_text() == (
        "\tG1\tG2\tG3"
        "\nProtein_Family_2\t1\t1\t1"
        "\nProtein_Family_1\t1\t1\t0"
    )


def test_build_pa_matrix_dict_input(tmp_path, out):
    prot_matrix, header = gp.Build_PAMatrix(
        {"FamA": [">0001000001", ">0003000001"]}, str(tmp_path), GENOMES, out)
    assert header == "\tG1\tG2\tG3"
    assert prot_matrix == {"0001": "1", "0002": "0", "0003": "1"}


def test_build_pocp_hand_computed(tmp_path, out):
    # Qin et al. (2014) via a mocked MMseqs2 search. Proteomes: G1 = 5,
    # G2 = 4, G3 = 3 proteins. Qualifying hits: two G1 proteins match
    # G2, two G2 proteins match G1 -> PoCP(G1,G2) = 4/9; one G1 protein
    # matches G3 and one G3 protein matches G1 -> 2/8; one G2 protein
    # matches G3 and one G3 protein matches G2 -> 2/7.
    genome_dir = tmp_path / "genomes"; genome_dir.mkdir()
    proteome = ["0001%06d" % i for i in range(1, 6)] + ["0002%06d" % i for i in range(1, 5)] + \
        ["0003%06d" % i for i in range(1, 4)]
    (genome_dir / "ConcatenatedGenomeFiles").write_text("".join(">%s\nACD\n" % p for p in proteome))
    hits = [("0001000001", "0002000001"), ("0001000002", "0002000002"),
            ("0002000001", "0001000001"), ("0002000002", "0001000002"),
            ("0001000003", "0003000001"), ("0003000001", "0001000003"),
            ("0002000003", "0003000002"), ("0003000002", "0002000003")]

    def fake_run(MMseqs, Args, Log_Dir):
        with open(Args[3], "w") as fh:
            for q, t in hits:
                fh.write("%s\t%s\t1e-50\t0.9\t0.95\n" % (q, t))

    with mock.patch.object(gp, "_mmseqs_run", fake_run):
        gp.Build_POCP(str(tmp_path), GENOMES, str(genome_dir), "mmseqs", 2, str(tmp_path), out)
    assert (tmp_path / "PoCP_Matrix.tsv").read_text() == (
        "\tG1\tG2\tG3"
        "\nG1\t1.0\t0.4444444444444444\t0.25"
        "\nG2\t0.4444444444444444\t1.0\t0.2857142857142857"
        "\nG3\t0.25\t0.2857142857142857\t1.0"
    )


# --- Determine_Protein_Distribution --------------------------------------
def test_distribution_list_input_threshold(tmp_path, out):
    # 3 genomes, threshold 0.8 -> need >= 2.4 members, i.e. only family 1.
    clusters = [[">a", ">b", ">c"], [">a", ">b"]]
    assert gp.Determine_Protein_Distribution(0.8, clusters, GENOMES, out) == \
        ["Protein_Family_1.fasta"]


def test_distribution_dict_input_threshold(tmp_path, out):
    clusters = {"FamA": [">a", ">b"], "FamB": [">a", ">b", ">c"]}
    assert gp.Determine_Protein_Distribution(0.5, clusters, GENOMES, out) == \
        ["FamA.fasta", "FamB.fasta"]


def test_distribution_none_pass_raises(tmp_path, out):
    # Phase 2: was sys.exit() (status 0 despite the failed run); now a
    # PipelineError carrying the same message, so the CLI exits non-zero.
    with pytest.raises(gp.PipelineError, match="No identified proteins"):
        gp.Determine_Protein_Distribution(1.0, [[">a", ">b"]], GENOMES, out)
