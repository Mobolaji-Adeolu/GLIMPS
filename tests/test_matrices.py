"""PA / POCP matrix and distribution-filter characterisation tests.

Expected matrices below were hand-computed from the fixture clusters.
"""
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


def test_build_pocp_hand_computed(tmp_path):
    # From PA strings G1=111 (3), G2=110 (2), G3=100 (1):
    # POCP(i,j) = shared / mean(count_i, count_j)
    prot_matrix = {"0001": "111", "0002": "110", "0003": "100"}
    gp.Build_POCP(str(tmp_path), GENOMES, prot_matrix, "\tG1\tG2\tG3")
    assert (tmp_path / "PoCP_Matrix.tsv").read_text() == (
        "\tG1\tG2\tG3"
        "\nG1\t1.0\t0.8\t0.5"
        "\nG2\t0.8\t1.0\t0.6666666666666666"
        "\nG3\t0.5\t0.6666666666666666\t1.0"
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
