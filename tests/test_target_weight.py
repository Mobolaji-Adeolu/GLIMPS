"""Target mode (-p) and --Alignment_Filtering Weight.

The first tests need no external tools. The last runs both together
with the real tools on the synthetic data set of tests/test_e2e.py,
and is skipped when a tool is missing."""
import shutil
import sys
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp
from test_e2e import _read_fasta, _write_dataset
from test_hmmer_parsing import HIT_TABLE_HEADER, hit_line


class _Out:
    def write(self, _): pass
    def error(self, _): pass


def _targets(tmp_path, headers):
    path = tmp_path / "targets.fa"
    path.write_text("".join(">%s\nACDE\n" % header for header in headers))
    return str(path)


def _search(tmp_path, headers, hits):
    """Runs Run_JACKHMMER on fake output with one block per target."""
    path = _targets(tmp_path, headers)
    text = ""
    for header, ids in zip(headers, hits):
        words = header.split(None, 1)
        text += "Query:       %s  [L=4]\n" % words[0]
        if len(words) > 1:
            text += "Description: %s\n" % words[1]
        text += "\n" + HIT_TABLE_HEADER + "".join(hit_line(i) + "\n" for i in ids) + "//\n"
    with mock.patch.object(gp.subprocess, "check_output", return_value=text):
        return gp.Run_JACKHMMER(gp.Read_Target_Queries(path), path, "all.fa", "jackhmmer", str(tmp_path), _Out())


@pytest.mark.parametrize("headers", [
    ["gene1", "gene10", "gene2"],                                         # one name inside another
    ["WP_1.1 ABC transporter [E. coli]", "WP_2.1 ABC transporter [E. coli]", "WP_3.1 x"],  # same description
    ["WP_1.1", "WP_2.1", "WP_3.1"],                                       # accession only
    ["geneA some protein", "geneB some protein", "geneC other"],          # name and description
    ["sp|P1|A_ECOLI Protein A OS=E", "sp|P2|B_ECOLI Protein B OS=E", "tr|P3|C_ECOLI C"],   # UniProt
    ["same", "same", "SAME"],                                             # repeated names
])
def test_every_target_keeps_its_own_family(tmp_path, headers):
    hits = [["0001000001", "0002000001"], ["0001000002", "0002000002"], ["0001000003", "0003000003"]]
    families = _search(tmp_path, headers, hits)
    assert list(families.values()) == [[">" + i for i in ids] for ids in hits]
    assert len({name.lower() for name in families}) == 3


def test_family_names_are_safe_file_names(tmp_path):
    path = _targets(tmp_path, ["a/b\tc*?\"<>;:d", "x " + "long " * 100, ""])
    names = [name for _, name in gp.Read_Target_Queries(path)]
    assert names[0] == "a_b_c_______d"
    assert len(names[1]) == gp.TARGET_NAME_MAX
    assert names[2] == "Target_3"


def test_results_that_do_not_match_the_targets_stop_the_run(tmp_path):
    with mock.patch.object(gp.subprocess, "check_output", return_value="Query:  other  [L=4]\n"):
        with pytest.raises(gp.PipelineError, match="do not match the target file"):
            gp.Run_JACKHMMER([("geneA", "geneA")], "t.fa", "all.fa", "jackhmmer", str(tmp_path), _Out())


def test_extra_copies_do_not_count_towards_the_threshold(tmp_path):
    """-d counts genomes: six proteins from two of four genomes is 50%."""
    genomes = {"%04d" % g: "G%d" % g for g in range(1, 5)}
    hits = [["%04d%06d" % (g, copy) for copy in range(3) for g in (1, 2)],
            ["%04d000009" % g for g in range(1, 5)]]
    families = _search(tmp_path, ["copies", "wide"], hits)
    assert gp.Determine_Protein_Distribution(0.8, families, genomes, _Out()) == ["wide.fasta"]


@pytest.mark.parametrize("content", [None, "", "not fasta\n"])
def test_unusable_target_file_stops_before_clearing_old_results(tmp_path, monkeypatch, content):
    old = tmp_path / "output" / "GLIMPSe Output" / "Final_Tree.nwk"
    old.parent.mkdir(parents=True)
    old.write_text("old")
    targets = tmp_path / "targets.fa"
    if content is not None:
        targets.write_text(content)
    monkeypatch.setattr(sys, "argv", ["GLIMPS_Pipeline.py", "-i", str(tmp_path), "-o", str(tmp_path / "output"),
                                      "-p", str(targets)])
    with pytest.raises(SystemExit) as stop:
        gp.main()
    assert stop.value.code == 1
    assert old.read_text() == "old"


def test_resume_refuses_an_edited_target_file(tmp_path):
    path = _targets(tmp_path, ["geneA"])
    config = gp.PipelineConfig(Input_Directory=str(tmp_path), Target_Proteins=path)
    before = gp._Run_Manifest(config)
    assert gp._Manifest_Mismatches(before, gp._Run_Manifest(config)) == []
    _targets(tmp_path, ["geneA", "geneB"])
    assert gp._Manifest_Mismatches(before, gp._Run_Manifest(config)) == ["target_checksum"]


def test_weighted_alignment_with_a_missing_genome(tmp_path):
    """The gap row for a genome without the family used to be glued to
    the last sequence, which corrupted the supermatrix."""
    (tmp_path / "Fam.fasta").write_text(">0001000001\nAB\n>0002000001\nAC\n")
    scores = "header\n\t\tcol\t0.0\n\t\tcol\t1.0\n"
    genomes = {"0001": "G1", "0002": "G2", "0003": "G3"}
    with mock.patch.object(gp.subprocess, "check_output", return_value=scores):
        gp.Create_Weighted_Alignments(str(tmp_path), ["Fam.fasta"], "trimal", _Out())
    gp.Insert_Filler_Sequences(["Fam.fasta"], str(tmp_path), genomes)
    assert _read_fasta(str(tmp_path / "Weighted_Fam.fasta")) == {
        "0001000001": "A" + "B" * 10, "0002000001": "A" + "C" * 10, "0003": "-" * 11}


@pytest.mark.skipif(any(shutil.which(tool) is None for tool in ("jackhmmer", "mafft", "trimal")),
                    reason="Bioconda tools not on PATH")
def test_target_and_weight_modes_with_real_tools(tmp_path, monkeypatch):
    input_dir = tmp_path / "input"
    _write_dataset(str(input_dir))
    shared = list(_read_fasta(str(input_dir / "Genome1.fasta")).values())[:6]
    # Genome4 loses the first family, so it needs a row of gaps there.
    records = _read_fasta(str(input_dir / "Genome4.fasta"))
    del records["prot1"]
    (input_dir / "Genome4.fasta").write_text("".join(">%s\n%s\n" % item for item in records.items()))
    targets = tmp_path / "targets.fa"
    targets.write_text("".join(">sp|P%d|X%d_ECOLI Same description OS=E\n%s\n" % (n, n, seq)
                               for n, seq in enumerate(shared, 1)))
    monkeypatch.setattr(sys, "argv", ["GLIMPS_Pipeline.py", "-i", str(input_dir), "-o", str(tmp_path / "output"),
                                      "-p", str(targets), "-f", "Weight", "-d", "0.7", "--PAMatrix", "--No_Tree",
                                      "-t", "2"])
    gp.main()
    out = tmp_path / "output" / "GLIMPSe Output"
    rows = [line.split("\t") for line in (out / "PA_Matrix.tsv").read_text().splitlines()[1:]]
    assert sorted(row[0][:8] for row in rows) == ["X%d_ECOLI" % n for n in range(1, 7)]
    assert sum(row[1:].count("1") for row in rows) == 23
    matrix = _read_fasta(str(out / "Concatenated_Alignment.fasta"))
    # 150 columns per family, each repeated 10 times (trimAl scores only
    # the sequences present, so a missing genome does not lower a weight).
    assert {name: len(seq) for name, seq in matrix.items()} == {"Genome%d" % n: 9000 for n in range(1, 5)}
    assert matrix["Genome4"].count("-") == 1500
