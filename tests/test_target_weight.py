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
