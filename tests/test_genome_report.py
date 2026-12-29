"""--Genome_Report: clade-specific proteins, pan-genome, quality flags."""
import csv
import itertools
import os
import sys

import pytest

import GLIMPS_Pipeline as gp
from glimps import genome_report as gr


def _copies(*genome_lists):
    table = {}
    for number, genomes in enumerate(genome_lists):
        counts = {}
        for genome in genomes:
            counts[genome] = counts.get(genome, 0) + 1
        table["F%d" % number] = counts
    return table


IDS = ["%04d" % n for n in range(1, 11)]
NAMES = {ID: "Genome-%s" % ID for ID in IDS}


def test_pan_genome_curve_is_the_average_over_all_subsets():
    genomes = IDS[:5]
    copies = _copies(genomes, genomes, genomes[:3], genomes[1:3], genomes[:1], genomes[4:], genomes[1:])
    pan = gr.pan_genome(copies, 5)
    assert (pan["core"], pan["accessory"], pan["unique"], pan["total"]) == (2, 3, 2, 7)
    families = [set(counts) for counts in copies.values()]
    for k, total, core in pan["curve"]:
        subsets = [set(chosen) for chosen in itertools.combinations(genomes, k)]
        assert total == pytest.approx(sum(sum(bool(f & s) for f in families) for s in subsets) / len(subsets))
        assert core == pytest.approx(sum(sum(s <= f for f in families) for s in subsets) / len(subsets))


@pytest.mark.parametrize("alpha", [0.5, 1.5])
def test_growth_exponent_recovers_a_known_power_law(alpha):
    curve, total = [], 0.0
    for k in range(1, 40):
        total += 1000 * k ** -alpha
        curve.append((k, total, 0))
    assert gr.growth_exponent(curve) == pytest.approx(alpha)
    word = "open" if alpha <= 1 else "closed"
    pan = {"alpha": alpha, "new_per_genome": 5.0}
    assert word in gr.growth_sentence(pan, 39)


def test_growth_is_not_judged_without_data():
    assert gr.pan_genome(_copies(IDS[:3], IDS[:1]), 3)["alpha"] is None  # too few genomes
    closed = gr.pan_genome(_copies(IDS, IDS[:5]), 10)                    # nothing unique
    assert closed["alpha"] is None and "complete" in gr.growth_sentence(closed, 10)
    alone = gr.pan_genome(_copies(["0001"], ["0001"]), 1)
    assert (alone["core"], alone["unique"]) == (2, 0)


def test_quality_flags_only_the_defective_genomes():
    families = [IDS + (["0003"] if n < 4 else []) for n in range(40)]       # 0003: 4 of 40 duplicated
    families[10:15] = [[ID for ID in IDS if ID != "0007"]] * 5              # 0007: 5 of 40 missing
    records = {r["id"]: r for r in gr.genome_quality(_copies(*families), IDS)}
    assert {ID: r["flags"] for ID, r in records.items() if r["flags"]} == {
        "0003": ["Unexpected duplicates"], "0007": ["Missing expected families"]}
    assert (records["0007"]["missing"], records["0007"]["expected"], records["0007"]["only_missing"]) == (5, 40, 5)
    assert (records["0003"]["duplicated"], records["0003"]["single"]) == (4, 35)


def test_quality_is_not_assessed_with_too_little_data():
    few_genomes = gr.genome_quality(_copies(*[IDS[:2]] * 40, *[IDS[:1]] * 40), IDS[:3])
    few_families = gr.genome_quality(_copies(*[IDS[:9]] * 5), IDS)
    for records in (few_genomes, few_families):
        assert not any(r["assessed"] or r["flags"] for r in records)


def _groups(newick, names):
    return gr.tree_groups(gp._Clade_Labels(newick), names)


def test_groups_do_not_depend_on_where_the_tree_is_rooted():
    names = {ID: name for ID, name in zip(IDS, "ABCDE")}
    trifurcating = "((A:1,B:1)90/99:1,(C:1,D:1)80/95:1,E:1);"
    rooted = "((A:1,B:1)90/99:1,((C:1,D:1)80/95:1,E:1)90/99:1);"
    sets = [{(g["genomes"], g["support"], g["internal"]) for g in _groups(t, names)} for t in (trifurcating, rooted)]
    assert sets[0] == sets[1]
    assert (frozenset(IDS[:2]), "90/99", True) in sets[0]
    assert (frozenset(IDS[2:5]), "90/99", True) in sets[0]      # the other side of the same branch
    assert (frozenset(IDS[:4]), "", False) in sets[0]           # everything but E
    assert not any(len(genomes) in (1, 5) for genomes, _, _ in sets[0])


def test_tree_names_rewritten_by_the_tree_program_still_match():
    names = {"0001": "E.coli+K", "0002": "B", "0003": "C", "0004": "D"}
    assert _groups("((E.coli_K:1,B:1)9:1,C:1,'D':1);", names)
    assert _groups("((other:1,B:1)9:1,C:1,D:1);", names) is None
    assert _groups("((a_b:1,B:1)9:1,C:1,D:1);", {"0001": "a+b", "0002": "a_b", "0003": "C", "0004": "D"}) is None


def test_clade_specific_counts_genomes_missing_from_the_tree():
    names = {ID: name for ID, name in zip(IDS, "ABCDE")}
    groups = _groups("((A,B)9,C,D);", names)  # E was left out of the tree
    copies = _copies(["0001", "0002", "0002"], ["0001", "0002", "0005"], ["0001"], IDS[:4])
    gr.clade_specific(groups, copies)
    assert {g["genomes"]: g["families"] for g in groups if g["families"]} == {frozenset(IDS[:2]): ["F0"]}


def test_outside_matches_keep_the_best_hit_outside_the_group(tmp_path):
    hits = tmp_path / "Hits.tsv"
    hits.write_text("0001000001\t0002000001\t1e-80\t0.9\t1\n"    # inside the group
                    "0001000001\t0003000002\t1e-20\t0.4\t0.9\n"
                    "0001000001\t0004000001\t1e-30\t0.5\t0.8\n"
                    "0001000002\t0003000002\t1e-2\t0.3\t0.8\n")  # too weak
    group = frozenset(["0001", "0002"])
    assert gr.outside_matches(str(hits), {"0001000001": group, "0001000002": group}) == {
        "0001000001": ("0004000001", 1e-30, 0.5, 0.8)}


def test_original_headers_follow_the_pipeline_numbering(tmp_path, out):
    source, genomes, logs = tmp_path / "in", tmp_path / "genomes", tmp_path / "logs"
    for folder in (source, genomes, logs):
        folder.mkdir()
    (source / "b.faa").write_text(">b1 DnaK\nMKV\n>b2\tGroEL [x]\nMAA\n")
    (source / "a 1.fasta").write_text(">a1 RecA\nMKK\n>a2 empty\n>a3 last\nMV\n")
    (source / "notes.txt").write_text(">no\nM\n")
    assert gp.Process_Genome_Files(str(source), str(genomes), str(logs), out) == {"0001": "a_1", "0002": "b"}
    found, sequences = gr.read_proteins(str(genomes / "ConcatenatedGenomeFiles"), ["0001000003"])
    assert found == {"0001000001", "0001000003", "0002000001", "0002000002"}  # a2 has no sequence
    assert sequences == {"0001000003": "MV"}
    assert gr.original_headers(str(source), (".faa", ".fasta"), {"0001000003", "0002000002"}) == {
        "0001000003": "a3 last", "0002000002": "b2 GroEL [x]"}


def test_families_round_trip_and_unclustered_proteins_are_added(tmp_path):
    path = str(tmp_path / "f.tsv")
    gr.write_families(path, [[">0001000001", ">0002000001"], [], [">0001000002", ">0001000003"]])
    families = gr.read_families(path)
    assert families == {"Protein_Family_1": ["0001000001", "0002000001"],
                        "Protein_Family_3": ["0001000002", "0001000003"]}
    complete = gr.add_unclustered(families, {"0001000001", "0001000002", "0001000003", "0002000001", "0002000009"})
    assert complete["Unclustered_0002000009"] == ["0002000009"] and len(complete) == 3


def test_report_escapes_names_and_explains_a_missing_tree(tmp_path):
    names = {"0001": "<b>x", "0002": "y", "0003": "z", "0004": "w"}
    gr.write_report(str(tmp_path / "r"), names, _copies(*[sorted(names)] * 30, ["0001"]), 0.8, no_clades="No tree <here>")
    page = (tmp_path / "r" / gr.REPORT_FILE).read_text(encoding="utf-8")
    assert "&lt;b&gt;x" in page and "<b>x" not in page and "No tree &lt;here&gt;" in page
    assert not (tmp_path / "r" / "Clades.tsv").exists()


# --- In the pipeline ---------------------------------------------------------

def test_required_tools_and_ignored_modes():
    def tools(*argv):
        return gp.Required_Tools(gp.build_parser().parse_args(list(argv)))
    assert "mmseqs" in tools("--engine", "v1", "--Genome_Report")
    assert "mmseqs" not in tools("--engine", "v1", "--Genome_Report", "--No_Tree")
    assert "mmseqs" not in tools("-m", "bac120", "--Genome_Report")
    config = gp.PipelineConfig(Marker_Proteins="bac120", Genome_Report=True)
    assert any("--Genome_Report" in w for w in gp.Inapplicable_Option_Warnings(config))


def test_older_manifests_resume_without_the_report_only():
    old = gp._Run_Manifest(gp.PipelineConfig())
    del old["genome_report"]
    assert gp._Manifest_Mismatches(old, gp._Run_Manifest(gp.PipelineConfig())) == []
    assert gp._Manifest_Mismatches(old, gp._Run_Manifest(gp.PipelineConfig(Genome_Report=True))) == ["genome_report"]


@pytest.mark.skipif(any(gp.shutil.which(t) is None for t in ("mmseqs", "mafft", "iqtree2")),
                    reason="real tools not on PATH")
def test_end_to_end_report(tmp_path, monkeypatch):
    from test_e2e import _write_dataset
    _write_dataset(str(tmp_path / "in"))
    monkeypatch.setattr(sys, "argv", ["g", "-i", str(tmp_path / "in"), "-o", str(tmp_path / "out"), "-t", "2",
                                      "--seed", "42", "--Fast_Phylogeny", "--Genome_Report"])
    gp.main()
    folder = tmp_path / "out" / "GLIMPSe Output" / gr.REPORT_DIR
    assert sorted(os.listdir(folder)) == ["Clade_Specific_Proteins.tsv", "Clades.tsv", "Genome_Quality.tsv",
                                          "Genome_Report.html", "Pan_Genome_Curve.tsv"]
    with open(folder / "Clades.tsv") as handle:
        assert sum(r["Branch type"] == "internal" for r in csv.DictReader(handle, delimiter="\t")) == 2
