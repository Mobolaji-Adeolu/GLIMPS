"""--Genome_Report: pan-genome summary, quality flags and data files."""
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
    families = [IDS + (["0003"] if n < 12 else []) for n in range(160)]     # 0003: 12 of 140 duplicated
    families[40:60] = [[ID for ID in IDS if ID != "0007"]] * 20             # 0007: 20 of 160 missing
    records = {r["id"]: r for r in gr.genome_quality(_copies(*families), IDS)}
    assert {ID: r["flags"] for ID, r in records.items() if r["flags"]} == {
        "0003": ["Unexpected duplicates"], "0007": ["Missing expected families"]}
    assert (records["0007"]["missing"], records["0007"]["expected"]) == (20, 160)
    assert (records["0003"]["duplicated"], records["0003"]["single"]) == (12, 140)


def test_quality_is_not_assessed_with_too_little_data():
    few_genomes = gr.genome_quality(_copies(*[IDS[:2]] * 140, *[IDS[:1]] * 140), IDS[:3])
    few_families = gr.genome_quality(_copies(*[IDS[:9]] * 99), IDS)
    for records in (few_genomes, few_families):
        assert not any(r["assessed"] or r["flags"] for r in records)


SIZES = {"bac120": 120, "ar53": 53}


def _hits(found, doubled=0):
    return {"m%d" % n: {"a%d" % n, "b%d" % n} if n < doubled else {"a%d" % n} for n in range(found)}


@pytest.mark.parametrize("hits, chosen, assessed, mixed", [
    ({"bac120": _hits(120, 18), "ar53": _hits(8, 5)}, "bac120", True, False),  # exactly 15%
    ({"bac120": _hits(120, 19)}, "bac120", True, True),
    ({"bac120": _hits(100, 16)}, "bac120", True, True),                        # share of the markers found
    ({"bac120": _hits(20), "ar53": _hits(50)}, "ar53", True, False),           # an archaeon
    ({"bac120": _hits(118), "ar53": _hits(50)}, "bac120", True, True),         # a bacterium and an archaeon
    ({"bac120": _hits(59, 59)}, "bac120", False, False),                       # too few to judge
    ({}, "bac120", False, False)])
def test_marker_check(hits, chosen, assessed, mixed):
    record = gr.marker_check(hits, SIZES)
    assert (record["set"], record["assessed"], record["mixed"]) == (chosen, assessed, mixed)


def test_marker_hits_count_proteins_not_lines(tmp_path):
    (tmp_path / "a.tbl").write_text("# target\n0001000001 - S9 PF1 1e-9\n0001000002 - S9 PF1 1e-9\n")
    (tmp_path / "b.tbl").write_text("0001000001 - uvrA TIGR1 1e-9\n0001000001 - uvrA TIGR1 1e-9\n#\n")
    assert gr.marker_hits([tmp_path / "a.tbl", tmp_path / "b.tbl"], {}) == {
        "S9": {"0001000001", "0001000002"}, "uvrA": {"0001000001"}}


def test_mixed_genome_is_flagged_in_the_table_and_page(tmp_path):
    names = {"0001": "clean", "0002": "mixture", "0003": "scrap"}  # too few genomes for the family check
    families = {"Protein_Family_%d" % n: ["%s%06d" % (ID, n) for ID in names] for n in range(1, 31)}
    markers = {"0001": gr.marker_check({"bac120": _hits(120, 2)}, SIZES),
               "0002": gr.marker_check({"bac120": _hits(120, 60)}, SIZES),
               "0003": gr.marker_check({"bac120": _hits(3)}, SIZES)}
    gr.write_report(str(tmp_path), names, families, 0.8, {}, markers=markers)
    with open(tmp_path / "Genome_Quality.tsv") as handle:
        rows = {r["genome"]: r for r in csv.DictReader(handle, delimiter="\t")}
    assert [(r["flag_mixed"], r["markers_assessed"], r["assessed"]) for r in rows.values()] == [
        ("no", "yes", "no"), ("yes", "yes", "no"), ("no", "no", "no")]
    assert (rows["mixture"]["markers_extra_copies"], rows["mixture"]["markers_extra_percent"]) == ("60", "50.00")
    page = (tmp_path / gr.REPORT_FILE).read_text(encoding="utf-8")
    gr.write_report(str(tmp_path), names, families, 0.8, {})  # without --Marker_Check
    assert "marker" not in (tmp_path / "Genome_Quality.tsv").read_text()
    assert "arker" not in (tmp_path / gr.REPORT_FILE).read_text(encoding="utf-8")
    assert "1 of 3 genomes flagged" in page and gr.MIXED in page and "3 of 120 (too few to judge)" in page
    assert "Missing and duplicated families were not assessed" in page and "<th>Missing</th>" not in page


def test_original_headers_follow_the_pipeline_numbering(tmp_path, out):
    source, genomes, logs = tmp_path / "in", tmp_path / "genomes", tmp_path / "logs"
    for folder in (source, genomes, logs):
        folder.mkdir()
    (source / "b.faa").write_text('>b1 DnaK\nMKV\n>b2\tthe "GroEL" [x]\nMAA\n')
    (source / "a 1.fasta").write_text(">a1 RecA\nMKK\n>a2 empty\n>a3 last\nMV\n")
    (source / "notes.txt").write_text(">no\nM\n")
    assert gp.Process_Genome_Files(str(source), str(genomes), str(logs), out) == {"0001": "a_1", "0002": "b"}
    headers = gr.original_headers(str(source), (".faa", ".fasta"))
    assert headers == {"0001000001": "a1 RecA", "0001000002": "a2 empty", "0001000003": "a3 last",
                       "0002000001": "b1 DnaK", "0002000002": "b2 the 'GroEL' [x]"}
    sequences = gp.Parse_Fasta(str(genomes / "ConcatenatedGenomeFiles"))
    families = gr.all_families([[], [">0001000001", ">0002000001"]], sequences)
    assert families == {"Protein_Family_2": ["0001000001", "0002000001"],  # numbered as in the PA matrix
                        "Unclustered_0001000003": ["0001000003"],         # a2 has no sequence
                        "Unclustered_0002000002": ["0002000002"]}


def test_data_files_agree_with_each_other(tmp_path):
    names = {"0001": "<b>x", "0002": "y", "0003": "z", "0004": "w"}
    families = {"Protein_Family_%d" % n: ["%s%06d" % (ID, n) for ID in names] for n in range(1, 31)}
    families.update({"Protein_Family_%d" % n: ["%s%06d" % (ID, n) for ID in names] for n in range(32, 112)})
    families["Protein_Family_31"] = ["0001000031", "0001000032", "0002000031"]
    families["Unclustered_0003000040"] = ["0003000040"]
    gr.write_report(str(tmp_path), names, families, 0.8, {"0003000040": "p40 odd protein"})
    page = (tmp_path / gr.REPORT_FILE).read_text(encoding="utf-8")
    assert "&lt;b&gt;x" in page and "<b>x" not in page
    assert "<svg" not in page and "Run GLIMPS with --AAI and --POCP" in page
    assert sorted(os.listdir(tmp_path)) == sorted([gr.REPORT_FILE] + [name for name in gr.ALWAYS_WRITTEN])

    def rows(name):
        with open(tmp_path / name) as handle:
            return list(csv.DictReader(handle, delimiter="\t"))
    listed = {r["family"]: r for r in rows("Families.tsv")}
    numbers = {r.pop("family"): r for r in rows("Family_Copy_Numbers.tsv")}
    members = rows("Family_Members.tsv")
    summary = {r["measure"]: r["value"] for r in rows("Pan_Genome_Summary.tsv")}
    assert set(listed) == set(numbers) == {r["family"] for r in members} == set(families)
    assert numbers["Protein_Family_31"] == {"<b>x": "2", "y": "1", "z": "0", "w": "0"}
    assert [listed[f]["category"] for f in ("Protein_Family_1", "Protein_Family_31", "Unclustered_0003000040")] == [
        "core", "accessory", "unique"]
    assert members[-1] == {"family": "Unclustered_0003000040", "genome": "z", "protein": "p40",
                           "description": "odd protein"}
    assert (summary["families"], summary["core_families"], summary["proteins"]) == ("112", "110", str(len(members)))
    assert summary["growth_alpha"] == "NA"  # four genomes are too few


def test_tree_order():
    names = ["A", "E.coli+K", "C", "D"]
    assert gr.tree_order("((D:1,'E.coli_K':2)98.5/100:1,A:1);", names) == [3, 1, 0, 2]  # C left out of the tree
    assert gr.tree_order("((D:1,X:2)9:1,A:1);", names) is None
    # IQ-TREE writes one "_" per byte of an accented letter
    assert gr.tree_order("(S__o_1,b);", ["b", "S\u00e3o_1"]) == [1, 0]
    assert gr.tree_order("(a_b,c,d);", ["a+b", "a_b", "c", "d"]) is None


def test_genus_summary_is_added_to_the_page_and_can_be_repeated(tmp_path):
    names = ["</script>x", "B", "C"]
    folder = tmp_path
    gr.write_report(str(folder), dict(zip(IDS, names)), {"Protein_Family_1": ["0001000001"]}, 0.8, {}, ["aai"])
    before = (folder / gr.REPORT_FILE).read_text(encoding="utf-8")
    assert "added when the run finishes" in before
    (tmp_path / "AAI_Matrix.tsv").write_text(
        "\t" + "\t".join(names) + "\n%s\t1\t0.955\tN/A\nB\t0.955\t1\t0.92\nC\tN/A\t0.92\t1" % names[0])
    (tmp_path / "PoCP_Matrix.tsv").write_text(
        "\t" + "\t".join(names) + "\n%s\t1.0\t0.8\t0.449\nB\t0.8\t1.0\t0.45\nC\t0.449\t0.45\t1.0" % names[0])
    assert "PoCP_Matrix.tsv" not in before and 'href="Families.tsv"' in before
    pages = []
    for _ in range(2):
        gr.finish_report(str(folder), names, "")
        pages.append((folder / gr.REPORT_FILE).read_text(encoding="utf-8"))
    assert pages[0] == pages[1]
    assert "added when the run finishes" not in pages[0] and "no tree was built" in pages[0]
    listed = [name for name, _ in gr.DATA_FILES if 'href="%s"' % name in pages[0]]
    assert listed == list(gr.ALWAYS_WRITTEN) + ["AAI_Matrix.tsv", "PoCP_Matrix.tsv", gr.PAIRS_FILE]
    assert pages[0].count("<svg") == 2 and "</script>x" not in pages[0]
    marks = [svg.rindex("<path") == svg.index('<path class="mark"') for svg in pages[0].split("<svg")[1:]]
    assert marks == [True, True]  # drawn last, so the squares do not cover them
    assert pages[0].count('class="na" d="M') == 1  # only the AAI heatmap has a gap
    assert (folder / gr.PAIRS_FILE).read_text().splitlines()[1:] == [
        "</script>x\tB\t95.50\tyes\tyes\t80.00\tyes\tno",
        "</script>x\tC\tNA\tNA\tNA\t44.90\tno\tno",
        "B\tC\t92.00\tno\tno\t45.00\tno\tyes"]


# --- In the pipeline ---------------------------------------------------------

def test_required_tools_and_ignored_modes():
    def tools(*argv):
        return gp.Required_Tools(gp.build_parser().parse_args(list(argv)))
    for engine in ("v1", "v2"):
        assert tools("--engine", engine, "--Genome_Report") == tools("--engine", engine) == tools(
            "--engine", engine, "--Marker_Check")
        assert tools("--engine", engine, "--Genome_Report", "--Marker_Check") == tools("--engine", engine) | {"hmmsearch"}
        assert "hmmsearch" not in tools("--engine", engine, "--Genome_Report", "--Marker_Check", "-p", "x.fasta")
    config = gp.PipelineConfig(Marker_Proteins="bac120", Genome_Report=True)
    assert any("--Genome_Report" in w for w in gp.Inapplicable_Option_Warnings(config))
    alone = gp.Inapplicable_Option_Warnings(gp.PipelineConfig(Marker_Check=True))
    assert any("--Marker_Check" in w for w in alone)
    assert gp.Inapplicable_Option_Warnings(gp.PipelineConfig(Marker_Check=True, Genome_Report=True)) == []


def test_older_manifests_resume_without_the_report_only():
    old = gp._Run_Manifest(gp.PipelineConfig())
    del old["genome_report"], old["marker_check"]
    assert gp._Manifest_Mismatches(old, gp._Run_Manifest(gp.PipelineConfig())) == []
    assert gp._Manifest_Mismatches(old, gp._Run_Manifest(gp.PipelineConfig(Genome_Report=True))) == ["genome_report"]
    assert gp._Manifest_Mismatches(old, gp._Run_Manifest(gp.PipelineConfig(Marker_Check=True))) == ["marker_check"]


@pytest.mark.skipif(any(gp.shutil.which(t) is None for t in ("mmseqs", "mafft", "iqtree2")),
                    reason="real tools not on PATH")
def test_end_to_end_report(tmp_path, monkeypatch):
    from test_e2e import _write_dataset
    _write_dataset(str(tmp_path / "in"))
    monkeypatch.setattr(sys, "argv", ["g", "-i", str(tmp_path / "in"), "-o", str(tmp_path / "out"), "-t", "2",
                                      "--seed", "42", "--Fast_Phylogeny", "--Genome_Report", "--POCP"])
    gp.main()
    folder = tmp_path / "out" / "GLIMPSe Output"
    made = set(os.listdir(folder))
    assert made == {gr.REPORT_FILE, "PoCP_Matrix.tsv", gr.PAIRS_FILE, "Final_Tree.nwk",
                    "Concatenated_Alignment.fasta"} | set(gr.ALWAYS_WRITTEN)
    page = (folder / gr.REPORT_FILE).read_text(encoding="utf-8")
    assert all('href="%s"' % name in page for name in made - {gr.REPORT_FILE})
    with open(folder / "Families.tsv") as handle:
        assert sum(r["category"] == "core" for r in csv.DictReader(handle, delimiter="\t")) == 6
