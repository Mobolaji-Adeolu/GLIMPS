"""GTDB marker-mode tests (2026-12-20).

The PhyEco marker sets were replaced by the two GTDB sets — bac120
(Bacteria) and ar53 (Archaea), GTDB release R232 — whose HMM profiles
ship in the repo's "GTDB Marker Protein Families" folder. These tests
pin the set catalogue, the shipped profiles, the loader's refusal of
missing profiles, and the manifest behaviour that keeps a pre-replacement
(PhyEco) run from being silently resumed as a GTDB run.
"""
import os

import pytest

import GLIMPS_Pipeline as gp
from glimps import gui_model as model

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MARKER_DIR = os.path.join(REPO_ROOT, "GTDB Marker Protein Families")
LEGACY_PHYCO_SETS = ["bacteria", "archaea", "bacteria_and_archaea",
                     "firmicutes", "gammaproteobacteria", "actinobacteria"]


def _parse(monkeypatch, argv):
    monkeypatch.setattr("sys.argv", ["GLIMPS_Pipeline.py"] + argv)
    return gp.check_arguments()


# --- Set catalogue ---------------------------------------------------------

def test_marker_choices_are_exactly_the_gtdb_sets():
    action = next(a for a in gp.build_parser()._actions
                  if a.dest == "Marker_Proteins")
    assert action.choices == ["bac120", "ar53"]


@pytest.mark.parametrize("set_name", ["bac120", "ar53"])
def test_marker_sets_parse(monkeypatch, set_name):
    args = _parse(monkeypatch, ["-i", "in", "-o", "out", "-m", set_name])
    assert args.Marker_Proteins == set_name


@pytest.mark.parametrize("set_name", LEGACY_PHYCO_SETS)
def test_phyeco_set_names_are_refused(monkeypatch, set_name):
    with pytest.raises(SystemExit):
        _parse(monkeypatch, ["-i", "in", "-o", "out", "-m", set_name])


def test_gui_marker_labels_match_the_gtdb_sets():
    assert model.MARKER_LABELS == {"bac120": "GTDB bac120 (Bacteria)",
                                   "ar53": "GTDB ar53 (Archaea)"}
    action = model.ACTIONS["Marker_Proteins"]
    assert [model.MARKER_LABELS[c] for c in action.choices] == \
        ["GTDB bac120 (Bacteria)", "GTDB ar53 (Archaea)"]


# --- Shipped profiles ------------------------------------------------------

@pytest.mark.parametrize("set_name,expected", [("bac120", 120), ("ar53", 53)])
def test_shipped_profiles_match_the_marker_counts(set_name, expected, tmp_path):
    set_dir = os.path.join(MARKER_DIR, set_name)
    assert os.path.isdir(set_dir)
    files = [f for f in os.listdir(set_dir) if f.endswith(".hmm")]
    assert len(files) == expected  # one profile file per marker
    for name in files:  # each file holds exactly one model
        assert len(gp.Parse_HMM(os.path.join(set_dir, name))) == 1
    assembled = gp.Assemble_Marker_File(MARKER_DIR, set_name,
                                        str(tmp_path / (set_name + ".hmm")))
    names = gp.Parse_HMM(assembled)
    assert len(names) == expected
    assert len(set(names)) == expected  # every marker name is unique


def test_marker_metadata_and_licence_ship_alongside():
    for name in ("bac120_msa_marker_info_r232.tsv",
                 "ar53_msa_marker_info_r232.tsv",
                 "LICENCE_AND_ATTRIBUTION.md"):
        assert os.path.exists(os.path.join(MARKER_DIR, name))


# --- Loader ----------------------------------------------------------------

def _fake_hmm(name):
    return "HMMER3/f\nNAME  %s\n//\n" % name


def test_marker_set_availability(tmp_path):
    assert gp.Marker_Set_Available(MARKER_DIR, "bac120")
    assert gp.Marker_Set_Available(MARKER_DIR, "ar53")
    assert not gp.Marker_Set_Available(str(tmp_path), "bac120")


def test_assemble_marker_file_uses_tsv_order(tmp_path):
    marker_dir = tmp_path / "markers"
    set_dir = marker_dir / "bac120"
    set_dir.mkdir(parents=True)
    (set_dir / "TIGR00002.hmm").write_text(_fake_hmm("Second"))
    (set_dir / "PF00001.1.hmm").write_text(_fake_hmm("First"))
    (marker_dir / "bac120_msa_marker_info_r232.tsv").write_text(
        "Marker Id\tName\nPFAM_PF00001.1\tFirst\nTIGRFAM_TIGR00002\tSecond\n")
    assembled = gp.Assemble_Marker_File(str(marker_dir), "bac120",
                                        str(tmp_path / "out.hmm"))
    assert gp.Parse_HMM(assembled) == ["First", "Second"]


def test_assemble_marker_file_without_tsv_uses_sorted_order(tmp_path):
    set_dir = tmp_path / "ar53"
    set_dir.mkdir()
    (set_dir / "b.hmm").write_text(_fake_hmm("Bee"))
    (set_dir / "a.hmm").write_text(_fake_hmm("Ay"))
    assembled = gp.Assemble_Marker_File(str(tmp_path), "ar53",
                                        str(tmp_path / "out.hmm"))
    assert gp.Parse_HMM(assembled) == ["Ay", "Bee"]


def test_assemble_marker_file_refuses_a_missing_model(tmp_path):
    marker_dir = tmp_path / "markers"
    (marker_dir / "bac120").mkdir(parents=True)
    (marker_dir / "bac120_msa_marker_info_r232.tsv").write_text(
        "Marker Id\tName\nPFAM_PF00001.1\tMissing\n")
    with pytest.raises(gp.PipelineError, match="GTDB marker set"):
        gp.Assemble_Marker_File(str(marker_dir), "bac120",
                                str(tmp_path / "out.hmm"))


def test_find_marker_proteins_assembles_from_the_set_folder(
        tmp_path, out, monkeypatch):
    marker_dir = tmp_path / "markers"
    set_dir = marker_dir / "bac120"
    set_dir.mkdir(parents=True)
    (set_dir / "a.hmm").write_text(_fake_hmm("FakeA"))
    (set_dir / "b.hmm").write_text(_fake_hmm("FakeB"))
    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    (genome_dir / "ConcatenatedGenomeFiles").write_text(">g1_p1\nMPEP\n")
    captured = {}

    def fake_search(names, marker_file, concat, hmmsearch, log_dir, output):
        captured["names"] = names
        captured["marker_file"] = marker_file
        return {}

    monkeypatch.setattr(gp, "Marker_HMMSEARCH", fake_search)
    monkeypatch.setattr(gp, "Create_Named_Prot_Files",
                        lambda *a, **k: None)
    log_dir = tmp_path / "logs"
    log_dir.mkdir()
    gp.Find_Marker_Proteins(str(genome_dir), str(tmp_path), str(tmp_path),
                            {}, "hmmsearch", False, str(log_dir),
                            str(marker_dir), "bac120", out)
    assert captured["names"] == ["FakeA", "FakeB"]
    assert captured["marker_file"] == str(log_dir / "bac120.hmm")
    assert gp.Parse_HMM(captured["marker_file"]) == ["FakeA", "FakeB"]


def test_find_marker_proteins_refuses_a_missing_profile(tmp_path, out):
    with pytest.raises(gp.PipelineError, match="GTDB marker set"):
        gp.Find_Marker_Proteins(str(tmp_path), str(tmp_path), str(tmp_path),
                                {}, "hmmsearch", False, str(tmp_path),
                                str(tmp_path), "bac120", out)


# --- Manifest: a PhyEco-era run must not resume as a GTDB run --------------

def _manifest(marker_proteins):
    config = gp.PipelineConfig(Marker_Proteins=marker_proteins)
    return gp._Run_Manifest(config)


def test_manifest_records_the_marker_set():
    assert _manifest("bac120")["marker_proteins"] == "bac120"
    assert _manifest("")["marker_proteins"] == ""


def test_phyeco_manifest_mismatches_a_gtdb_run():
    stored = _manifest("bacteria")  # a pre-replacement PhyEco run
    assert "marker_proteins" in gp._Manifest_Mismatches(stored, _manifest("bac120"))
    assert "marker_proteins" in gp._Manifest_Mismatches(stored, _manifest(""))


def test_matching_gtdb_manifest_has_no_marker_mismatch():
    assert "marker_proteins" not in gp._Manifest_Mismatches(
        _manifest("ar53"), _manifest("ar53"))


def test_manifest_records_the_marker_threshold_scheme():
    assert _manifest("bac120")["marker_thresholds"] == \
        "gtdb-tk-tigr-nc-pfam-ga"
    assert _manifest("ar53")["marker_thresholds"] == \
        "gtdb-tk-tigr-nc-pfam-ga"
    assert _manifest("")["marker_thresholds"] == ""


def test_blanket_threshold_marker_manifest_refuses_resume():
    # A marker run from before per-model cutoffs has no
    # marker_thresholds field (it used the blanket --incE 1e-20);
    # resuming it under the GTDB-Tk split would mix two schemes.
    stored = _manifest("bac120")
    del stored["marker_thresholds"]
    assert "marker_thresholds" in gp._Manifest_Mismatches(
        stored, _manifest("bac120"))


def test_old_non_marker_manifest_has_no_threshold_mismatch():
    # De novo and target-protein runs do not use marker thresholds,
    # so a pre-field manifest for them must still resume.
    stored = _manifest("")
    del stored["marker_thresholds"]
    assert "marker_thresholds" not in gp._Manifest_Mismatches(
        stored, _manifest(""))


# --- Locating the markers in an installed copy (2026-12-23) ---------------

def test_checkout_marker_dir_found_from_any_working_directory(monkeypatch, tmp_path):
    # Not beside sys.argv[0] (an installed launcher in an env's bin/):
    # the folder is found from the package's own location.
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("sys.argv", [str(tmp_path / "bin" / "glimps")])
    assert os.path.samefile(gp.Locate_Marker_Dir(), MARKER_DIR)


def test_installed_package_marker_dir_preferred(monkeypatch, tmp_path):
    package = tmp_path / "site-packages" / "glimps"
    (package / gp.GTDB_MARKER_PACKAGE / "ar53").mkdir(parents=True)
    monkeypatch.setattr(gp, "__file__", str(package / "pipeline.py"))
    monkeypatch.setattr("sys.argv", [str(tmp_path / "bin" / "glimps")])
    assert gp.Locate_Marker_Dir() == str(package / gp.GTDB_MARKER_PACKAGE)


def test_wheel_carries_the_marker_profiles(tmp_path):
    # pip, Bioconda and the container all install a built copy, so the
    # wheel itself must contain every profile.
    pytest.importorskip("setuptools")
    import subprocess
    import sys
    import zipfile
    build = subprocess.run(
        [sys.executable, "-m", "pip", "wheel", "--no-deps", "--no-build-isolation",
         "-w", str(tmp_path), REPO_ROOT],
        capture_output=True, text=True)
    if build.returncode != 0:
        pytest.skip("wheel build unavailable here: " + build.stderr[-300:])
    wheel = next(tmp_path.glob("glimps-*.whl"))
    names = zipfile.ZipFile(wheel).namelist()
    for set_name, count in (("bac120", 120), ("ar53", 53)):
        profiles = [n for n in names if n.startswith("glimps/gtdb_markers/%s/" % set_name)
                    and n.endswith(".hmm")]
        assert len(profiles) == count
        assert "glimps/gtdb_markers/%s_msa_marker_info_r232.tsv" % set_name in names
    assert "glimps/gtdb_markers/LICENCE_AND_ATTRIBUTION.md" in names
