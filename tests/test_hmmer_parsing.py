"""Phase 2 item 5: realistic HMMER output fixtures for the parsers.

CHANGELOG.md: the JACKHMMER/HMMSEARCH parsing loops were
only covered for empty output, because the parsers read the hit's
sequence ID from fixed columns (line[60:90]) of the HMMER3 hit table.
These fixtures reproduce that layout: the 10-digit GLIMPS protein ID
starts at column 60, exactly as in real HMMER 3 --noali output.

Phase 3 item 2 replaced the fixed-column slicing with the field-based
_gp._hmmer_hit_target_id_ parser. These fixtures remain the
characterisation baseline: the field-based parser must produce
identical results on them (and did on fresh real HMMER 3.4 output —
see CHANGELOG.md).
"""
import os
from unittest import mock

import GLIMPS_Pipeline as gp


def hit_line(prot_id):
    """One HMMER3 hit-table row with the sequence ID at columns 60:90
    (space-padded across the full 30-char slice the parser reads; any
    description follows after column 90)."""
    prefix = "    1.3e-35   121.4   0.1   1.5e-35   121.1   0.1    1.1  1"
    line = prefix.ljust(60) + prot_id.ljust(30) + "-"
    assert line[60:90].strip() == prot_id
    return line


def marker_file(tmp_path, profiles):
    """Write a minimal assembled marker file: (name, accession) pairs."""
    path = tmp_path / "markers.hmm"
    path.write_text("".join(
        "HMMER3/f\nNAME  %s\nACC   %s\nGA    40.0 40.0\n"
        "TC    50.0 50.0\nNC    20.0 20.0\n//\n" % profile
        for profile in profiles))
    return str(path)


HIT_TABLE_HEADER = (
    "Scores for complete sequences (score includes all domains):\n"
    "   E-value  score  bias    E-value  score  bias    exp  N  Sequence  Description\n"
    "   ------- ------ -----    ------- ------ -----   ---- --  --------  -----------\n"
)


def test_hmmer_hit_target_id_field_based():
    # Real HMMER 3.4 --noali hit row (compact hit-table layout, as
    # produced by the environment.yml HMMER on the synthetic dataset).
    assert gp._hmmer_hit_target_id(
        "   1.1e-108  350.6   7.5   1.2e-108  350.4   7.5    1.0  1  "
        "0001000001  -") == "0001000001"
    # The committed fixture layout (ID space-padded at columns 60:90).
    assert gp._hmmer_hit_target_id(hit_line("0002000003")) == "0002000003"
    # Non-hit lines yield None: table header/separator, the inclusion
    # divider, domain-annotation rows and headers, statistics lines.
    for line in (
        "   ------- ------ -----    ------- ------ -----   ---- --  --------  -----------",
        "   ------ inclusion threshold ------",
        ">> 0001000001  -",
        "   1 !  350.4   7.5  1.6e-109  1.2e-108       1     150 []       1     150 []       1     150 [] 1.00",
        "Total sequences searched: 32",
        "",
    ):
        assert gp._hmmer_hit_target_id(line) is None, line


def test_jackhmmer_parsing_fixture(tmp_path, out):
    fixture = (
        "# jackhmmer :: search a protein sequence against a protein database\n"
        "Query:       TargetProt [L=150]\n"
        + HIT_TABLE_HEADER
        + hit_line("0001000001") + "\n"
        + hit_line("0002000001") + "\n"
        + hit_line("0001000007") + "\n"   # same genome (0001) as first hit: deduped
        + "   ------ inclusion threshold ------\n"
        + hit_line("0003000001") + "\n"   # below threshold: ignored
    )
    with mock.patch.object(gp.subprocess, "check_output", return_value=fixture):
        result = gp.Run_JACKHMMER([("TargetProt", "TargetProt")], "targets.fa", "all.fa",
                                  "jackhmmer", str(tmp_path), out)
    assert result == {"TargetProt": [">0001000001", ">0002000001"]}
    assert "Query:" in (tmp_path / "JACKHMMER.txt").read_text()


def test_marker_hmmsearch_parsing_fixture(tmp_path, out):
    fixture = (
        "Query:       Alpha [M=120]\n"
        + HIT_TABLE_HEADER
        + hit_line("0001000001") + "\n"
        + hit_line("0002000003") + "\n"
        + "Query:       Beta [M=99]\n"
        + HIT_TABLE_HEADER
        + hit_line("0003000002") + "\n"
        + "   ------ inclusion threshold ------\n"
        + hit_line("0004000009") + "\n"   # below threshold: ignored
    )
    with mock.patch.object(gp.subprocess, "check_output", return_value=fixture):
        result = gp.Marker_HMMSEARCH(
            ["Alpha", "Beta"],
            marker_file(tmp_path, [("Alpha", "TIGR00001"),
                                   ("Beta", "TIGR00002")]),
            "all.fa", "hmmsearch", str(tmp_path), out)
    assert result == {"Alpha": [">0001000001", ">0002000003"],
                      "Beta": [">0003000002"]}


def test_marker_names_match_exactly_not_by_substring(tmp_path, out):
    # ar53 lists Ribosomal_L10 (PF00466) before Ribosomal_L1 (PF00687).
    # The old substring test filed L1's hits under L10 (2026-12-23).
    fixture = (
        "Query:       Ribosomal_L10  [M=100]\n"
        + HIT_TABLE_HEADER
        + hit_line("0001000002") + "\n"
        + "Query:       Ribosomal_L1  [M=200]\n"
        + HIT_TABLE_HEADER
        + hit_line("0001000001") + "\n"
        + hit_line("0002000001") + "\n"
    )
    with mock.patch.object(gp.subprocess, "check_output", return_value=fixture):
        result = gp.Marker_HMMSEARCH(
            ["Ribosomal_L10", "Ribosomal_L1"],
            marker_file(tmp_path, [("Ribosomal_L10", "PF00466.21"),
                                   ("Ribosomal_L1", "PF00687.22")]),
            "all.fa", "hmmsearch", str(tmp_path), out)
    assert result == {"Ribosomal_L10": [">0001000002"],
                      "Ribosomal_L1": [">0001000001", ">0002000001"]}


def test_marker_search_uses_gtdbtk_cutoff_split(tmp_path, out):
    # GTDB-Tk applies TIGRFAM models at --cut_nc and Pfam models at
    # --cut_ga. The TIGR hit below scores between this fixture's NC
    # (20) and GA (40), so --cut_nc accepts it; the Pfam hit scores
    # below its GA, so --cut_ga does not report it. Input order is
    # Pfam-first to pin that merged families keep marker order even
    # though the TIGRFAM search runs first.
    commands = []

    def router(cmd, **kwargs):
        commands.append(cmd)
        subset = open(cmd[3]).read()
        if "--cut_nc" in cmd:
            assert "TigrMarker" in subset and "PfamMarker" not in subset
            return ("Query:       TigrMarker [M=100]\n" + HIT_TABLE_HEADER
                    + hit_line("0001000001") + "\n")
        assert "--cut_ga" in cmd
        assert "PfamMarker" in subset and "TigrMarker" not in subset
        return ("Query:       PfamMarker [M=100]\n" + HIT_TABLE_HEADER
                + "   [No hits detected that satisfy reporting thresholds]\n")

    with mock.patch.object(gp.subprocess, "check_output", side_effect=router):
        result = gp.Marker_HMMSEARCH(
            ["PfamMarker", "TigrMarker"],
            marker_file(tmp_path, [("PfamMarker", "PF00001.1"),
                                   ("TigrMarker", "TIGR00001")]),
            "all.fa", "hmmsearch", str(tmp_path), out)
    assert [cmd[1] for cmd in commands] == ["--cut_nc", "--cut_ga"]
    assert list(result) == ["PfamMarker", "TigrMarker"]
    assert result == {"PfamMarker": [], "TigrMarker": [">0001000001"]}


def test_shipped_marker_names_are_unique_and_parse_exactly():
    # Every shipped profile name must be distinct, so exact matching
    # gives each marker its own family.
    import glob
    import os
    for set_name in ("bac120", "ar53"):
        names = []
        for path in glob.glob(os.path.join(gp.Locate_Marker_Dir(), set_name, "*.hmm")):
            names.extend(gp.Parse_HMM(path))
        assert len(names) == len(set(names)) > 0


class _FakeResult:
    def __init__(self, value):
        self._value = value

    def get(self):
        return self._value


class _FakePool:
    """Synchronous stand-in for multiprocessing.Pool (same-process calls)."""

    def __init__(self, processes=None):
        pass

    def apply_async(self, func, args=()):
        return _FakeResult(func(*args))

    def close(self):
        pass

    def join(self):
        pass


def test_hmm_clustering_parsing_and_merge(tmp_path, out, monkeypatch):
    # Genome_Dir: only the .fasta count (4 genomes) matters here.
    genome_dir = tmp_path / "genomes"; genome_dir.mkdir()
    for g in range(1, 5):
        (genome_dir / ("Genome%d.fasta" % g)).write_text(">x\nACDE\n")
    # Alignment_Dir: one alignment per CD-HIT cluster; profile names are
    # derived from the file stems (Cluster_1 -> cluster index 0, ...).
    alignment_dir = tmp_path / "alignments"; alignment_dir.mkdir()
    (alignment_dir / "Cluster_1.fasta").write_text(">0001000001\nACDE\n")
    (alignment_dir / "Cluster_2.fasta").write_text(">0003000001\nACDE\n")
    log_dir = tmp_path / "logs"; log_dir.mkdir()
    monkeypatch.chdir(tmp_path)  # legacy profile-existence check is CWD-relative

    def router(cmd, **kwargs):
        tool = os.path.basename(cmd[0])
        if tool == "hmmbuild":
            with open(cmd[2], "w") as fh:
                fh.write("HMMER3/f\n")
            return "hb-ok"
        if tool == "hmmsearch":
            if os.path.basename(cmd[8]) == "Cluster_1":
                # Cluster_1's profile hits cluster_2's representative:
                # 2 genomes + 1 genome < 4 total, so the clusters merge.
                return HIT_TABLE_HEADER + hit_line("0003000001") + "\n"
            return ""
        raise AssertionError("unexpected tool %r" % (cmd,))

    clusters = [[">0001000001", ">0002000001"], [">0003000001"]]
    with monkeypatch.context() as m:
        m.setattr(gp.multiprocessing, "Pool", _FakePool)
        with mock.patch.object(gp.subprocess, "check_output", side_effect=router):
            result = gp.HMM_Clustering(str(genome_dir), str(alignment_dir),
                                       "hmmbuild", "hmmsearch",
                                       [c[:] for c in clusters], clusters,
                                       str(log_dir), "reps.fa", 2, out)
    assert result == [[">0001000001", ">0002000001", ">0003000001"]]
    assert (log_dir / "HMMSearch.txt").exists()
