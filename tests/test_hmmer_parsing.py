"""Phase 2 item 5: realistic HMMER output fixtures for the parsers.

PORTING_NOTES blocker 4: the JACKHMMER/HMMSEARCH parsing loops were
only covered for empty output, because the parsers read the hit's
sequence ID from fixed columns (line[60:90]) of the HMMER3 hit table.
These fixtures reproduce that layout: the 10-digit GLIMPS protein ID
starts at column 60, exactly as in real HMMER 3 --noali output. The
parsers themselves are unchanged.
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


HIT_TABLE_HEADER = (
    "Scores for complete sequences (score includes all domains):\n"
    "   E-value  score  bias    E-value  score  bias    exp  N  Sequence  Description\n"
    "   ------- ------ -----    ------- ------ -----   ---- --  --------  -----------\n"
)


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
        result = gp.Run_JACKHMMER({">TargetProt": "ACDE"}, "targets.fa", "all.fa",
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
        result = gp.Marker_HMMSEARCH(["Alpha", "Beta"], "markers.hmm", "all.fa",
                                     "hmmsearch", str(tmp_path), out)
    assert result == {"Alpha": [">0001000001", ">0002000003"],
                      "Beta": [">0003000002"]}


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
