"""Parse_Clusters end-of-file flush tests.

The Python 2 parser merged each accumulated CD-HIT cluster into the
result only when the NEXT cluster header line appeared, so the final
cluster of every .clstr file was silently dropped. The fix flushes
the trailing cluster at EOF (BJ's decision, 2026-12-16). Parse_Clusters
is called only by Run_CDHIT (the legacy engine's clustering), so these
tests pin the legacy behaviour change and the unchanged behaviour of
every non-final cluster.

Fixture format mirrors tests/test_pure_functions.py: representative
member lines end in '*', other member lines do not; protein IDs are
'>' plus 10 digits, as the parser's regex extracts.
"""
import GLIMPS_Pipeline as gp


def _parse(tmp_path, text, clusters=None):
    base = tmp_path / "clusters"
    (tmp_path / "clusters.clstr").write_text(text)
    return gp.Parse_Clusters([] if clusters is None else clusters, str(base))


# --- (a) the trailing cluster is no longer dropped ----------------------
def test_trailing_multi_genome_cluster_is_kept(tmp_path):
    # No trailing header: before the fix only Cluster 0 came back.
    result = _parse(tmp_path,
                    ">Cluster 0\n"
                    "0\t100aa, >0001000001... *\n"
                    "1\t100aa, >0002000001... \n"
                    ">Cluster 1\n"
                    "0\t100aa, >0003000001... *\n"
                    "1\t100aa, >0001000002... \n"
                    "2\t100aa, >0002000002... \n")
    assert result == [
        [">0001000001", ">0002000001"],
        [">0003000001", ">0001000002", ">0002000002"],
    ]


def test_trailing_cluster_merges_preexisting_clusters(tmp_path):
    # Run_CDHIT feeds Parse_Clusters the clusters accumulated by the
    # earlier cascade rounds; a trailing cluster whose member is an
    # earlier cluster's representative must merge that cluster in,
    # exactly as a header-flushed cluster does.
    result = _parse(tmp_path,
                    ">Cluster 0\n"
                    "0\t100aa, >0003000001... *\n"
                    "1\t100aa, >0001000001... \n",
                    clusters=[[">0001000001", ">0002000001"]])
    assert result == [[">0003000001", ">0001000001", ">0002000001"]]


# --- (b) a single-cluster file yields its one cluster -------------------
def test_single_cluster_file(tmp_path):
    result = _parse(tmp_path,
                    ">Cluster 0\n"
                    "0\t100aa, >0001000001... *\n"
                    "1\t100aa, >0002000001... \n")
    assert result == [[">0001000001", ">0002000001"]]


def test_single_singleton_cluster_file(tmp_path):
    result = _parse(tmp_path,
                    ">Cluster 0\n"
                    "0\t100aa, >0001000001... *\n")
    assert result == [[">0001000001"]]


# --- (c) no spurious cluster from empty input ---------------------------
def test_empty_file(tmp_path):
    assert _parse(tmp_path, "") == []


def test_header_only_file(tmp_path):
    assert _parse(tmp_path, ">Cluster 0\n") == []


# --- (d) non-final clusters are unchanged vs the pre-fix parser ---------
_THREE_CLUSTERS = (
    ">Cluster 0\n"
    "0\t100aa, >0001000001... *\n"
    "1\t100aa, >0002000001... \n"
    ">Cluster 1\n"
    "0\t100aa, >0001000002... *\n"
    "1\t100aa, >0002000002... \n"
    ">Cluster 2\n"
    "0\t100aa, >0003000001... *\n"
)
_EXPECTED_THREE = [
    [">0001000001", ">0002000001"],
    [">0001000002", ">0002000002"],
    [">0003000001"],
]


def test_nonfinal_clusters_match_prefix_behaviour_with_trailing_header(tmp_path):
    # The pre-fix workaround fixture (trailing header flushing the last
    # cluster) must produce byte-identical contents and order.
    assert _parse(tmp_path, _THREE_CLUSTERS + ">Cluster 3\n") == _EXPECTED_THREE


def test_same_result_without_trailing_header(tmp_path):
    # Post-fix, dropping the workaround header changes nothing.
    assert _parse(tmp_path, _THREE_CLUSTERS) == _EXPECTED_THREE
