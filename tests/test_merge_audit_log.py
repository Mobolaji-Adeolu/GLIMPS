"""Review addition (2026-12-17): the modern engine's merge rounds write
an audit log (Logs/MMseqs_Merges.tsv) of every accepted merge, with the
rule that admitted it and the representatives' alignment identity and
coverage. The log is diagnostic only: merge decisions are unchanged.
"""
from unittest import mock

import GLIMPS_Pipeline as gp

from test_bugfix_claims import _merge_side_effect, _seqs


def _run(tmp_path, clusters, hits, genome_num=6):
    output = mock.Mock()
    seqs = _seqs(*[pid for cluster in clusters for pid in cluster])
    with mock.patch.object(gp, "_mmseqs_run", side_effect=_merge_side_effect(hits)):
        merged = gp.MMseqs_Merge_Round(str(tmp_path), "mmseqs", str(tmp_path),
                                       [c[:] for c in clusters], seqs, genome_num,
                                       1, "cpu", output, 1)
    rows = (tmp_path / "MMseqs_Merges.tsv").read_text().splitlines()
    summary = "".join(call.args[0] for call in output.write.call_args_list)
    return merged, rows, summary


def test_completion_merge_is_logged_with_alignment_stats(tmp_path):
    primary = [">0001000001", ">0002000001", ">0003000001", ">0004000001"]
    secondary = [">0005000001", ">0006000001"]
    hits = "0001000001\t0005000001\t1e-40\t0.450\t0.300\t0.950\n"
    merged, rows, summary = _run(tmp_path, [primary, secondary], hits)
    assert len(merged) == 1  # the merge itself is unchanged by logging
    assert rows[0].startswith("round\tprimary_rep\tsecondary_rep")
    fields = rows[1].split("\t")
    assert fields[:7] == ["1", "0001000001", "0005000001", "4", "2", "6", "completion"]
    assert fields[8:] == ["0.450", "0.300", "0.950"]
    # qcov 0.30 < 0.5: flagged as a possible domain-only merge.
    assert "1 merges (1 family completions, 1 of them with <50% alignment coverage" in summary


def test_below_total_merge_and_old_three_column_hits(tmp_path):
    primary = [">0001000001", ">0002000001"]
    secondary = [">0003000001", ">0004000001"]
    merged, rows, summary = _run(tmp_path, [primary, secondary], "0001000001\t0003000001\t1e-40\n")
    assert len(merged) == 1
    assert rows[1].split("\t")[6] == "below_total"
    assert "0 family completions" in summary


def test_no_merges_writes_header_only(tmp_path):
    clusters = [[">0001000001", ">0002000001"], [">0003000001", ">0004000001"]]
    _, rows, summary = _run(tmp_path, clusters, "")
    assert len(rows) == 1 and "0 merges" in summary


def test_overlapping_sets_summing_to_total_are_not_completions():
    # |A|=4, |B|=2 with one shared genome, N=6: the set sizes sum to
    # the total but the union covers only 5 genomes. The rule label
    # must use the same quantities as _Merge_Allowed — disjointness
    # and the union size — not the sum of the set sizes (the original
    # patch labelled this "completion").
    record = gp._Merge_Record(1, [">0001000001"], [">0005000001"],
                              {"0001", "0002", "0003", "0004"},
                              {"0005", "0001"}, 6, 1e-40, ())
    assert record[6] == "below_total"


def test_disjoint_sets_covering_total_are_completions():
    record = gp._Merge_Record(1, [">0001000001"], [">0005000001"],
                              {"0001", "0002", "0003", "0004"},
                              {"0005", "0006"}, 6, 1e-40, ())
    assert record[6] == "completion"


def test_overlapping_sets_with_full_union_are_not_completions():
    # The union covers all 6 genomes but the sets overlap (sizes sum
    # to 7): not a disjoint completion either.
    record = gp._Merge_Record(1, [">0001000001"], [">0005000001"],
                              {"0001", "0002", "0003", "0004", "0005"},
                              {"0005", "0006"}, 6, 1e-40, ())
    assert record[6] == "below_total"
