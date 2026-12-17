"""Review round 3 (2026-12-17): optional GPU path for the PoCP search.

MMseqs2 is mocked (the suite's standing pattern); no GPU is needed.
"""
from unittest import mock

import pytest

import GLIMPS_Pipeline as gp

GENOMES = {"0001": "A", "0002": "B"}
ROWS = "0001000001\t0002000001\t1e-30\t0.8\t0.9\n0002000001\t0001000001\t1e-30\t0.8\t0.9\n"


@pytest.fixture(autouse=True)
def _reset_gpu_flag():
    gp._Mmseqs_GPU_Search_Unavailable = False
    yield
    gp._Mmseqs_GPU_Search_Unavailable = False


def _run(tmp_path, out, gpu_mode, fail_gpu=False):
    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir(exist_ok=True)
    (genome_dir / "ConcatenatedGenomeFiles").write_text(">0001000001\nACD\n>0002000001\nACD\n")
    calls = []

    def fake_run(MMseqs, Args, Log_Dir):
        calls.append(list(Args))
        if Args[0] == "search" and fail_gpu:
            raise gp.PipelineError("\nMMseqs Error. Check Logs.\n")
        if Args[0] == "convertalis":
            open(Args[4], "w").write(ROWS)
        if Args[0] == "easy-search":
            open(Args[3], "w").write(ROWS)

    with mock.patch.object(gp, "_mmseqs_run", fake_run):
        gp.Build_POCP(str(tmp_path), GENOMES, str(genome_dir), "mmseqs", 2, str(tmp_path), out,
                      GPU_Mode=gpu_mode)
    return calls, (tmp_path / "PoCP_Matrix.tsv").read_text()


EXPECTED = "\tA\tB\nA\t1.0\t1.0\nB\t1.0\t1.0"


def test_cpu_mode_is_unchanged(tmp_path, out):
    calls, matrix = _run(tmp_path, out, "cpu")
    assert [c[0] for c in calls] == ["easy-search"]
    assert matrix == EXPECTED


def test_gpu_mode_searches_a_padded_db_with_the_same_filters(tmp_path, out):
    calls, matrix = _run(tmp_path, out, "gpu")
    assert [c[0] for c in calls] == ["createdb", "makepaddedseqdb", "search", "convertalis"]
    search, convert = calls[2], calls[3]
    padded = calls[1][2]
    assert search[1] == search[2] == padded and search[-2:] == ["--gpu", "1"]
    for flag, value in (("-e", "1e-05"), ("--min-seq-id", "0.4"), ("-c", "0.5"), ("--cov-mode", "2")):
        assert search[search.index(flag) + 1] == value
    assert convert[1] == convert[2] == padded  # results read against the DB searched
    assert matrix == EXPECTED


def test_gpu_failure_falls_back_to_cpu(tmp_path, out):
    calls, matrix = _run(tmp_path, out, "gpu", fail_gpu=True)
    assert calls[-1][0] == "easy-search"
    assert gp._Mmseqs_GPU_Search_Unavailable is True
    assert matrix == EXPECTED


def test_earlier_gpu_failure_skips_the_gpu(tmp_path, out):
    gp._Mmseqs_GPU_Search_Unavailable = True
    calls, _ = _run(tmp_path, out, "gpu")
    assert [c[0] for c in calls] == ["easy-search"]
