"""Review round 3 (2026-12-17): one-protein-per-genome reduction keeps
the copy most similar to the family's other genomes, not the first
listed copy."""
import random

import GLIMPS_Pipeline as gp

random.seed(5)
AA = "ACDEFGHIKLMNPQRSTVWY"
ORTHOLOG = "".join(random.choice(AA) for _ in range(300))


def _mutate(seq, rate, seed):
    rng = random.Random(seed)
    return "".join(c if rng.random() > rate else rng.choice(AA) for c in seq)


def test_divergent_paralog_listed_first_is_dropped():
    seqs = {">0001000001": _mutate(ORTHOLOG, 0.40, 1),  # divergent paralog, listed first
            ">0001000002": _mutate(ORTHOLOG, 0.05, 2),  # true ortholog
            ">0002000001": _mutate(ORTHOLOG, 0.05, 3),
            ">0003000001": _mutate(ORTHOLOG, 0.05, 4)}
    kept = gp._Keep_Best_Paralogs(list(seqs), seqs)
    assert kept == [">0001000002", ">0002000001", ">0003000001"]


def test_fragment_loses_to_full_length_copy():
    seqs = {">0001000001": ORTHOLOG[:120],
            ">0001000002": ORTHOLOG,
            ">0002000001": _mutate(ORTHOLOG, 0.1, 6)}
    assert gp._Keep_Best_Paralogs(list(seqs), seqs) == [">0001000002", ">0002000001"]


def test_ties_and_single_copy_families_are_unchanged():
    seqs = {">0001000001": ORTHOLOG, ">0001000002": ORTHOLOG, ">0002000001": ORTHOLOG}
    assert gp._Keep_Best_Paralogs(list(seqs), seqs) == [">0001000001", ">0002000001"]
    single = [">0002000001", ">0001000001"]
    assert gp._Keep_Best_Paralogs(single, {k: ORTHOLOG for k in single}) == single


def test_only_multicopy_genomes_uses_all_other_members():
    seqs = {">0001000001": _mutate(ORTHOLOG, 0.4, 7), ">0001000002": ORTHOLOG,
            ">0002000001": _mutate(ORTHOLOG, 0.05, 8), ">0002000002": _mutate(ORTHOLOG, 0.45, 9)}
    assert gp._Keep_Best_Paralogs(list(seqs), seqs) == [">0001000002", ">0002000001"]
