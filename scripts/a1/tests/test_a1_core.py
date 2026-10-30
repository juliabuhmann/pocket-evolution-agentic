"""Toy tests for scripts/a1/a1_core.py: alignment mapping with known offsets / indels, equivalence rule.

Run: .venv/bin/python scripts/a1/tests/test_a1_core.py   (or pytest if installed)
Sequences are generated with a seeded RNG (PREREG seed 0), not pasted.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from a1_core import (SITE_EQUIV_JACCARD, align, aln_to_map, best_match, identity, is_equivalent,  # noqa: E402
                     jaccard, map_site)

SEED = 0
AA = "ACDEFGHIKLMNPQRSTVWY"
rng = np.random.default_rng(SEED)


def rand_seq(n):
    return "".join(rng.choice(list(AA), n))


def test_identical_map_is_identity():
    s = rand_seq(150)
    m_ab, m_ba, n_id = aln_to_map(*align(s, s))
    assert np.array_equal(m_ab[1:], np.arange(1, 151))
    assert n_id == 150 and identity(n_id, 150, 150) == 1.0


def test_n_terminal_extension_offset():
    core = rand_seq(200)
    ext = rand_seq(30)
    a, b = core, ext + core  # B = A with 30-residue N-terminal extension -> offset +30
    m_ab, m_ba, _ = aln_to_map(*align(a, b))
    assert np.array_equal(m_ab[1:], np.arange(31, 231))
    assert m_ba[5] == 0 and m_ba[31] == 1


def test_internal_insertion_and_deletion():
    left, mid, right = rand_seq(120), rand_seq(15), rand_seq(120)
    a = left + right
    b = left + mid + right  # 15-aa insertion in B after position 120
    m_ab, _, _ = aln_to_map(*align(a, b))
    assert np.array_equal(m_ab[1:121], np.arange(1, 121))
    assert np.array_equal(m_ab[121:241], np.arange(136, 256))
    # deletion: map B -> A
    m_ba = aln_to_map(*align(b, a))[0]
    assert np.all(m_ba[121:136] == 0)


def test_map_site_drops_gaps_and_shift():
    m = np.array([0, 1, 0, 3, 4, 5], np.int32)  # pos2 gapped
    assert list(map_site([1, 2, 3], m)) == [1, 3]
    assert list(map_site([1, 3, 4], m, shift=2, len_b=5)) == [3, 5]  # 4+2=6 > len_b dropped
    assert list(map_site([4, 5], m, shift=-4, len_b=5)) == [1]  # 0 dropped


def test_jaccard_and_rule():
    a, b = np.array([1, 2, 3, 4]), np.array([3, 4, 5, 6])
    assert jaccard(a, b) == 2 / 6
    assert is_equivalent(jaccard(a, b)) == (2 / 6 >= SITE_EQUIV_JACCARD)
    assert is_equivalent(SITE_EQUIV_JACCARD) and not is_equivalent(SITE_EQUIV_JACCARD - 1e-9)
    j, k = best_match(np.array([3, 4]), [np.array([10, 11]), np.array([3, 4, 5])])
    assert k == 1 and abs(j - 2 / 3) < 1e-12
    assert best_match(np.array([], int), [np.array([1])]) == (0.0, -1)


def test_end_to_end_site_recovered_and_shift_breaks_it():
    core = rand_seq(300)
    a, b = core, rand_seq(25) + core
    m_ab, _, _ = aln_to_map(*align(a, b))
    site_a = np.array([50, 51, 52, 80, 81, 120])
    sites_b = [site_a + 25, np.array([200, 201, 202])]
    j, k = best_match(map_site(site_a, m_ab), sites_b)
    assert k == 0 and j == 1.0
    js, _ = best_match(map_site(site_a, m_ab, shift=20, len_b=len(b)), sites_b)
    assert not is_equivalent(js)


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print("ok", name)
