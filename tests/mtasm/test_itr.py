"""itr_extent (PLAN_beat_himt_20261209 8.3): one ITR definition shared by the P2 solver, circ.linear_class and bench/accuracy.py."""
import os
import random

import pytest

from mtasm.core.itr import itr_extent

BENCH = "/media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench/ceshi_eval"
TRUTH = BENCH + "/truth/ERR6897437_linear.fa"          # 18,443 bp, ITR 891 bp
OU = BENCH + "/truth/ERR6897437.fa"                    # OU744455.1, wrongly circularised (18,316 bp)
real = pytest.mark.skipif(not os.path.exists(TRUTH), reason="bench truth not present")


def _rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _fa(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


@real
def test_truth_891():
    t = _fa(TRUTH)
    assert len(t) == 18443
    l5, l3, idt = itr_extent(t)
    assert (l5, l3) == (891, 892) and abs(idt - 0.9978) < 1e-3


@real
def test_ou_circle_has_no_itr():
    assert itr_extent(_fa(OU)) == (0, 0, 0.0)


@real
def test_truncated_and_trimmed():
    t = _fa(TRUTH)
    assert itr_extent(t[100:]) == (0, 0, 0.0)                       # one end cut
    l5, l3, idt = itr_extent(t[172:-172])                           # the OU744455 shape
    assert (l5, l3) == (719, 720) and idt >= 0.99
    assert itr_extent(t[1000:-1000]) == (0, 0, 0.0)                 # both ITR copies removed


def test_random_exact_900():
    it = _rnd(900, 1)
    assert itr_extent(it + _rnd(5000, 2) + _rc(it)) == (900, 900, 1.0)


def test_gap_tolerated():
    """a 1 bp homopolymer indel inside the ITR no longer ends it (the ungapped 5 % scan stopped there)."""
    it = _rnd(800, 3)
    right = _rc(it)
    right = right[:300] + right[300] + right[300:]                  # one extra base (homopolymer-like) in the 3' copy
    l5, l3, idt = itr_extent(it + _rnd(5000, 4) + right)
    assert 795 <= l5 <= 800 and l3 == l5 + 1 and idt >= 0.99


def test_no_itr_random_and_short():
    assert itr_extent(_rnd(8000, 5)) == (0, 0, 0.0)
    it = _rnd(40, 6)                                                # below min_len
    assert itr_extent(it + _rnd(3000, 7) + _rc(it)) == (0, 0, 0.0)
