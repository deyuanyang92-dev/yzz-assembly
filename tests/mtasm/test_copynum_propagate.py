"""DESIGN_GFA §7.1.6: copynum.propagate_copy (flow conservation) and cp6_verdict (§7.5 fix 3)."""
import random
from mtasm.config import Params
from mtasm.core.copynum import cp6_verdict, estimate_copy, propagate_copy


def _succ(edges):
    s = {}
    for a, b in edges:
        s.setdefault(a, set()).add(b)
        s.setdefault(b ^ 1, set()).add(a ^ 1)
    return s


def test_a_shared_control_region():
    # §7.1.2: R (16 kb, 100) and M (2 kb, 300) share X (1 kb, 400); X in 2 out 2
    R, M, X = 0, 1, 2
    succ = _succ([(2 * X, 2 * R), (2 * R, 2 * X), (2 * X, 2 * M), (2 * M, 2 * X)])
    cp = propagate_copy({R: 100.0, M: 300.0, X: 400.0}, {R: 16000, M: 2000, X: 1000}, succ)
    assert cp.copy[X] == 2 and cp.conf[X] == "prop"
    assert cp.copy[R] == 1 and cp.copy[M] == 1
    assert sorted(cp.depths[X]) == [100.0, 300.0]


def test_b_theta_repeat():
    Y, R, X = 0, 1, 2
    succ = _succ([(0, 2), (2, 4), (4, 2), (2, 0)])
    cp = propagate_copy({Y: 30.0, R: 60.0, X: 30.0}, {Y: 5000, R: 1000, X: 4000}, succ)
    assert cp.copy == {Y: 1, R: 2, X: 1}


def test_c_two_components_own_base():
    succ = _succ([(0, 2), (2, 0), (4, 6), (6, 4)])
    cp = propagate_copy({0: 100.0, 1: 100.0, 2: 1000.0, 3: 1000.0}, {i: 5000 for i in range(4)}, succ)
    assert cp.copy == {0: 1, 1: 1, 2: 1, 3: 1}
    assert sorted(cp.base.values()) == [100.0, 1000.0]


def test_d_all_zero_depth():
    succ = _succ([(0, 2), (2, 4), (4, 2), (2, 0)])
    cp = propagate_copy({0: 0.0, 1: 0.0, 2: 0.0}, {0: 5000, 1: 1000, 2: 4000}, succ)
    assert cp.copy == {0: 1, 1: 1, 2: 1}
    assert set(cp.conf.values()) == {"fallback"}


def test_e_single_node_self_loop():
    cp = propagate_copy({0: 50.0}, {0: 15000}, {0: {0}, 1: {1}})
    assert cp.copy == {0: 1}


def test_f_hairpin_not_counted():
    succ = _succ([(0, 2)])
    succ.setdefault(2, set()).add(3)          # hairpin 1+ -> 1-
    cp = propagate_copy({0: 40.0, 1: 40.0}, {0: 3000, 1: 2000}, succ)
    assert cp.copy == {0: 1, 1: 1}


def test_g_deterministic_under_shuffle():
    R, M, X = 0, 1, 2
    edges = [(2 * X, 2 * R), (2 * R, 2 * X), (2 * X, 2 * M), (2 * M, 2 * X)]
    d = {R: 100.0, M: 300.0, X: 400.0}
    L = {R: 16000, M: 2000, X: 1000}
    ref = propagate_copy(d, L, _succ(edges))
    rng = random.Random(7)
    for _ in range(2):
        e2 = edges[:]
        rng.shuffle(e2)
        ks = list(d)
        rng.shuffle(ks)
        cp = propagate_copy({k: d[k] for k in ks}, {k: L[k] for k in reversed(ks)}, _succ(e2))
        assert cp.copy == ref.copy and cp.conf == ref.conf


def test_h_estimate_copy_unchanged():
    base, cp = estimate_copy({0: 30, 1: 61, 2: 29}, {0: 100, 1: 20, 2: 80}, {0: 1, 1: 2, 2: 1}, {0: 1, 1: 2, 2: 1})
    assert 29 <= base <= 30 and cp == {0: 1, 1: 2, 2: 1}


def test_zero_depth_node_guard():
    # one node without depth inside a theta: no division by zero, every copy >= 1
    succ = _succ([(0, 2), (2, 4), (4, 2), (2, 0)])
    cp = propagate_copy({0: 30.0, 1: 0.0, 2: 30.0}, {0: 5000, 1: 1000, 2: 4000}, succ)
    assert all(c >= 1 for c in cp.copy.values())


def test_cp6_verdict():
    p = Params()
    assert cp6_verdict("prop", 2, 2, 0, p) == "ok"
    assert cp6_verdict("fallback", 3, 2, 0, p) == "reads"
    assert cp6_verdict("prop", 3, 2, 5, p) == "copy_override"
    assert cp6_verdict("seed", 1, 2, 9, p) == "copy_override"
    assert cp6_verdict("prop", 3, 2, 4, p) == "copy_mismatch"
    assert cp6_verdict(None, 3, 2, 50, p) == "copy_mismatch"
