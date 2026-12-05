"""DESIGN_GFA §7.2.3 with §7.5 fix 1: conservative noise-edge culling (graphcand.cull_noise_edges)."""
from mtasm.config import Params
from mtasm.core.graphcand import cull_max_abs, cull_noise_edges


def _succ(edges):
    s = {}
    for a, b in edges:
        s.setdefault(a, set()).add(b)
        s.setdefault(b ^ 1, set()).add(a ^ 1)
    return s


FORK = _succ([(0, 2), (0, 4)])     # node 0 forks to node 1 and node 2


def _cull(top, low, core=None, succ=FORK, p=None):
    return cull_noise_edges(succ, [[0, 2]] * top + [[0, 4]] * low, p or Params(), core=core)


def test_cull_max_abs():
    assert cull_max_abs(Params()) == 1
    assert cull_max_abs(Params(min_thread=1)) == 0


def test_ghost_edge_pruned():
    s2, pruned = _cull(40, 1)
    assert pruned == [(0, 4)]
    assert s2[0] == {2} and 1 not in s2.get(5, set())
    assert FORK[0] == {2, 4}                   # input untouched


def test_balanced_fork_kept():
    assert _cull(20, 8)[1] == []


def test_heteroplasmy_kept():
    p = Params()
    assert p.het_min_reads == 3
    assert _cull(30, p.het_min_reads)[1] == []


def test_low_top_kept():
    assert _cull(4, 0)[1] == []


def test_spur_pruned_unless_seed():
    assert _cull(40, 0)[1] == [(0, 4)]          # node 2 is a non-seed dead-end spur
    assert _cull(40, 0, core={2})[1] == []      # the same spur carrying genes is protected


def test_seed_connectivity_protected():
    succ = _succ([(0, 2), (0, 4), (4, 6)])      # node 2 bridges to seed node 3
    walks = [[0, 2]] * 40 + [[0, 4]]
    assert cull_noise_edges(succ, walks, Params())[1] == [(0, 4)]
    assert cull_noise_edges(succ, walks, Params(), core={0, 3})[1] == []


def test_hairpin_edge_not_culled():
    succ = _succ([(0, 2)])
    succ[0].add(1)                              # hairpin 0+ -> 0-
    s2, pruned = cull_noise_edges(succ, [[0, 2]] * 40, Params())
    assert pruned == [] and 1 in s2[0]
