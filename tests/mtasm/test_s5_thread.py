"""S5: copy number and read threading (DESIGN 5.4, 10.1 thread row)."""
import os
import pytest
from mtasm.config import Params
from mtasm.core.copynum import estimate_copy, weighted_median
from mtasm.io.fastx import read_fastx, revcomp
from mtasm.sdbg.graph import assemble
from mtasm.sdbg.thread import resolve_walks, thread_assembly, thread_component, count_triples


def _succ(edges):
    s = {}
    for a, b in edges:
        s.setdefault(a, set()).add(b)
        s.setdefault(b ^ 1, set()).add(a ^ 1)
    return s


# theta ring Y -> R -> X -> R -> Y ; Y=0, R=2, X=4 (uid 0,1,2); R is the 2-copy repeat
SUCC = _succ([(0, 2), (2, 4), (4, 2), (2, 0)])
DEPTH = {0: 30.0, 1: 60.0, 2: 30.0}
LEN = {0: 100, 1: 20, 2: 80}


def _res(walks, **kw):
    return resolve_walks(SUCC, DEPTH, LEN, walks, Params(**kw))


def test_weighted_median_and_copy():
    assert weighted_median([1, 10, 3], [1, 1, 1]) == 3
    assert weighted_median([1, 100], [1, 10]) == 100
    base, cp = estimate_copy({0: 30, 1: 61, 2: 29}, {0: 100, 1: 20, 2: 80}, {0: 1, 1: 2, 2: 1}, {0: 1, 1: 2, 2: 1})
    assert 29 <= base <= 30 and cp == {0: 1, 1: 2, 2: 1}


def test_triples_count_both_strands():
    w = count_triples([[0, 2, 4]], SUCC)
    assert w[(0, 2, 4)] == 1 and w[(5, 3, 1)] == 1


def test_resolved_theta():
    r = _res([[0, 2, 4]] * 3 + [[4, 2, 0]] * 3)
    assert r.status == "resolved" and r.copy[1] == 2
    assert r.visits == {0: 1, 1: 2, 2: 1} and len(r.path) == 4
    assert r.path.count(2) == 2


def test_spanning_reads_absent_is_unresolved():
    """Reads that stop inside the repeat give no a-r-b pair: never guess."""
    r = _res([[0, 2]] * 5 + [[2, 4]] * 5 + [[4, 2]] * 5 + [[2, 0]] * 5)
    assert r.status == "unresolved" and r.reason == "repeat_conflict" and r.path == []
    assert {e["reason"] for e in r.unresolved} == {"no_thread"}


def test_min_thread_boundary():
    """1 spanning read < min_thread=2 stays unresolved; mutation min_thread=1 would resolve it."""
    walks = [[0, 2, 4], [4, 2, 0]]
    assert _res(walks).status == "unresolved"
    assert _res(walks, min_thread=1).status == "resolved"
    assert _res(walks * 2).status == "resolved"


def test_conflict_frac_used():
    base = [[0, 2, 4]] * 6 + [[4, 2, 0]] * 6
    assert _res(base + [[0, 2, 0]] * 1).status == "resolved"      # runner-up below min_thread: noise
    amb = base + [[0, 2, 0]] * 2                                   # 2 >= min_thread and 2 >= 0.3 * 6
    r = _res(amb)
    assert r.status == "unresolved" and any(e["reason"] == "ambiguous" for e in r.unresolved)
    assert _res(amb, conflict_frac=0.5).status == "resolved"       # 2 < 0.5 * 6


def test_two_cycles_not_guessed():
    """Reads support Y-R-Y and X-R-X only: the walk closes after one visit of R (copy 2) -> multi_cycle, no path."""
    r = _res([[0, 2, 0]] * 3 + [[4, 2, 4]] * 3)
    assert r.status == "unresolved" and r.reason == "multi_cycle" and r.path == []


def test_copy_mismatch():
    r = resolve_walks(SUCC, {0: 30.0, 1: 30.0, 2: 30.0}, LEN, [[0, 2, 4]] * 3 + [[4, 2, 0]] * 3, Params())
    assert r.status == "unresolved" and any(e["reason"] == "copy_mismatch" for e in r.unresolved)


# ---------------------------------------------------------------- sDBG on fixtures
def _reads(fx, name):
    return [r.seq for r in read_fastx(fx / name / "reads.fq")]


def _mt(fx, name):
    return next(read_fastx(fx / name / "molecules.fa")).seq


def _kmer_cover(seq, truth, k=31):
    tt = truth * 2
    ks = {tt[i:i + k] for i in range(len(tt) - k)} | {revcomp(tt)[i:i + k] for i in range(len(tt) - k)}
    n = len(seq) - k
    return sum(1 for i in range(0, n, 7) if seq[i:i + k] in ks) / len(range(0, n, 7))


def test_fixture_b_single_ring(fixtures_dir):
    comps = assemble(_reads(fixtures_dir, "b"), Params())
    res = thread_assembly(comps, Params())
    ok = [r for r in res if r.status == "resolved"]
    assert len(ok) == 1, [(r.status, r.reason, r.ell) for r in res]
    mt = _mt(fixtures_dir, "b")
    r = ok[0]
    assert abs(r.length - len(mt)) <= 0.01 * len(mt)
    assert r.copy[max(r.copy, key=lambda u: r.copy[u])] == 2 and max(r.visits.values()) == 2
    assert _kmer_cover(r.seq, mt) >= 0.9


def test_fixture_b_needs_threading(fixtures_dir):
    """min_thread=99 -> the repeat cannot be unzipped: the same graph must come out unresolved (mutation check)."""
    comps = assemble(_reads(fixtures_dir, "b"), Params())
    res = thread_assembly(comps, Params(min_thread=99))
    assert not [r for r in res if r.status == "resolved"]
    assert any(r.reason == "repeat_conflict" for r in res)


def test_truncated_reads_unresolved(fixtures_dir):
    """Reads cut to 1500 bp cannot span the 2.4 kb repeat: unresolved, never a long guessed ring."""
    cut = []
    for s in _reads(fixtures_dir, "b"):
        cut += [s[i:i + 1500] for i in range(0, len(s) - 700, 1500)]
    comps = assemble(cut, Params())
    res = thread_assembly(comps, Params())
    assert not [r for r in res if r.status == "resolved" and r.length > 5000]
    assert not [c for c in comps if c.cyclic and c.total_len > 15000]
    assert any(e["reason"] == "no_thread" for r in res for e in r.unresolved)      # reported, not guessed


def test_fixture_f_rings_unchanged(fixtures_dir):
    comps = assemble(_reads(fixtures_dir, "f"), Params())
    before = sorted(c.total_len for c in comps if c.cyclic)
    res = thread_assembly(comps, Params())
    assert sorted(c.total_len for c in comps if c.cyclic) == before and len(before) >= 4
    assert sum(1 for r in res if r.status == "ring") == len(before)
    assert not [r for r in res if r.status == "resolved"]


def test_fixture_a_ring_passthrough(fixtures_dir):
    comps = assemble(_reads(fixtures_dir, "a"), Params())
    res = thread_assembly(comps, Params())
    assert any(r.status == "ring" for r in res) and not [r for r in res if r.status == "unresolved" and r.length > 10000]


# ---------------------------------------------------------------- real proto2: threading must not touch the 6/10 rings
P2 = os.environ.get("MTASM_BENCH", "hifimt_bench") + "/dev/proto2"


@pytest.mark.slow
@pytest.mark.skipif(not os.path.isdir(P2), reason="proto2 data missing")
def test_proto2_rings_untouched():
    from tests.mtasm.test_real_proto2 import GROUPS, _proto2_len, _run
    n = 0
    for g in GROUPS:
        L = _proto2_len(g)
        comps = _run(g)
        res = thread_assembly(comps, Params())
        assert len(res) >= len(comps)
        for r in res:       # a threaded ring (> 5 kb) must match proto2 length, as the harvest rings do
            if r.status == "resolved" and r.length > 5000:
                assert abs(r.length - L) <= 0.01 * L, (g, r.length, L)
        n += any(c.cyclic and abs(c.total_len - L) <= 0.005 * L for c in comps)
    assert n >= 6
