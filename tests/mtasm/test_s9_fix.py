"""S9 pre-fix items (REVIEW_mtasm_core_opus.md): B unresolved -> partial, D circularize linear, E join fragments, F redundant fragment,
canon pass-2 skip, CPU defaults. Mutation checks: the old behaviour (reads None / flag off) must fail the new assertions."""
import random
from dataclasses import replace
import pytest
from mtasm.config import Params
from mtasm.core import canon, paths
from mtasm.core.model import GeneHit, PathCand

P = Params()


def _rand(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _circ_reads(g, rlen=3000, step=100):
    gg = g + g
    return [gg[i:i + rlen] for i in range(0, len(g), step)]


def _lin(i, seq, depth=30.0):
    return PathCand(id=f"u{i}", seq=seq, length=len(seq), kind="linear", depth=depth, source="sdbg")


# -- D: a simple linear unitig with terminal overlap is a ring; without overlap it stays linear
def test_D_linear_unitig_with_terminal_overlap_circularizes():
    g = _rand(9000, 1)
    c = paths._circ_or_linear("x", g + g[:300], 30.0, P, "sdbg")
    assert c.kind == "overlap" and abs(c.length - 9000) <= 5
    c2 = paths._circ_or_linear("y", g, 30.0, P, "sdbg")
    assert c2.kind == "linear" and c2.length == 9000


# -- E: fragments joined by terminal overlap, closing into a ring
def _frags(g, cut1, cut2, ov=250):
    L = len(g)
    gg = g + g
    return [gg[0:cut1 + ov], gg[cut1:cut2 + ov], gg[cut2:L + ov]]


def test_E_join_closes_ring_and_is_rotation_invariant():
    g = _rand(9000, 2)
    outs = []
    for rot in (0, 1234):
        gr = g[rot:] + g[:rot]
        fr = _frags(gr, 3000, 6000)
        cands = [_lin(i, s) for i, s in enumerate(fr)]
        res = paths.join_linear(cands, _circ_reads(gr), P)
        ring = [c for c in res if c.kind == "joined"]
        assert len(ring) == 1 and len(res) == 1, [(c.kind, c.length) for c in res]
        assert abs(ring[0].length - 9000) <= 10
        outs.append(ring[0].seq)
    a, b = outs
    assert len(a) == len(b) and (b in a + a)           # same circle up to rotation


def test_E_mutation_no_reads_means_no_join():
    g = _rand(9000, 3)
    cands = [_lin(i, s) for i, s in enumerate(_frags(g, 3000, 6000))]
    res = paths.join_linear(cands, None, P)
    assert [c.kind for c in res] == ["linear"] * 3


def test_E_unrelated_fragments_not_joined():
    cands = [_lin(i, _rand(4000, 10 + i)) for i in range(3)]
    reads = [c.seq[k:k + 3000] for c in cands for k in range(0, 1000, 100)]
    res = paths.join_linear(cands, reads, P)
    assert sorted(c.id for c in res) == ["u0", "u1", "u2"]


# -- F: a fragment contained in a ring is redundant, not an extra partial replicon
def test_F_contained_fragment_redundant():
    g = _rand(9000, 4)
    ring = PathCand(id="r0", seq=g, length=9000, kind="ring", depth=30.0, source="sdbg", circular_graph=True)
    frag = _lin(1, g[2000:3600])
    far = _lin(2, _rand(2500, 99))
    gn = {"r0": [GeneHit("COX1", "r0", 0, 300, 1, 100.0, 1.0, "fake")], "u1": [GeneHit("COX1", "u1", 0, 300, 1, 100.0, 1.0, "fake")],
          "u2": [GeneHit("COX1", "u2", 0, 300, 1, 100.0, 1.0, "fake")]}
    rs = paths.replicons([ring, frag, far], _circ_reads(g), P, genes=gn)
    red = {r.id for r in rs.redundant}
    assert red == {"u1"} and [r.id for r in rs.linears] == ["u2"]
    assert all(r.best.id != "u1" for r in rs.replicons)
    rs0 = paths.replicons([ring, frag, far], _circ_reads(g), replace(P, redundant_cov=1.1), genes=gn)
    assert not rs0.redundant and {r.id for r in rs0.linears} == {"u1", "u2"}      # mutation: threshold off


# -- canon: single clean COX1 hit skips pass 2
def _fake_locate(nfrag, calls):
    def f(seq):
        calls.append(len(seq))
        L = len(seq) // 2
        return [GeneHit("COX1", "q", 500, 2000, 1, 100.0, 1.0, "fake", nfrag=nfrag)]
    return f


@pytest.mark.parametrize("nfrag,expect_calls,skipped", [(1, 1, True), (2, 2, False)])
def test_canon_pass2_skip(nfrag, expect_calls, skipped):
    seq = _rand(6000, 5)
    calls = []
    r = canon.canon(seq, P, locate=_fake_locate(nfrag, calls))
    assert r.skipped_pass2 is skipped and len(calls) >= expect_calls
    if skipped:
        assert len(calls) == 1
        r0 = canon.canon(seq, replace(P, canon_skip_clean=False), locate=_fake_locate(nfrag, []))
        assert not r0.skipped_pass2


# -- B: unresolved parts become partial (repeat_conflict), never a silent not_found
def test_B_unresolved_part_is_partial_not_not_found():
    from mtasm.core import decide
    g = _rand(5000, 6)
    c = PathCand(id="c0", seq=g, length=5000, kind="unresolved_part", depth=30.0, source="sdbg", reason="repeat_conflict")
    gn = {"c0": [GeneHit("COX1", "c0", 0, 300, 1, 100.0, 1.0, "fake")]}
    rs = paths.replicons([c], _circ_reads(g), P, genes=gn)
    d = decide.decide(rs, P)
    assert d.status == "partial" and d.reasons == ["repeat_conflict"]
    d0 = decide.decide(paths.RepliconSet(), P)
    assert d0.status == "not_found"                # mutation: without the part candidate the old answer


def test_cpu_defaults():
    assert P.syncasm_threads == 0 and P.sv_isoform_freq == 0.20 and P.canon_skip_clean
