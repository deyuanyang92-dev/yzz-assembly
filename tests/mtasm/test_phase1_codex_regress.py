"""Phase 1 regressions of the Codex architecture review (docs/REVIEW_arch_codex.md, docs/PHASE1_fix_design_opus.md):
#1 copy numbers are strand-symmetric, #2 redundancy is judged per ring, #3 decide() keeps the S6 evidence (idempotent),
#4 COX1 ties are broken by circular sequence content, #5 SDBG tags do not depend on a process-wide counter."""
import itertools
import random
import shutil
from dataclasses import replace
import pytest
from mtasm.config import Params
from mtasm.copynum import propagate_copy
from mtasm.core import canon as cn, circ, decide
from mtasm.core import paths
from mtasm.core.paths import RepliconSet
from mtasm.io.paf import Paf
from mtasm.model import GeneHit, PathCand, Replicon
from mtasm.sdbg.graph import assemble


def _rs(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


# ------------------------------------------------------------------ #1 copynum: strand symmetry (u+ <-> u-)
def _succ(edges):
    s = {}
    for a, b in edges:
        s.setdefault(a, set()).add(b)
        s.setdefault(b ^ 1, set()).add(a ^ 1)
    return s


def _flip(succ, F):
    """The same graph with the nodes in F written in the other orientation (oriented id o = 2*i + d)."""
    f = lambda o: o ^ 1 if (o >> 1) in F else o
    return {f(o): {f(v) for v in S} for o, S in succ.items()}


def test_1_codex_case_reversing_R_keeps_its_copy():
    """Codex: A->R->{B,C}, depths 20,20,10,10, lengths 3000,1000,500,500. Reversing only R used to turn copy 1 into 2."""
    A, R, B, C = 0, 1, 2, 3
    succ = _succ([(2 * A, 2 * R), (2 * R, 2 * B), (2 * R, 2 * C)])
    D, L = {A: 20.0, R: 20.0, B: 10.0, C: 10.0}, {A: 3000, R: 1000, B: 500, C: 500}
    ref = propagate_copy(D, L, succ)
    for k in range(1, 5):
        for F in itertools.combinations(range(4), k):
            cp = propagate_copy(D, L, _flip(succ, set(F)))
            assert cp.copy == ref.copy, (F, cp.copy, ref.copy)
            assert cp.conf == ref.conf, F


def _rand_graph(rng, n):
    edges = set()
    for _ in range(rng.randint(n - 1, 2 * n)):
        a, b = rng.randrange(n), rng.randrange(n)
        if a != b:
            edges.add((2 * a + rng.randint(0, 1), 2 * b + rng.randint(0, 1)))
    D = {i: float(rng.choice([10, 10, 20, 20, 30, 40]) * rng.uniform(0.95, 1.05)) for i in range(n)}
    D.update({i: float(rng.choice([10, 20, 30])) for i in range(n) if rng.random() < 0.8})    # exact ties too
    L = {i: rng.choice([300, 500, 800, 1000, 3000, 5000]) for i in range(n)}
    return _succ(edges), D, L


@pytest.mark.parametrize("exact", [False, True])
def test_1_random_graphs_strand_symmetric(exact):
    rng = random.Random(20261206)
    bad = []
    for t in range(400):
        n = rng.randint(3, 8)
        succ, D, L = _rand_graph(rng, n)
        if exact:                                   # depths 10 / 20 only: many equal-error merges
            D = {i: rng.choice([10.0, 20.0]) for i in D}
        ref = propagate_copy(D, L, succ)
        for _ in range(3):
            F = {i for i in range(n) if rng.random() < 0.5}
            cp = propagate_copy(D, L, _flip(succ, F))
            if cp.copy != ref.copy or cp.conf != ref.conf:
                bad.append((t, sorted(F)))
    assert not bad, bad[:5]


def _repro_graph():
    """Codex follow-up HIGH: node 2 is a conflict (in-end {0,1} -> 2 copies, out-end {3} -> 3 copies); after 3 merged as
    3 copies, redistribute used to give node 2 copy 3 / prop. Component base 15 -> fallback round(30 / 15) = 2."""
    succ = _succ([(2 * u, 2 * v) for u, v in [(0, 2), (1, 2), (2, 3), (3, 4), (3, 5), (3, 6)]])
    D = dict(enumerate([15.0, 15.0, 30.0, 30.0, 10.0, 10.0, 10.0]))
    L = dict(enumerate([3000, 3000, 1000, 2000, 500, 500, 500]))
    return succ, D, L


def _conflicts(cp):
    return {x[1] for x in cp.log if x[0] == "conflict"}


def test_1_conflict_node_left_to_fallback():
    succ, D, L = _repro_graph()
    cp = propagate_copy(D, L, succ)
    assert 2 in _conflicts(cp)
    assert (cp.copy[2], cp.conf[2]) == (2, "fallback")
    assert not [x for x in cp.log if x[1] == 2 and x[0] in ("merge", "redistribute", "reseed", "seed")]
    for i in _conflicts(cp):
        assert cp.conf[i] == "fallback", i


def test_1_conflict_graph_all_16_flips_symmetric():
    succ, D, L = _repro_graph()
    ref = propagate_copy(D, L, succ)
    for k in range(0, 5):
        for F in itertools.combinations([0, 1, 2, 3], k):       # 16 orientation combinations of the 4 inner nodes
            cp = propagate_copy(D, L, _flip(succ, set(F)))
            assert (cp.copy, cp.conf) == (ref.copy, ref.conf), F
            assert cp.copy[2] == 2 and cp.conf[2] == "fallback", F


def test_1_random_graphs_conflicts_end_in_fallback():
    rng = random.Random(415)
    seen = 0
    for _ in range(600):
        succ, D, L = _rand_graph(rng, rng.randint(3, 8))
        D = {i: rng.choice([10.0, 20.0, 30.0]) for i in D}
        cp = propagate_copy(D, L, succ)
        for i in _conflicts(cp):
            seen += 1
            assert cp.conf[i] == "fallback", (i, cp.log)
    assert seen          # the generator does produce conflicts


def test_1_unambiguous_cases_unchanged():
    """Where only one end can explain a node, the merge still assigns it (no loss of the R3 behaviour)."""
    A, R, B, C = 0, 1, 2, 3
    succ = _succ([(2 * A, 2 * R), (2 * R, 2 * B), (2 * R, 2 * C)])
    cp = propagate_copy({A: 20.0, R: 40.0, B: 20.0, C: 20.0}, {A: 3000, R: 1000, B: 3000, C: 3000}, succ)
    assert cp.copy[R] == 2 and cp.conf[R] == "prop"


# ------------------------------------------------------------------ #2 _redundant: coverage is per ring, never summed across rings
def _paf(q, qlen, qs, qe, t, strand="+"):
    return Paf(q, qlen, qs, qe, strand, t, 20000, 0, qe - qs, qe - qs, qe - qs, 60, {"tp": "P"})


def _ringrep(rid, seq):
    return Replicon(id=rid, best=PathCand(id=rid, seq=seq, length=len(seq)), verdict="circle")


def test_2_cross_ring_coverage_not_redundant(monkeypatch):
    lin = [PathCand(id="lin", seq="A" * 10000, length=10000)]
    rings = [_ringrep("A", "C" * 10000), _ringrep("B", "G" * 10000)]
    fake = {"A": [_paf("q0", 10000, 0, 5500, "A")], "B": [_paf("q0", 10000, 4500, 10000, "B")]}
    monkeypatch.setattr(circ, "map_reads", lambda refs, reads, p, preset=None, workdir=None: fake)
    assert paths._redundant(lin, rings, Params()) == set()


def test_2_contained_in_one_ring_still_redundant(monkeypatch):
    lin = [PathCand(id="lin", seq="A" * 10000, length=10000)]
    rings = [_ringrep("A", "C" * 10000), _ringrep("B", "G" * 10000)]
    fake = {"A": [_paf("q0", 10000, 0, 5500, "A"), _paf("q0", 10000, 5400, 10000, "A")], "B": []}
    monkeypatch.setattr(circ, "map_reads", lambda refs, reads, p, preset=None, workdir=None: fake)
    assert paths._redundant(lin, rings, Params()) == {"lin"}


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not on PATH")
def test_2_real_minimap2_two_rings_one_bridging_linear(tmp_path):
    X, S, Y = _rs(4500, 21), _rs(1000, 22), _rs(4500, 23)
    ringA = X + S + _rs(4500, 24)
    ringB = _rs(4500, 25) + S + Y
    lin = [PathCand(id="lin", seq=X + S + Y, length=10000)]          # first 55 % on A, last 55 % on B
    rings = [_ringrep("A", ringA), _ringrep("B", ringB)]
    assert paths._redundant(lin, rings, Params(), tmp_path) == set()
    inside = [PathCand(id="in", seq=ringA[1000:9000], length=8000)]
    assert paths._redundant(inside, rings, Params(), tmp_path) == {"in"}


# ------------------------------------------------------------------ #3 decide(): repeated decisions equal decisions on fresh inputs
def _rep(rid, L, genes, depth, circle=False):
    c = PathCand(id=rid, seq="A" * L, length=L, steps=[], genes=[GeneHit(g, rid, s, e, 1, 1.0, 1.0, "diamond") for g, s, e in genes])
    r = Replicon(id=rid, best=c, depth=depth)
    if circle:
        r.circ.circular = "yes"
        r.repcheck = "none"
    return r


CIRC_GENES = [(g, 1000 * k, 1000 * k + 900) for k, g in enumerate(["COX1", "COX2", "COX3", "CYTB", "ND1", "ND3", "ND5"])]


def _lin():
    r = _rep("c0", 39628, [("CYTB", 22, 887), ("COX1", 3388, 4798), ("COX3", 6368, 6770)], 45.2)
    r.reason = "linear_molecule"            # S6 read-supported linear end diagnosis
    return r


def _summ(rs, p):
    return decide.decide(rs, p, has_reads=False).summary()


def test_3_strict_r6_strict_equals_fresh():
    strict, r6 = Params(), replace(Params(), numt_rule="r6")
    rs = RepliconSet(replicons=[_rep("c1", 18000, CIRC_GENES, 310.0, True)], linears=[_lin()])
    first = _summ(rs, strict)
    assert first["partial"] == [("c0", "linear_molecule")]
    assert _summ(rs, r6)["excluded"] == ["c0"]                 # R6 rule: excluded
    again = _summ(rs, strict)
    fresh = _summ(RepliconSet(replicons=[_rep("c1", 18000, CIRC_GENES, 310.0, True)], linears=[_lin()]), strict)
    assert again == fresh == first
    assert rs.linears[0].role == "mt" and rs.linears[0].reason == "linear_molecule"


def test_3_same_rule_twice_is_idempotent():
    for p in (Params(), replace(Params(), numt_rule="r6")):
        lin = _rep("c0", 39628, [("CYTB", 22, 887), ("COX1", 3388, 4798), ("COX3", 6368, 6770)], 45.2)
        lin.reason = "circ_hint"
        rs = RepliconSet(replicons=[_rep("c1", 18000, CIRC_GENES, 310.0, True)], linears=[lin])
        assert _summ(rs, p) == _summ(rs, p)


# ------------------------------------------------------------------ #4 canon: equal-score COX1 copies, rotation / revcomp invariant
MARK = _rs(90, 3)


def _locate_all(seq):
    """Every MARK copy on either strand is an equal-score COX1 hit."""
    out, rc = [], cn.revcomp(MARK)
    for m, strand in ((MARK, 1), (rc, -1)):
        i = seq.find(m)
        while i >= 0:
            out.append(GeneHit("COX1", "q", i, i + 90, strand, 100.0, 1.0, "fake", 1))
            i = seq.find(m, i + 1)
    return out


def test_4_two_equal_cox1_copies_rotation_revcomp_invariant():
    s = _rs(3000, 11)
    ring = s[:700] + MARK + s[700:2000] + MARK + s[2000:]          # two COX1 copies with different flanks
    L = len(ring)
    outs = set()
    for k in (0, 1, 350, 700, 760, 1500, 2100, 2500, L - 1):
        for flip in (False, True):
            x = ring[k:] + ring[:k]
            x = cn.revcomp(x) if flip else x
            r = cn.canon(x, Params(), locate=_locate_all)
            assert r.canon == "ok" and r.seq.startswith(MARK), (k, flip)
            outs.add(r.seq)
    assert len(outs) == 1


# ------------------------------------------------------------------ #5 sdbg: SDBG.tag independent of earlier assemble() calls
def test_5_assemble_twice_same_tags():
    rng = random.Random(5)
    rep = _rs(1500, 51)
    ring = _rs(4000, 52) + rep + _rs(4000, 53) + rep           # a repeat: branching l0 graph, rebuilt at larger ell
    reads = []
    for _ in range(300):
        k = rng.randrange(len(ring))
        r = (ring + ring)[k:k + 3000]
        reads.append(cn.revcomp(r) if rng.random() < 0.5 else r)
    t1 = [c.sdbg.tag for c in assemble(reads, Params())]
    t2 = [c.sdbg.tag for c in assemble(reads, Params())]
    assert t1 and t1 == t2


def test_5_tags_unique_within_run_incl_thread_rebuilds(monkeypatch):
    """All SDBGs of one assemble() + thread_assembly() run (kept graphs and thread rebuilds) have distinct tags, and the
    full tag sequence is identical for a second run in the same process."""
    from mtasm.sdbg import graph as G
    from mtasm.sdbg.thread import thread_assembly
    made = []
    orig = G.SDBG.__init__

    def rec(self, *a, **k):
        orig(self, *a, **k)
        made.append(self.tag)
    monkeypatch.setattr(G.SDBG, "__init__", rec)
    rng = random.Random(55)
    rep = _rs(3500, 56)                                     # longer than the reads: thread_component rebuilds at larger ell
    ring = _rs(4000, 57) + rep + _rs(4000, 58) + rep
    reads = []
    for _ in range(300):
        k = rng.randrange(len(ring))
        r = (ring + ring)[k:k + 3000]
        reads.append(cn.revcomp(r) if rng.random() < 0.5 else r)
    runs = []
    for _ in range(2):
        made.clear()
        comps = assemble(reads, Params())
        kept = [c.sdbg.tag for c in comps]
        n_asm = len(made)
        tr = thread_assembly(comps, Params())
        runs.append((list(made), kept, [t.comp.sdbg.tag for t in tr if t.comp is not None]))
        assert len(made) == len(set(made)), made                 # no tag reused inside one run
        assert set(kept) <= set(made[:n_asm])
        assert len(made) > n_asm                                  # thread rebuilds happened in this run
        num = lambda t: int(t.split("_")[1])
        assert min(map(num, made[n_asm:])) > max(map(num, made[:n_asm]))   # rebuilds continue the run's counter
    assert runs[0] == runs[1]
