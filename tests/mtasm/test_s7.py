"""S7: polish (5.7), canon (5.8), decide (5.9 / 7), no-gene-gate. Mutation checks flip the marked tests."""
import random
from dataclasses import replace
import pytest
from mtasm.config import Params
from mtasm.core import canon as cn, decide as dc, paths, polish as pl
from mtasm.model import CircEvidence, GeneHit, PathCand, Replicon
from mtasm.core.paths import RepliconSet
from mtasm.io.fastx import read_fastx
import simulate
from test_s6_replicons import _run, _mol, _reads

P = Params()


def _rand(n, seed=7):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


# ------------------------------------------------------------------------------------------------ canon: logic (fake locate)
MARK = _rand(90, 3)


def _fake_locate(offset_first=0, calls=None):
    """COX1 'hit' = MARK location on the doubled circle (either strand). The first call is shifted by offset_first bp."""
    n = {"i": 0}

    def loc(seq):
        n["i"] += 1
        if calls is not None:
            calls.append(len(seq))
        off = offset_first if n["i"] == 1 else 0
        i = seq.find(MARK)
        if i >= 0:
            return [GeneHit("COX1", "q", i + off, i + off + 90, 1, 100.0, 1.0, "fake", 2 if off else 1)]
        j = seq.find(cn.revcomp(MARK))
        if j >= 0:
            return [GeneHit("COX1", "q", j - off, j + 90 - off, -1, 100.0, 1.0, "fake", 2 if off else 1)]
        return []
    return loc


def _ring(n=3000):
    s = _rand(n, 11)
    return s[:1000] + MARK + s[1000:]


def test_canon_logic_rotation_revcomp_invariant():
    s = _ring()
    ref = cn.canon(s, P, locate=_fake_locate()).seq
    assert ref.startswith(MARK)
    for k in (0, 5, 777, 1020, 1050, 2999):
        for flip in (False, True):
            x = s[k:] + s[:k]
            x = cn.revcomp(x) if flip else x
            r = cn.canon(x, P, locate=_fake_locate())
            assert r.seq == ref and r.canon == "ok", (k, flip)


def test_canon_second_pass_fixes_offset():
    """Pass 1 start is 2 bp off (cox1 frameshift extrapolation, REVIEW_A6A7 HIGH 1); pass 2 repairs it. One pass does not."""
    s = _ring()
    ref = cn.canon(s, P, locate=_fake_locate()).seq
    r2 = cn.canon(s, P, locate=_fake_locate(offset_first=2))
    assert r2.seq == ref and r2.canon == "ok" and r2.passes == 2 and r2.shift2 == 2
    r1 = cn.canon(s, replace(P, canon_passes=1), locate=_fake_locate(offset_first=2))
    assert r1.seq != ref                                  # mutation: one pass is not enough


def test_canon_unstable_and_none():
    s = _ring()
    n = {"i": 0}

    def always_off(seq):                                   # a search that drifts further on every call: never converges
        n["i"] += 1
        i = seq.find(MARK)
        return [GeneHit("COX1", "q", i + 2 * n["i"], i + 2 * n["i"] + 90, 1, 1.0, 1.0, "fake", 2)] if i >= 0 else []
    assert cn.canon(s, P, locate=always_off).canon == "unstable"
    r = cn.canon(_rand(2000, 5), P, locate=lambda q: [])
    assert r.canon == "none" and r.seq == _rand(2000, 5)


def test_canon_reuses_hit_table_when_unchanged():
    calls = []
    s = _ring()
    first = cn.canon(s, P, locate=_fake_locate()).seq
    cn.canon(first, P, locate=_fake_locate(calls=calls))
    assert len(calls) == 1                                # md5 unchanged after pass 1: no second search


# ------------------------------------------------------------------------------------------------ canon: real diamond
def _cox1(fx):
    m = fx["molecules"][0]
    a = next(g for g in m["genes"] if g["gene"] == "COX1")
    return m["seq"], a


def test_canon_real_rotation_revcomp_and_frameshift():
    fx = simulate.fixture("a", 1)
    s, a = _cox1(fx)
    assert a["strand"] in (1, -1)
    mid = (a["start"] + a["end"]) // 2
    variants = {"plain": s, "frameshift": s[:mid] + s[mid + 1:]}           # 1 nt deleted inside COX1 (net frameshift)
    for name, seq in variants.items():
        L = len(seq)
        cuts = [0, a["start"] + 100, mid + 5, a["end"] - 40, L // 2]
        outs = set()
        for k in cuts:
            x = seq[k:] + seq[:k]
            for flip in (False, True):
                y = cn.revcomp(x) if flip else x
                r = cn.canon(y, P)
                assert r.canon == "ok", (name, k, flip, r)
                outs.add(r.md5)
        assert len(outs) == 1, (name, outs)


# ------------------------------------------------------------------------------------------------ polish
def _hp_positions(s, run=3, n=3):
    out, i = [], 100
    while len(out) < n and i < len(s) - 100:
        j = i
        while j < len(s) and s[j] == s[i]:
            j += 1
        if j - i >= run and (not out or i - out[-1] > 500):
            out.append(i)
        i = max(j, i + 1)
    return out


def test_polish_fixes_snvs_and_homopolymer_indels(fixtures_dir):
    truth = _mol(fixtures_dir, "a")[0][1]
    reads = _reads(fixtures_dir, "a")
    rng = random.Random(5)
    bad = list(truth)
    sites = sorted(rng.sample(range(3, len(truth) - 3), 8)) + [4, len(truth) - 5]       # 10 SNVs, incl. both sides of the junction
    for q in sites:
        bad[q] = rng.choice([c for c in "ACGT" if c != truth[q]])
    hp = _hp_positions(truth, 3, 3)
    assert len(hp) == 3
    for q in sorted(hp, reverse=True):
        bad[q] = ""                                                  # 3 homopolymer deletions
    bad = "".join(bad)
    assert bad != truth and len(bad) == len(truth) - 3
    fixed, st = pl.polish(bad, reads, P)
    assert fixed == truth or _same_circle(fixed, truth), st
    assert st["changes"] >= 13 and st["rounds"] <= P.polish_rounds and st["mean_depth"] > 20
    # no new errors on an already correct sequence: 0 changes, stops after round 1
    same, st0 = pl.polish(truth, reads, P)
    assert same == truth and st0["changes"] == 0 and st0["rounds"] == 1
    # mutation: impossible vote thresholds change nothing
    nop, stn = pl.polish(bad, reads, replace(P, polish_min_frac=1.01, polish_homopolymer_frac=1.01))
    assert nop == bad and stn["changes"] == 0


def _same_circle(a, b):
    return len(a) == len(b) and a in b + b


def test_polish_no_reads_is_noop():
    s = _rand(500)
    assert pl.polish(s, None, P)[0] == s


# ------------------------------------------------------------------------------------------------ decide (synthetic, per verdict/status)
def _rep(id_="r", circular="yes", repcheck="ok", depth=30.0, L=8000, role="mt", conflict=False, reason="", seq=None, genes=None):
    c = PathCand(id=id_, seq=seq if seq is not None else _rand(L, hash(id_) % 1000), length=L)
    ev = CircEvidence(circular=circular, conflict=conflict, span_reads=5)
    return Replicon(id=id_, best=c, circ=ev, repcheck=repcheck, depth=depth, role=role, reason=reason,
                    gene_completeness=genes or {})


def _set(reps=(), lins=(), un=()):
    return RepliconSet(replicons=list(reps), linears=list(lins), unassigned=list(un))


@pytest.mark.parametrize("kw,reason", [
    (dict(circular="unverified"), "circ_unverified"),
    (dict(circular="hint"), "circ_hint"),
    (dict(repcheck="conflict"), "repeat_conflict"),
    (dict(repcheck="unresolved"), "repeat_conflict"),
    (dict(circular="annotated"), "annotated_only"),
    (dict(circular="unverified", depth=2.0), "low_depth"),
    (dict(conflict=True), "repeat_conflict"),
])
def test_decide_partial_reasons(kw, reason):
    d = dc.decide(_set([_rep(**kw)]), P)
    assert d.status == "partial" and d.kind == "genes" and d.mt_partial[0].reason == reason and not d.mt_circles


def test_decide_linear_molecule_counts_as_complete():
    """PLAN 10.4 / T15a: linear_molecule is an end-to-end resolved main molecule (verdict linear_molecule, role mt); topology reported separately."""
    d = dc.decide(_set([], [_rep("l", circular="no", reason="linear_molecule")]), P)
    assert d.status == "complete" and d.kind == "circles" and not d.mt_circles and d.reasons == []
    assert d.mt_partial[0].verdict == "linear_molecule" and d.mt_partial[0].role == "mt"
    d = dc.decide(_set([], [_rep("l", circular="no", reason="linear_molecule"), _rep("b", circular="no", reason="broken")]), P)
    assert d.status == "complete_with_partial" and d.kind == "circles+genes" and d.reasons == ["broken"]
    d = dc.decide(_set([], [_rep("l", circular="no", reason="linear_molecule"), _rep("m", circular="no", reason="linear_molecule")]), P)
    assert d.status == "complete" and [r.verdict for r in d.mt_partial] == ["linear_molecule"] * 2           # two linear chromosomes
    d = dc.decide(_set([_rep("c")], [_rep("l", circular="no", reason="linear_molecule")]), P)
    assert d.status == "complete" and len(d.mt_circles) == 1
    d = dc.decide(_set([], [_rep("b", circular="no", reason="broken")]), P)
    assert d.status == "partial"                                                      # broken alone stays partial


def test_decide_low_depth_needs_reads():
    d = dc.decide(_set([_rep(circular="unverified", depth=0.0)]), P, has_reads=False)
    assert d.mt_partial[0].reason == "circ_unverified"


def test_decide_circle_and_linear_reasons():
    d = dc.decide(_set([_rep()]), P)
    assert d.status == "complete" and d.kind == "circles" and d.exit_code == 0
    for rsn in ("broken", "linear_or_broken"):
        d = dc.decide(_set([], [_rep("l", circular="no", reason=rsn)]), P)
        assert d.status == "partial" and d.mt_partial[0].reason == rsn and d.mt_partial[0].verdict == "partial"
    d = dc.decide(_set([_rep("c")], [_rep("l", circular="no", reason="broken")]), P)
    assert d.status == "complete_with_partial" and d.kind == "circles+genes"
    assert d.reasons == ["broken"]


def test_decide_excluded_and_terminals():
    d = dc.decide(_set([_rep("m")], [], [_rep("u", role="unassigned_circle")]), P)
    assert d.status == "complete" and [r.id for r in d.excluded] == ["u"] and d.excluded[0].reason == "unassigned_circle"
    assert [r.id for r in d.mt_circles] == ["m"]
    for t, code in (("foreign_only", 0), ("numt_only", 0), ("not_found", 0), ("resource_limit", 0), ("error", 3)):
        d = dc.decide(_set(), P, terminal=t)
        assert (d.status, d.kind, d.exit_code) == (t, "none", code)
    assert dc.decide(_set(), P).status == "not_found"


def test_decide_dimer_not_circle():
    mono = _rand(3000, 21)
    dimer = _rep("d", seq=mono + mono, L=6000, repcheck="none")
    d = dc.decide(_set([dimer]), P)
    assert d.mt_partial and d.mt_partial[0].reason == "repeat_conflict"
    ok = _rep("d2", seq=mono + mono, L=6000, repcheck="ok")                  # repcheck ok overrides
    assert dc.decide(_set([ok]), P).status == "complete"
    d3 = dc.decide(_set([_rep("d3", seq=mono + mono, L=6000, repcheck="none")]), replace(P, dimer_min_period=10**6))
    assert d3.status == "complete"                                           # mutation: threshold bites


def test_decide_length_warning_only():
    d = dc.decide(_set([_rep("s", L=3000), _rep("l", L=70000, seq=_rand(70000, 4)), _rep("n")]), P)
    assert d.length_warnings == {"s": "short", "l": "long"} and len(d.mt_circles) == 3 and d.status == "complete"


def test_decide_gene_count_never_gates():
    few = _rep("few", genes={"pcg": "0/13", "rrna": "0/2"})
    assert dc.decide(_set([few]), P).status == "complete"


# ------------------------------------------------------------------------------------------------ decide on fixtures (a)(b)(c)(f)(h)(i)(j)
def test_decide_fixture_a_b(fixtures_dir):
    for n in "ab":
        rs, _ = _run(fixtures_dir, n)
        d = dc.decide(rs, P)
        assert d.status == "complete" and len(d.mt_circles) == 1 and not d.mt_partial, n


def test_decide_fixture_c(fixtures_dir):
    contig = next(read_fastx(fixtures_dir / "c" / "contigs.fa")).seq
    cands = paths.candidates_from_contigs([("tandem", contig, 30.0)], P)
    d = dc.decide(paths.replicons(cands, _reads(fixtures_dir, "c"), P), P)
    assert d.status == "complete" and len(d.mt_circles) == 1


def test_decide_fixture_f_multi_ring(fixtures_dir):
    rs, _ = _run(fixtures_dir, "f")
    d = dc.decide(rs, P)
    assert d.status == "complete" and len(d.mt_circles) == 4 and not d.mt_partial          # 3 rings + minicircle
    assert {r.role for r in d.mt_circles} == {"mt", "minicircle"}
    # mutation: forcing a conflict on one ring turns the run into complete_with_partial
    rs.replicons[0].repcheck = "conflict"
    d2 = dc.decide(rs, P)
    assert d2.status == "complete_with_partial" and len(d2.mt_circles) == 3
    rs.replicons[0].repcheck = "ok"


def test_decide_fixture_h_linear(fixtures_dir):
    rs, _ = _run(fixtures_dir, "h")
    d = dc.decide(rs, P)
    assert d.status == "complete" and not d.mt_circles and d.reasons == [] and d.mt_partial[0].reason == "linear_molecule"     # T15a: linear_molecule is complete


def test_decide_mixed_a_plus_e(fixtures_dir):
    rs_a, _ = _run(fixtures_dir, "a")
    fx = simulate.fixture("e", 1)
    s, gap = fx["molecules"][0]["seq"], fx["notes"]["gap"]
    lin = s[gap[1]:] + s[:gap[0]]
    rs_e = paths.replicons(paths.candidates_from_contigs([("e", lin)], P), _reads(fixtures_dir, "e"), P)
    d = dc.decide(_set(rs_a.replicons, rs_e.linears), P)
    assert d.status == "complete_with_partial" and d.kind == "circles+genes" and d.reasons == ["broken"]


def test_no_gene_gate_fixture_i_and_j(fixtures_dir):
    rs, _ = _run(fixtures_dir, "i")
    d = dc.decide(rs, P)
    assert d.status == "complete" and len(d.mt_circles) == 1
    gc = d.mt_circles[0].gene_completeness
    assert gc["pcg"] == "11/13" and set(gc["missing"]) >= {"ATP8", "ND4L"}
    rs, _ = _run(fixtures_dir, "j")
    d = dc.decide(rs, P)
    assert [r.reason for r in d.excluded] == ["unassigned_circle"] and len(d.mt_circles) == 1
    assert all(r.role != "unassigned_circle" for r in d.mt_circles)


def test_linear_molecule_verdict_names_and_counts():
    """T15a: verdict linear_molecule keeps the _mt_linear file name (also older result.json: partial + reason linear_molecule); n_linear counted apart."""
    from mtasm.export import status as stt, writer
    items = [("circle", ""), ("linear_molecule", "linear_molecule"), ("partial", "linear_molecule"), ("partial", "broken")]
    assert writer.unit_names(items, "pre") == ["pre_mt_circle_1", "pre_mt_linear_1", "pre_mt_linear_2", "pre_mtDNA_contig"]
    rep = lambda v, r: {"id": "x", "length": 1, "depth": 1, "rel_copy": 1, "role": "mt", "verdict": v, "reason": r, "circular": "no", "method": "", "span_reads": 0,
                        "repcheck": "none", "gene_completeness": None}
    st = stt.build({}, {"status": "complete", "kind": "circles", "reasons": [], "replicons": [rep("linear_molecule", "linear_molecule"), rep("partial", "broken")]}, [], {})
    assert st["n_linear"] == 1 and st["n_partial"] == 1 and st["n_circles"] == 0
