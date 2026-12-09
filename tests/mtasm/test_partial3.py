"""partial3 fixes (docs/ROOTCAUSE_partial3_opus.md 4 priority 1-2):
A  unresolved_part carries the real thread failure reason (Params.unres_reason_passthrough) and linear fragments contained in a
   kept, deeper linear candidate are redundant (Params.redundant_linear);
B  a graph rebuilt at a larger ell keeps min_count >= its parent's (Params.sdbg_inherit_min_count), on the rebuild paths only.
Each test has a mutation check: the switch off must give the old answer."""
import os
import random
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import pytest
from mtasm.config import STAGE_FIELDS, Params
from mtasm.core import decide, paths
from mtasm.io.fastx import revcomp
from mtasm.model import GeneHit, PathCand
from mtasm.sdbg import graph as sg
from mtasm.sdbg import thread as th
from mtasm.walks import ThreadResult

P = Params()


def _rand(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _gene(cid):
    return [GeneHit("COX1", cid, 0, 300, 1, 100.0, 1.0, "fake")]


# ------------------------------------------------------------------------------------------------ switches / hashes
def test_switch_defaults_and_stage_hash():
    assert P.unres_reason_passthrough and P.redundant_linear and P.sdbg_inherit_min_count
    for f in ("unres_reason_passthrough", "redundant_linear", "sdbg_inherit_min_count", "redundant_end_slack"):
        assert f in STAGE_FIELDS["recruit"] and f in STAGE_FIELDS["core"]
        assert f not in STAGE_FIELDS["seed"]
        q = replace(P, **{f: False})
        assert q.stage_hash("recruit") != P.stage_hash("recruit") and q.stage_hash("core") != P.stage_hash("core")
        assert q.stage_hash("seed") == P.stage_hash("seed")


# ------------------------------------------------------------------------------------------------ A1 reason pass-through
def _unres_result(reason, seq):
    sd = SimpleNamespace(uts=[SimpleNamespace(depth=30.0)], tag="l16_2")
    comp = SimpleNamespace(uids=[0], sdbg=sd, total_len=len(seq))
    return ThreadResult("unresolved", reason=reason, ell=16, comp=comp)


@pytest.mark.parametrize("why", ["no_unique_start", "multi_cycle", "repeat_conflict"])
def test_A_unresolved_part_carries_thread_reason(monkeypatch, why):
    g = _rand(5000, 11)
    monkeypatch.setattr("mtasm.sdbg.spell.spell_unitig", lambda gr, u: g)
    cands, unres = paths.candidates_from_sdbg([_unres_result(why, g)], P)
    assert [c.kind for c in cands] == ["unresolved_part"] and cands[0].reason == why
    assert unres == [{"ell": 16, "reason": why, "n_unresolved": 0, "length": 5000}]
    rs = paths.replicons(cands, None, P, genes={"c0": _gene("c0")}, unresolved=unres)
    d = decide.decide(rs, P, has_reads=False)
    assert d.status == "partial" and d.reasons == [why]           # not folded into linear_or_broken
    # mutation: switch off -> the old hard-coded label
    q = replace(P, unres_reason_passthrough=False)
    c0, u0 = paths.candidates_from_sdbg([_unres_result(why, g)], q)
    assert c0[0].reason == "repeat_conflict" and u0[0]["reason"] == why
    d0 = decide.decide(paths.replicons(c0, None, q, genes={"c0": _gene("c0")}), q, has_reads=False)
    assert d0.reasons == ["repeat_conflict"]


def test_A_empty_thread_reason_falls_back_to_repeat_conflict(monkeypatch):
    g = _rand(3000, 12)
    monkeypatch.setattr("mtasm.sdbg.spell.spell_unitig", lambda gr, u: g)
    cands, _ = paths.candidates_from_sdbg([_unres_result("", g)], P)
    assert cands[0].reason == "repeat_conflict"


def test_A_decide_keeps_thread_reasons_only():
    for why, want in (("no_unique_start", "no_unique_start"), ("hairpin", "hairpin"), ("something_else", "linear_or_broken")):
        c = PathCand(id="c0", seq="A" * 10, length=6000, kind="unresolved_part", source="sdbg")
        r = SimpleNamespace(id="c0", best=c, role="mt", reason=why, s6_reason=None, s6_role=None, verdict="", depth=30.0)
        d = decide.decide(paths.RepliconSet(linears=[r]), P)
        assert d.reasons == [want]


# ------------------------------------------------------------------------------------------------ A2 linear containment
def _lin(cid, seq, depth, kind="linear"):
    return PathCand(id=cid, seq=seq, length=len(seq), kind=kind, depth=depth, source="sdbg")


def _three(g):
    host = _lin("c1", g, 30.0, kind="unresolved_part")
    inner = _lin("c0", g[7800:8900], 0.0)                    # broken piece inside the backbone (Haliclystus c0)
    itr = _lin("c2", revcomp(g[:1992]) + _rand(248, 98), 4.0)  # branch as in Haliclystus ERR6897437 c2: the backbone start
                                                              # (reverse strand) and 248 bp running off it
    far = _lin("c3", _rand(2500, 99), 0.0)                   # unrelated: never redundant
    return [host, inner, itr, far]


def test_A_linear_fragment_contained_in_linear_is_redundant():
    g = _rand(18000, 21)
    cands = _three(g)
    gn = {c.id: _gene(c.id) for c in cands}
    rs = paths.replicons(cands, None, P, genes=gn)
    assert {r.id for r in rs.redundant} == {"c0", "c2"}
    assert sorted(r.id for r in rs.linears) == ["c1", "c3"]
    assert all(r.verdict == "excluded" and r.reason == "redundant" for r in rs.redundant)
    d = decide.decide(rs, P, has_reads=False)
    assert {r.id for r in d.mt_partial} == {"c1", "c3"} and {"c0", "c2"} <= {r.id for r in d.excluded}
    # mutation: switch off -> every fragment stays a partial replicon (old behaviour)
    q = replace(P, redundant_linear=False)
    rs0 = paths.replicons(_three(g), None, q, genes=gn)
    assert not rs0.redundant and len(rs0.linears) == 4


def test_A_containment_needs_lower_depth():
    g = _rand(12000, 22)
    host = _lin("c1", g, 30.0)
    deep = _lin("c0", g[3000:5000], 45.0)                    # contained but deeper than the backbone: a different molecule?
    eq = _lin("c2", g[6000:8000], 30.0)                      # equal depth: not "low"
    gn = {c.id: _gene(c.id) for c in (host, deep, eq)}
    rs = paths.replicons([host, deep, eq], None, P, genes=gn)
    assert not rs.redundant and len(rs.linears) == 3


def test_A_containment_threshold_and_host_kept():
    g = _rand(12000, 23)
    host = _lin("c1", g, 30.0)
    mid = _lin("c0", g[1000:6000], 10.0)                     # contained in c1 -> redundant
    tiny = _lin("c2", g[2000:3500], 1.0)                     # contained in c1 (and in the redundant c0): host is c1
    half = _lin("c3", g[11000:] + _rand(1500, 5), 1.0)       # only 1000 / 2500 bp inside: kept
    red = paths._redundant_linear([host, mid, tiny, half], P)
    assert red == {"c0": "c1", "c2": "c1"}
    assert paths._redundant_linear([host, mid, tiny, half], replace(P, redundant_cov=1.1)) == {}


def test_A_overhang_off_a_host_end_is_covered():
    """MED-2: a flank <= overlap_max that runs off a host end counts as covered; off the middle of the host, or longer than
    overlap_max, it does not."""
    g = _rand(12000, 24)
    host = _lin("h", g, 30.0)
    start = _lin("a", _rand(240, 1) + g[:2000], 1.0)                  # + strand, flank before the host start
    end_rc = _lin("b", revcomp(g[-2000:] + _rand(240, 2)), 1.0)       # - strand, flank after the host end
    mid = _lin("c", g[5000:7000] + _rand(240, 3), 1.0)                # flank off the middle: a different molecule, kept
    long_ = _lin("d", _rand(1200, 4) + g[:3000], 1.0)                 # flank 1200 > overlap_max: kept
    red = paths._redundant_linear([host, start, end_rc, mid, long_], P)
    assert red == {"a": "h", "b": "h"}
    assert paths._redundant_linear([host, start, end_rc], replace(P, overlap_max=0)) == {}     # mutation: no end credit


def test_A_foldback_sums_both_strands_only_head_to_tail():
    """MED-2: a hairpin branch (+ and - halves meeting on the query) sums both strands; an inverted piece nested inside a +
    alignment (an inversion variant) does not."""
    g = _rand(12000, 25)
    host = _lin("h", g, 30.0)
    hairpin = _lin("a", revcomp(g[3000:3700]) + g[3700:4400], 1.0)   # - half then + half, joined at host 3700
    inv = _lin("b", g[6000:6800] + revcomp(g[6800:7200]) + g[7200:8000], 1.0)
    red = paths._redundant_linear([host, hairpin, inv], P)
    assert red == {"a": "h"}
    hp = paths._hits([hairpin], {"h": g}, P)
    assert {k[2] for k in hp} == {"+", "-"}                            # both strands really aligned (the fold rule was needed)
    assert all(paths._union_bp([(a.qstart, a.qend) for a in v]) < P.redundant_cov * hairpin.length for v in hp.values())


_BENCH = Path(os.environ.get("MTASM_BENCH", "hifimt_bench")) / "ceshi_eval/runs/mtasm"


def _graph_cands(s):
    """Linear candidates of an old run as they entered replicons(): unpolished, unrotated mito.gfa segments (paths.tsv maps
    cand_id -> seg) with candidates.tsv depths. final_mt.fa is polished and rotated to COX1 (host ends moved), so not used."""
    import csv
    d = _BENCH / s / "work/out"
    seg = {}
    for line in open(d / f"graph/{s}.mito.gfa"):
        f = line.rstrip("\n").split("\t")
        if f[0] == "S":
            seg[f[1]] = f[2]
    dep = {r["id"]: float(r["depth"]) for r in csv.DictReader(open(d / "candidates.tsv"), delimiter="\t")}
    rows = csv.DictReader((x for x in open(d / f"graph/{s}.mito.paths.tsv") if not x.startswith("#")), delimiter="\t")
    out = []
    for r in rows:
        sq = seg[r["segs"].rstrip("+-")]
        out.append(PathCand(id=r["cand_id"], seq=sq, length=len(sq), kind=r["kind"], depth=dep[r["cand_id"]], source="sdbg"))
    return out


@pytest.mark.needs_bench
@pytest.mark.parametrize("s,want", [("ERR6897437", {"c0", "c2", "c3"}), ("ERR6897438", {"c0", "c2"})])
def test_A_haliclystus_real_fragments_are_redundant(s, want):
    if not (_BENCH / s / "work/out/graph" / f"{s}.mito.paths.tsv").exists():
        pytest.skip(f"{s} old run not available (MTASM_BENCH)")
    cands = _graph_cands(s)
    red = paths._redundant_linear(cands, P)
    assert set(red) == want and set(red.values()) == {"c1"}            # only the branches; the 18 kb backbone c1 is kept
    if s == "ERR6897437":                                              # mutation: without the end credit c2 (248 bp off) stays
        assert "c2" not in paths._redundant_linear(cands, replace(P, overlap_max=0))


# ------------------------------------------------------------------------------------------------ B min_count inheritance
def test_B_floor_raises_min_count_only_when_given():
    g = _rand(9000, 31)
    gg = g + g
    reads = [gg[i:i + 3000] for i in range(0, len(g), 150)]
    a = sg.build_sdbg(reads, P, 16)
    b = sg.build_sdbg(reads, P, 16, min_count_floor=a.min_count + 7)
    assert b.min_count == a.min_count + 7 and b.min_count_floor == a.min_count + 7
    assert int(b.alive.sum()) <= int(a.alive.sum())
    assert sg.build_sdbg(reads, P, 16, min_count_floor=0).min_count == a.min_count     # no floor: unchanged


def test_B_rebuild_floor_switch():
    parent = SimpleNamespace(min_count=4)
    assert sg.rebuild_floor(parent, P) == 4
    assert sg.rebuild_floor(parent, replace(P, sdbg_inherit_min_count=False)) == 0


def _theta_reads(seed=41):
    """Ring A R B R with a 4 kb repeat R and 3 kb reads (both strands): branching at every ell, so refine, harvest and the
    thread rebuild all run."""
    A, R, B = _rand(6000, seed), _rand(4000, seed + 1), _rand(5000, seed + 2)
    ring = A + R + B + R
    rr = ring + ring
    out = []
    for i in range(0, len(ring), 60):
        s = rr[i:i + 3000]
        out.append(s if (i // 60) % 2 == 0 else revcomp(s))
    return out


@pytest.mark.parametrize("on", [True, False])
def test_B_every_rebuild_path_passes_parent_min_count(monkeypatch, on):
    p = replace(P, sdbg_inherit_min_count=on)
    calls = []
    real = sg.build_sdbg

    def spy(*a, **k):
        g = real(*a, **k)
        floor = k.get("min_count_floor", a[7] if len(a) > 7 else 0)
        calls.append((g.ell, floor, g.min_count, g.min_count_own))
        return g
    monkeypatch.setattr(sg, "build_sdbg", spy)
    comps = sg.assemble(_theta_reads(), p)
    assert any(c.branches for c in comps) or any(c.origin != "base" for c in comps)
    assert calls                                  # refine / harvest rebuilt at larger ell
    th.thread_assembly(comps, p)
    ell0 = p.sdbg_ell[0]
    assert all(c[0] > ell0 for c in calls)
    if on:
        assert calls[0][1] >= p.min_abs           # the first rebuild carries the parent's min_count
        for k, (ell, floor, mc, own) in enumerate(calls):
            if floor:
                assert mc == max(own, floor)
            else:                                 # MED-1: a floor-free rebuild only right after a binding floored one, same ell
                pe, pf, pm, po = calls[k - 1]
                assert k > 0 and pe == ell and pf > 0 and pm > po
    else:
        assert all(c[1] == 0 for c in calls)


def test_B_rebuild_variants_keeps_floor_free_graph_when_floor_binds():
    """MED-1: [floored] when the floor does not bind (identical graph, no second build), [floored, floor-free] when it binds."""
    built = []

    def build(f):
        built.append(f)
        return SimpleNamespace(min_count=max(3, f), min_count_own=3)
    assert len(sg.rebuild_variants(build, SimpleNamespace(min_count=2), P)) == 1 and built == [2]
    built.clear()
    gs = sg.rebuild_variants(build, SimpleNamespace(min_count=6), P)
    assert built == [6, 0] and [g.min_count for g in gs] == [6, 3]
    built.clear()
    assert len(sg.rebuild_variants(build, SimpleNamespace(min_count=6), replace(P, sdbg_inherit_min_count=False))) == 1
    assert built == [0]


def _family_reads(L, frac):
    """REVIEW_partial3_impl_opus.md MED-1 (mix2.py): main ring 15.5 kb at 200x and a 6.5 kb minor ring sharing 1.5 kb, error-free
    reads of length L. The inherited floor alone lost rings here that the old per-ell min_count kept."""
    def rnd_reads(ring, depth, seed):
        r = random.Random(seed)
        rr, out = ring + ring, []
        for _ in range(int(depth * len(ring) / L)):
            i = r.randrange(len(ring))
            s = rr[i:i + L]
            out.append(s if r.random() < .5 else revcomp(s))
        return out
    C = _rand(1500, 7)
    return rnd_reads(C + _rand(14000, 8), 200, 10) + rnd_reads(C + _rand(5000, 9), 200 * frac, 11)


def _rings(reads, p):
    return sorted(r.length for r in th.thread_assembly(sg.assemble(reads, p), p) if r.status in ("ring", "resolved"))


@pytest.mark.slow
@pytest.mark.parametrize("L,frac,want", [(3500, 0.12, [15500]), (3500, 0.2, [15500]), (3500, 0.25, [6500, 15500]),
                                         (3500, 0.3, [6500, 15500]), (4500, 0.14, [6500, 15500]), (4500, 0.18, [6500, 15500])])
def test_B_inherited_floor_never_loses_a_ring(L, frac, want):
    """MED-1 regression: with the switch on, the rings equal the old (switch off) ones."""
    reads = _family_reads(L, frac)
    old = _rings(reads, replace(P, sdbg_inherit_min_count=False))
    assert old == want
    assert _rings(reads, P) == old


def test_B_refine_falls_back_to_floor_free_rebuild():
    """MED-1 refine: a floored rebuild that is rejected (here: the floor kills the component, F4 retention ~0) is retried
    without the floor, so refine gives the old answer (ring A R B R with a 0.9 kb repeat closes at ell 16)."""
    A, R, B = _rand(6000, 1), _rand(900, 2), _rand(5000, 3)
    ring = A + R + B + R
    rr = ring + ring
    seqs = [rr[i:i + 3000] if (i // 60) % 2 == 0 else revcomp(rr[i:i + 3000]) for i in range(0, len(ring), 60)]
    sk = sg.sketch_many(seqs, P.sync_k, P.sync_s, P.sync_delta)
    out = {}
    for on in (False, True):
        p = replace(P, sdbg_inherit_min_count=on)
        g = sg.build_sdbg(seqs, p, p.sdbg_ell[0], None, sk)
        c = next(x for x in g.components() if x.branches)
        if on:
            g.min_count = 1000                     # a parent min_count far above anything the child can keep
        out[on] = [(x.ell, x.cyclic, x.total_len) for x in sg._refine(c, seqs, sk, p, None, 1)]
    assert out[False] == [(16, True, len(ring))] == out[True]


def test_B_first_ell_graph_has_no_floor():
    comps = sg.assemble(_theta_reads(), P)
    base = [c for c in comps if c.origin == "base"]
    for c in base:
        assert c.sdbg.min_count_floor == 0 and c.sdbg.ell == P.sdbg_ell[0]


# ------------------------------------------------------------------------------------------------ B real data (Echinopora)
_ECH = Path(os.environ.get("MTASM_BENCH", "hifimt_bench")) / "ceshi_eval/runs/mtasm/ERR13245300/work/out/work/recruit/rec.fq"


@pytest.mark.needs_bench
@pytest.mark.skipif(not _ECH.exists(), reason="Echinopora ERR13245300 rec.fq not available (MTASM_BENCH)")
def test_B_echinopora_closes_with_inherited_min_count():
    """ROOTCAUSE_partial3_opus.md 5.1: ell 8 min_count 4 fell to 2 at ell 32 -> unresolved; inherited -> one 18,278 bp ring."""
    from mtasm.io.fastx import read_fastx
    seqs = [r.seq for r in read_fastx(_ECH)]
    res = th.thread_assembly(sg.assemble(seqs, P), P)
    rings = [r for r in res if r.status in ("ring", "resolved") and r.length > 15000]
    assert len(rings) == 1 and abs(rings[0].length - 18278) <= 50
    assert rings[0].comp.sdbg.min_count >= 4
    q = replace(P, sdbg_inherit_min_count=False)                 # mutation: old behaviour
    res0 = th.thread_assembly(sg.assemble(seqs, q), q)
    assert not [r for r in res0 if r.status in ("ring", "resolved") and r.length > 15000]
    assert any(r.status == "unresolved" and r.reason == "repeat_conflict" for r in res0)
