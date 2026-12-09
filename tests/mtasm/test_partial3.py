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
    for f in ("unres_reason_passthrough", "redundant_linear", "sdbg_inherit_min_count"):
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
    itr = _lin("c2", revcomp(g[:2200]), 4.0)                 # ITR fold-back branch: reverse strand of the backbone start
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
        calls.append((g.ell, floor, g.min_count))
        return g
    monkeypatch.setattr(sg, "build_sdbg", spy)
    comps = sg.assemble(_theta_reads(), p)
    assert any(c.branches for c in comps) or any(c.origin != "base" for c in comps)
    n_asm = len(calls)
    th.thread_assembly(comps, p)
    assert n_asm > 0                              # refine / harvest rebuilt at larger ell
    assert calls                                  # (thread rebuilds may add more)
    ell0 = p.sdbg_ell[0]
    assert all(ell > ell0 for ell, _, _ in calls)
    if on:
        assert all(floor >= p.min_abs and mc >= floor for _, floor, mc in calls)
    else:
        assert all(floor == 0 for _, floor, _ in calls)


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
