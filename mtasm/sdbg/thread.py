"""Read threading: resolve repeats of the unitig graph with the reads' own walks (DESIGN 5.4 resolve_repeats).

For every branching unitig r (oriented ids ou = 2*uid + strand) count the reads that walk a -> r -> b. The repeat is
unzipped only if the pairs form a clean bijection (every in-edge has one partner whose support is >= min_thread and
whose runner-up is < conflict_frac of it) AND the number of pairs equals the estimated copy number. Anything else is
recorded as unresolved (reason repeat_conflict): reads that are too short to span the repeat give no pair, and we never
guess. A resolved component is a single closed walk (a circle) that visits every branching unitig exactly copy times.
"""
from __future__ import annotations
import os
from collections import defaultdict
from dataclasses import dataclass, field
import numpy as np
from mtasm.config import Params
from mtasm.copynum import cp6_verdict, estimate_copy
from mtasm.io.fastx import revcomp

# H3 (DESIGN_GFA_AND_GRAPH.md §7.2.2; default on by §7.5 ruling 6): a closed walk that folds back onto the same unitig
# (adjacent o, o^1) stays unresolved with reason 'hairpin'. Module switch (not a Params field, so the stage hash is unchanged)
# for the bench A/B: MTASM_HAIRPIN_CHECK=0 or resolve_walks(..., hairpin_check=False) turns it off.
HAIRPIN_CHECK = os.environ.get("MTASM_HAIRPIN_CHECK", "1") not in ("0", "false", "no", "off")


@dataclass
class ThreadResult:
    status: str                      # resolved | unresolved | ring (already a circular unitig) | simple (no branch, linear) | covered
    reason: str = ""                 # repeat_conflict | multi_cycle | ... (empty when resolved)
    ell: int = 0
    path: list = field(default_factory=list)       # closed walk, oriented unitig ids (resolved only)
    seq: str | None = None
    length: int = 0
    base_depth: float = 0.0
    copy: dict = field(default_factory=dict)       # uid -> copy
    pairs: dict = field(default_factory=dict)      # r -> {a: b}
    unresolved: list = field(default_factory=list) # RepCheck-like entries {node, reason, copy, in, out, w}
    visits: dict = field(default_factory=dict)     # uid -> times visited by the closed walk
    comp: object = None
    warnings: list = field(default_factory=list)   # CP6 copy_override entries {node, reason, copy_prop, copy_reads, min_pair}


# ---------------------------------------------------------------------------------------- pure graph part
def _preds(succ, r):
    return sorted({x ^ 1 for x in succ.get(r ^ 1, ())})


def count_triples(walks, succ) -> dict:
    """walks: lists of oriented unitig ids in read order. Returns {(a, r, b): n}, both strands counted."""
    w: dict = defaultdict(int)
    for s in walks:
        for i in range(1, len(s) - 1):
            a, r, b = s[i - 1], s[i], s[i + 1]
            if r in succ.get(a, ()) and b in succ.get(r, ()):
                w[(a, r, b)] += 1
                w[(b ^ 1, r ^ 1, a ^ 1)] += 1
    return w


def resolve_walks(succ: dict, depth: dict, length: dict, walks, p: Params, core=None, cp=None,
                  hairpin_check: bool | None = None) -> ThreadResult:
    """succ: oriented unitig id -> set of successors (symmetric: succ[b^1] has a^1 when succ[a] has b).
    depth/length keyed by uid. Returns a ThreadResult without sequence.
    cp: optional copynum.CopyResult (graph path, DESIGN_GFA §7.1): its copy numbers replace estimate_copy's, and a pair count that
    disagrees with them is judged by copynum.cp6_verdict (CP6, §7.5 fix 3). None = old behaviour (sDBG path, §7.1.5: unchanged).
    hairpin_check: H3 (None = module HAIRPIN_CHECK)."""
    uids = sorted(depth)
    indeg = {u: len(_preds(succ, 2 * u)) for u in uids}
    outdeg = {u: len(succ.get(2 * u, ())) for u in uids}
    base, copy = estimate_copy(depth, length, indeg, outdeg, core)
    if cp is not None:
        copy = {u: cp.copy.get(u, copy[u]) for u in uids}
    res = ThreadResult("unresolved", base_depth=base, copy=copy)
    trip = count_triples(walks, succ)
    unres, pair_map = [], {}
    for u in uids:
        r = 2 * u
        A, B = _preds(succ, r), sorted(succ.get(r, ()))
        if len(A) <= 1 and len(B) <= 1 or not A or not B:      # no branch, or a dead end (reported by the walk)
            continue
        w = {(a, b): trip.get((a, r, b), 0) for a in A for b in B}
        ent = {"node": r, "copy": copy[u], "in": len(A), "out": len(B), "w": {f"{a}>{b}": n for (a, b), n in w.items() if n}}
        if len(A) == 1 or len(B) == 1:
            if len(A) == 1 and len(B) > 1:       # the single in-edge must continue differently each visit: needs longer context
                ent["reason"] = "nested_context"
                unres.append(ent)
                continue
            m = {a: B[0] for a in A}              # many in-edges, one out-edge: deterministic
        else:
            m, bad = {}, None
            for a in A:
                ws = sorted(((w[(a, b)], b) for b in B), reverse=True)
                top, tb = ws[0]
                if top < p.min_thread:
                    bad = "no_thread"            # reads cannot span the repeat (too short) or have too little support
                    break
                if ws[1][0] >= p.min_thread and ws[1][0] >= p.conflict_frac * top:
                    bad = "ambiguous"
                    break
                m[a] = tb
            if bad is None and (len(set(m.values())) != len(B) or len(m) != len(A)):
                bad = "not_bijective"
            if bad:
                ent["reason"] = bad
                unres.append(ent)
                continue
        n_pairs = max(len(A), len(B))
        if n_pairs != copy[u]:
            v = "copy_mismatch"
            if cp is not None:
                v = cp6_verdict(cp.conf.get(u), copy[u], n_pairs, min((w[(a, b)] for a, b in m.items()), default=0), p)
            if v == "copy_mismatch":
                ent["reason"] = "copy_mismatch"
                unres.append(ent)
                continue
            if v == "copy_override":
                res.warnings.append({"node": r, "reason": "copy_override", "copy_prop": copy[u], "copy_reads": n_pairs,
                                     "min_pair": min(w[(a, b)] for a, b in m.items())})
            copy[u] = n_pairs              # CP6: the reads decide; the visit check below still verifies the closed walk
        pair_map[r] = m
        pair_map[r ^ 1] = {b ^ 1: a ^ 1 for a, b in m.items()} if len(set(m.values())) == len(m) else {}
    res.unresolved = unres
    res.pairs = {r: dict(m) for r, m in pair_map.items() if r % 2 == 0}
    if unres:
        res.reason = "repeat_conflict"
        return res
    # closed walk through the unzipped graph
    cand = [u for u in uids if indeg[u] == 1 and outdeg[u] == 1]
    if not cand:
        res.reason = "no_unique_start"
        return res
    s0 = max(cand, key=lambda u: length.get(u, 0))
    cur, prev = 2 * s0, _preds(succ, 2 * s0)[0]
    start = (cur, prev)
    path = []
    cap = p.thread_max_steps_mult * sum(copy.values()) + 10
    while len(path) <= cap:
        path.append(cur)
        S = succ.get(cur, ())
        if not S:
            res.reason = "dead_end"
            return res
        nxt = next(iter(S)) if len(S) == 1 else pair_map.get(cur, {}).get(prev)
        if nxt is None:
            res.reason = "no_pair"
            return res
        prev, cur = cur, nxt
        if (cur, prev) == start:
            break
    else:
        res.reason = "walk_cap"
        return res
    if (HAIRPIN_CHECK if hairpin_check is None else hairpin_check) and any(
            path[k] == path[k - 1] ^ 1 for k in range(len(path))):          # H3: fold-back (o, o^1), incl. the closure
        res.reason = "hairpin"
        return res
    res.path = path
    vis: dict = defaultdict(int)
    for ou in path:
        vis[ou >> 1] += 1
    res.visits = dict(vis)
    br = [u for u in uids if indeg[u] > 1 or outdeg[u] > 1]
    if any(vis.get(u, 0) != copy[u] for u in br):
        res.reason = "multi_cycle"
        res.path = []
        return res
    left = [u for u in uids if vis.get(u, 0) == 0 and depth[u] >= p.thread_min_rel_depth * base]
    if left:
        res.reason = "multi_cycle"
        res.unresolved = [{"node": 2 * u, "reason": "unvisited", "copy": copy[u], "in": indeg[u], "out": outdeg[u]} for u in left]
        res.path = []
        return res
    res.status, res.reason = "resolved", ""
    return res


# ---------------------------------------------------------------------------------------- sDBG part
def unitig_walks(g, uids=None) -> list:
    """Per read, the oriented unitigs its windows pass, in read order. Two hits of one read are joined when the second
    unitig is the same or a graph successor of the first (removed windows in between are bridged); otherwise the walk is cut."""
    wo = g.wo
    if len(wo) == 0:
        return []
    n2ou = np.full(2 * max(g.Nn, 1), -1, np.int64)
    for u in g.uts:
        if uids is not None and u.id not in uids:
            continue
        m = len(u.path)
        for i, o in enumerate(u.path):
            n2ou[o] = 2 * u.id
            n2ou[o ^ 1] = 2 * u.id + 1
    ok = wo >= 0
    ou = np.where(ok, n2ou[np.where(ok, wo, 0)], -1)
    idx = np.flatnonzero(ou >= 0)
    if len(idx) == 0:
        return []
    r, o = g.rid[idx], ou[idx]
    keep = np.concatenate([[True], (r[1:] != r[:-1]) | (o[1:] != o[:-1])])
    r, o = r[keep], o[keep]
    walks, cur, last_r = [], [], None
    for rr, oo in zip(r.tolist(), o.tolist()):
        if rr != last_r:
            if len(cur) > 1:
                walks.append(cur)
            cur, last_r = [oo], rr
            continue
        if oo in g.succ.get(cur[-1], ()):
            cur.append(oo)
        else:
            if len(cur) > 1:
                walks.append(cur)
            cur = [oo]
    if len(cur) > 1:
        walks.append(cur)
    return walks


def path_sequence(g, path) -> str | None:
    """Spell a closed walk of oriented unitigs; adjacent unitigs overlap by g.ov bp, so does the closure."""
    from mtasm.sdbg.spell import spell_unitig

    def ends(ou):
        P = g.uts[ou >> 1].path
        return (P[0], P[-1]) if ou % 2 == 0 else (P[-1] ^ 1, P[0] ^ 1)
    parts = []
    for i, ou in enumerate(path):
        s = spell_unitig(g, ou >> 1)
        if s is None:
            return None
        s = s if ou % 2 == 0 else revcomp(s)
        if i > 0:
            s = s[max(0, g.ov.get((ends(path[i - 1])[1], ends(ou)[0]), 0)):]
        parts.append(s)
    seq = "".join(parts)
    cl = g.ov.get((ends(path[-1])[1], ends(path[0])[0]), 0)
    return seq[:len(seq) - cl] if cl > 0 else seq


def thread_sdbg(g, uids, p: Params) -> ThreadResult:
    uids = set(uids)
    succ = {ou: {v for v in S if v >> 1 in uids} for ou, S in g.succ.items() if ou >> 1 in uids}
    depth = {u: g.uts[u].depth for u in uids}
    length = {u: len(g.uts[u].path) for u in uids}
    res = resolve_walks(succ, depth, length, unitig_walks(g, uids), p)
    res.ell = g.ell
    if res.status == "resolved":
        res.seq = path_sequence(g, res.path)
        if res.seq is None:
            res.status, res.reason = "unresolved", "unspellable"
        else:
            res.length = len(res.seq)
    return res


def thread_component(c, p: Params | None = None) -> ThreadResult:
    """Thread one component. A cyclic unitig is already a ring; a branch-free linear one stays as it is. A branching
    component is tried at its own ell, then rebuilt from its reads at every larger ell (the repeat must fit a window or be
    spanned by reads); the first resolved attempt wins, otherwise the attempt with the fewest unresolved repeats is kept."""
    from mtasm.sdbg.graph import build_sdbg
    p = p or Params()
    if c.cyclic:
        return ThreadResult("ring", ell=c.ell, length=c.total_len, comp=c)
    if c.branches == 0:
        return ThreadResult("simple", ell=c.ell, length=c.total_len, comp=c)
    g = c.sdbg
    attempts = [thread_sdbg(g, c.uids, p)]
    if attempts[0].status != "resolved":
        loc = {rid: i for i, rid in enumerate(g.read_ids)}
        ids = sorted(c.reads)
        for ell in [e for e in p.sdbg_ell if e > c.ell]:
            g2 = build_sdbg([g.seqs[loc[i]] for i in ids], p, ell, None, [g.sk[loc[i]] for i in ids], ids, g.counter)
            cs = [x for x in g2.components() if len(x.reads) >= max(g2.min_count, 3)]
            if not cs:
                continue
            x = max(cs, key=lambda y: (len(y.reads), y.total_len))
            if x.cyclic:
                continue
            attempts.append(thread_sdbg(g2, x.uids, p))
            attempts[-1].comp = x
            if attempts[-1].status == "resolved":
                break
    res = next((a for a in attempts if a.status == "resolved"), None) or min(attempts, key=lambda a: len(a.unresolved))
    res.comp = res.comp or c
    return res


def thread_assembly(comps, p: Params | None = None) -> list:
    """One ThreadResult per output component of assemble(). Rings and branch-free components pass through untouched; hubs whose
    leftovers were fully covered by harvested rings (residual) are reported as covered and not threaded."""
    p = p or Params()
    out, seen_hub = [], set()
    for c in comps:
        out.append(thread_component(c, p))
        h = c.family_hub
        if h is not None and h.residual and id(h) not in seen_hub:
            seen_hub.add(id(h))
            out.append(ThreadResult("covered", reason="residual_covered_by_harvest", ell=h.ell, comp=h))
    return out
