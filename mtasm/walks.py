"""Read threading, pure graph part (DESIGN 5.4 resolve_repeats; moved here from sdbg/thread.py in Phase 2).

Layer-neutral (imports only config / copynum / model-level code, no numpy, no sdbg, no core), so both the sDBG path
(sdbg.thread.thread_sdbg) and the external-graph path (core.graphcand) can import it at top level without core -> sdbg.
mtasm.sdbg.thread re-exports every name (same objects).

For every branching unitig r (oriented ids ou = 2*uid + strand) count the reads that walk a -> r -> b. The repeat is
unzipped only if the pairs form a clean bijection (every in-edge has one partner whose support is >= min_thread and
whose runner-up is < conflict_frac of it) AND the number of pairs equals the estimated copy number. Anything else is
recorded as unresolved (reason repeat_conflict): reads that are too short to span the repeat give no pair, and we never
guess. A resolved component is a single closed walk (a circle) that visits every branching unitig exactly copy times.

HAIRPIN_CHECK lives here: resolve_walks reads mtasm.walks.HAIRPIN_CHECK (set it here, not on sdbg.thread, to flip it at run time;
the MTASM_HAIRPIN_CHECK env switch is unchanged).
"""
from __future__ import annotations
import os
from collections import defaultdict
from dataclasses import dataclass, field
from mtasm.config import Params
from mtasm.copynum import cp6_verdict, estimate_copy

__all__ = ["HAIRPIN_CHECK", "ThreadResult", "count_triples", "resolve_walks", "_preds"]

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
