"""Read threading (sDBG part; the pure resolve_walks logic is in mtasm/walks.py): resolve repeats of the unitig graph with the reads' own walks (DESIGN 5.4 resolve_repeats).

For every branching unitig r (oriented ids ou = 2*uid + strand) count the reads that walk a -> r -> b. The repeat is
unzipped only if the pairs form a clean bijection (every in-edge has one partner whose support is >= min_thread and
whose runner-up is < conflict_frac of it) AND the number of pairs equals the estimated copy number. Anything else is
recorded as unresolved (reason repeat_conflict): reads that are too short to span the repeat give no pair, and we never
guess. A resolved component is a single closed walk (a circle) that visits every branching unitig exactly copy times.
"""
from __future__ import annotations
import numpy as np
from mtasm.config import Params
from mtasm.io.fastx import revcomp

# Pure graph part (HAIRPIN_CHECK, ThreadResult, _preds, count_triples, resolve_walks) moved to mtasm/walks.py (Phase 2):
# re-exported here unchanged (same objects) so old imports keep working.
from mtasm.walks import HAIRPIN_CHECK, ThreadResult, _preds, count_triples, resolve_walks  # noqa: F401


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
    from mtasm.sdbg.graph import build_sdbg, rebuild_variants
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
            # MED-1: the floored and (when the floor binds) the floor-free rebuild are both attempts
            for g2 in rebuild_variants(lambda f: build_sdbg([g.seqs[loc[i]] for i in ids], p, ell, None,
                                                            [g.sk[loc[i]] for i in ids], ids, g.counter, f), g, p):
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
            if attempts[-1].status == "resolved":
                break
    res = next((a for a in attempts if a.status == "resolved"), None)
    if res is None and p.linear_solver:               # P2: no ring solution -> try the open-path (linear + ITR) solver on each attempt
        from mtasm.sdbg.linear import solve_linear
        for a in attempts:
            lr = solve_linear(a.comp or c, p)
            if lr is not None:
                return lr
    res = res or min(attempts, key=lambda a: len(a.unresolved))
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
