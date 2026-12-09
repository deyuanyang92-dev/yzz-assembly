"""P2 linear-molecule solver (PLAN_beat_himt_20261209 P2).

A linear mt genome with inverted terminal repeats (ITR) folds back in the sDBG, so the closed-walk threader finds no unique start
(no_unique_start) and the component only yields unresolved_part pieces. solve_linear reads the component as an open path:

  1. no ring solution (the caller only comes here after thread_sdbg failed) and the component is not a ring;
  2. the walk starts at a dead-end start (an oriented unitig with no predecessor; a self fold-back edge u -> rc(u) is a hairpin
     end, not a predecessor) and is extended greedily: the unique out-edge, at a branch the side with the most read support
     (unitig depth, then length), never revisiting a unitig (either strand);
  3. every unitig left over must be a short tip attached to the walk (extra length <= itr_max), so the component is one
     molecule with two end regions, not several molecules;
  4. the spelled sequence must end in the reverse complement of its start (seqov.itr_extent, the one ITR definition shared with
     circ.linear_class and bench/accuracy.py: end-anchored banded gapped alignment, PLAN_beat_himt 8.3; range up to p.itr_max).
Anything else returns None and the caller keeps the old behaviour (unresolved). Pure function of the component: no reads here;
read support of the two ends is judged later by circ.linear_class (broken, not linear_molecule, when an end has no pile-up).
"""
from __future__ import annotations

from mtasm.config import Params
from mtasm.io.fastx import revcomp


def _unitig_ends(g, ou):
    P = g.uts[ou >> 1].path
    return (P[0], P[-1]) if ou % 2 == 0 else (P[-1] ^ 1, P[0] ^ 1)


def open_sequence(g, path):
    """Spell an open walk of oriented unitigs (adjacent unitigs overlap by g.ov bp); None when a unitig cannot be spelled."""
    from mtasm.sdbg.spell import spell_unitig
    parts = []
    for i, ou in enumerate(path):
        s = spell_unitig(g, ou >> 1)
        if s is None:
            return None
        s = s if ou % 2 == 0 else revcomp(s)
        if i > 0:
            s = s[max(0, g.ov.get((_unitig_ends(g, path[i - 1])[1], _unitig_ends(g, ou)[0]), 0)):]
        parts.append(s)
    return "".join(parts)


def _graph(g, uids):
    """succ / pred restricted to the component, without self fold-back edges (u -> u or u -> rc(u)): a hairpin returns to itself."""
    succ = {}
    for ou in (2 * u + s for u in uids for s in (0, 1)):
        succ[ou] = sorted(v for v in g.succ.get(ou, ()) if (v >> 1) in uids and (v >> 1) != (ou >> 1))
    pred = {ou: [] for ou in succ}
    for ou, S in succ.items():
        for v in S:
            pred[v].append(ou)
    return succ, pred


def _walk(g, start, succ):
    path, seen = [start], {start >> 1}
    while True:
        nxt = [v for v in succ[path[-1]] if (v >> 1) not in seen]
        if not nxt:
            return path
        v = max(nxt, key=lambda x: (g.uts[x >> 1].depth, len(g.uts[x >> 1].path), -x))
        path.append(v)
        seen.add(v >> 1)


def solve_linear(comp, p: Params | None = None, why: list | None = None):
    """-> ThreadResult(status="linear") or None (see module docstring). why: optional list that receives the reason of a None."""
    from mtasm import seqov
    from mtasm.sdbg.spell import spell_unitig
    from mtasm.walks import ThreadResult
    p = p or Params()

    def no(msg):
        if why is not None:
            why.append(msg)
        return None
    if not getattr(p, "linear_solver", True) or comp.cyclic:
        return no("off_or_cyclic")
    g, uids = comp.sdbg, set(comp.uids)
    succ, pred = _graph(g, uids)
    starts = [ou for ou, P in pred.items() if not P]
    if not starts:
        return no("no_dead_end_start")
    walks = [_walk(g, s, succ) for s in starts]

    def support(w):
        return sum(g.uts[o >> 1].depth * len(g.uts[o >> 1].path) for o in w)
    path = max(walks, key=lambda w: (support(w), -w[0]))
    on = {o >> 1 for o in path}
    for u in sorted(uids - on):                      # leftovers must be short tips hanging off the walk
        ous = (2 * u, 2 * u + 1)
        nb = [(w, o) for o in ous for w in path if o in succ[w] or w in succ[o]]
        if not nb:
            return no("leftover_not_attached")
        s = spell_unitig(g, u)
        if s is None:
            return no("unspellable")
        ov = max(g.ov.get((_unitig_ends(g, w)[1], _unitig_ends(g, o)[0]), 0) if o in succ[w]
                 else g.ov.get((_unitig_ends(g, o)[1], _unitig_ends(g, w)[0]), 0) for w, o in nb)
        if len(s) - ov > p.itr_max:
            return no(f"leftover_long:{len(s) - ov}")
    seq = open_sequence(g, path)
    if not seq or len(seq) < p.cand_min_len:
        return no("short")
    len5, len3, itr_id = seqov.itr_extent(seq, max_len=p.itr_max, min_len=p.overlap_min)   # unified ITR definition (PLAN 8.3)
    if not len5:
        return no("no_itr")
    tot = sum(len(g.uts[o >> 1].path) for o in path)
    depth = support(path) / tot if tot else 0.0
    return ThreadResult("linear", reason="linear_itr", ell=comp.ell, path=path, seq=seq, length=len(seq), base_depth=depth,
                        visits={o >> 1: 1 for o in path}, comp=comp, warnings=[{"itr": len5, "itr3": len3, "identity": itr_id}])
