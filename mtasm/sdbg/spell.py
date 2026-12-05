"""Spell unitig sequences from read coordinates (DESIGN 5.3).

For each unitig the reads' windows that follow the unitig path form runs; a greedy cover (furthest-reaching run, then
switch at a shared tuple) stitches read slices. Slices are cut at the start of the same tuple in both reads, so they
join exactly. A cyclic unitig is returned as one genome-length string (no duplicated overlap).
"""
from __future__ import annotations
import numpy as np
from mtasm.io.fastx import revcomp


def _runs(g, P, cyclic):
    m = len(P)
    wo = g.wo
    ok = wo >= 0
    sc = g.scratch
    sc[P] = np.arange(m, dtype=np.int32)
    pf = np.where(ok, sc[np.where(ok, wo, 0)], -1).astype(np.int64)
    pr = np.where(ok, sc[np.where(ok, wo ^ 1, 0)], -1).astype(np.int64)
    sc[P] = -1
    runs = []
    for pv, step in ((pf, 1), (pr, -1)):
        idx = np.flatnonzero(pv >= 0)
        if len(idx) == 0:
            continue
        d = pv[idx[1:]] - pv[idx[:-1]]
        adj = (idx[1:] - idx[:-1]) == 1
        link = adj & ((((d - step) % m) == 0) if cyclic else (d == step))
        starts = idx[np.concatenate([[True], ~link])]
        ends = idx[np.concatenate([~link, [True]])]
        for fs, fe in zip(starts, ends):
            n = int(fe - fs + 1)
            if step == 1:
                a = int(pv[fs])
                runs.append((a, a + n - 1, 1, int(fs), a))
            else:
                a = int(pv[fe])
                runs.append((a, a + n - 1, -1, int(fe), a))
    return runs


def spell_unitig(g, uid: int):
    """Sequence of unitig uid (None if the reads do not cover it)."""
    if uid in g.seq_cache:
        return g.seq_cache[uid]
    u = g.uts[uid]
    P = np.array(u.path, dtype=np.int64)
    m = len(P)
    runs = _runs(g, P, u.cyclic)
    if u.cyclic:
        runs = runs + [(a - m, b - m, o, f0, a - m) for a, b, o, f0, _ in runs]
    target = m if u.cyclic else m - 1
    ell, k, POS, rid = g.ell, g.k, g.POS, g.rid

    def start(r, t):
        f = r[3] + r[2] * (t - r[4])
        return int(rid[f]), int(POS[f]) if r[2] == 1 else int(POS[f + ell - 1]) + k

    def end(r, t):
        f = r[3] + r[2] * (t - r[4])
        return int(rid[f]), int(POS[f + ell - 1]) + k if r[2] == 1 else int(POS[f])

    def cut(r, t1, t2, final_end):
        rd, c1 = start(r, t1)
        c2 = end(r, t1 if final_end else t2)[1] if final_end else start(r, t2)[1]
        if final_end:
            c2 = end(r, t2)[1]
        s = g.seqs[rd]
        if r[2] == 1:
            return s[c1:c2] if c2 > c1 else None
        return revcomp(s[c2:c1]) if c1 > c2 else None

    parts, cur = [], 0
    while True:
        best = None
        for r in runs:
            if r[0] <= cur <= r[1] and (best is None or r[1] > best[1]):
                best = r
        if best is None:
            g.seq_cache[uid] = None
            return None
        if best[1] >= target:
            piece = cut(best, cur, target, not u.cyclic) if not u.cyclic else cut(best, cur, target, False)
            if piece is None:
                g.seq_cache[uid] = None
                return None
            parts.append(piece)
            break
        if best[1] <= cur:
            g.seq_cache[uid] = None
            return None
        piece = cut(best, cur, best[1], False)
        if piece is None:
            g.seq_cache[uid] = None
            return None
        parts.append(piece)
        cur = best[1]
    s = "".join(parts)
    g.seq_cache[uid] = s
    return s
