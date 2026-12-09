"""Unified inverted-terminal-repeat (ITR) extent (PLAN_beat_himt_20261209 section 8.3).

One pure function shared by the P2 linear solver (sdbg/linear.py), circ.linear_class (inverted_terminal) and bench/accuracy.py.
End-anchored banded gapped alignment of seq[:n] against rc(seq)[:n]: both prefixes are anchored at position 0, match +1,
mismatch and gap -3, X-drop. A 1 bp homopolymer indel (HiFi noise) no longer ends the ITR the way an ungapped scan does.
Standard library only.
"""
from __future__ import annotations

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _rc(s: str) -> str:
    return s.translate(_RC)[::-1]


def itr_extent(seq, max_len=3000, min_len=50, band=16, xdrop=30, mismatch=-3, gap=-3, min_identity=0.98):
    """-> (len5, len3, identity): ITR length at the 5' end, at the 3' end (they differ by the net indel) and the identity of the
    alignment (matches / columns); (0, 0, 0.0) when min(len5, len3) < min_len or identity < min_identity."""
    s = seq.upper()
    n = min(max_len, len(s) // 2)
    a, b = s[:n], _rc(s)[:n]
    NEG = -10 ** 9
    prev = {0: (0, 0, 0)}                       # j -> (score, matches, columns) of the previous row
    for j in range(1, band + 1):
        prev[j] = (gap * j, 0, j)
    best = (0, 0, 0, 0, 0)                      # score, i, j, matches, columns
    for i in range(1, n + 1):
        cur, rowmax = {}, NEG
        for j in range(max(0, i - band), min(n, i + band) + 1):
            cands = []
            if j > 0 and (j - 1) in prev:
                sc, m, c = prev[j - 1]
                hit = a[i - 1] == b[j - 1]
                cands.append((sc + (1 if hit else mismatch), m + hit, c + 1))
            if j in prev:
                sc, m, c = prev[j]
                cands.append((sc + gap, m, c + 1))
            if (j - 1) in cur:
                sc, m, c = cur[j - 1]
                cands.append((sc + gap, m, c + 1))
            if not cands:
                continue
            cur[j] = max(cands)
            if cur[j][0] > rowmax:
                rowmax = cur[j][0]
            if cur[j][0] > best[0]:
                best = (cur[j][0], i, j, cur[j][1], cur[j][2])
        if rowmax < best[0] - xdrop:
            break
        prev = cur
    _, i, j, m, c = best
    ident = m / c if c else 0.0
    if min(i, j) < min_len or ident < min_identity:
        return (0, 0, 0.0)
    return (i, j, round(ident, 4))
