"""Layer-neutral sequence-overlap primitives (moved unchanged from core/circ.py for P2): window identity of two overlaps, low
complexity, the SelfOv record and the inverted-terminal-repeat scan. Imports only config / io (no sdbg, no core), so sdbg/linear.py
can use the same ITR test as the verdict without sdbg -> core. mtasm.core.circ re-exports every name (same objects)."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from mtasm.config import Params
from mtasm.io.fastx import revcomp

__all__ = ["distinct4_frac", "is_low_complexity", "overlap_identity", "_overlap_aln", "_overlap_aln_window", "banded_ed", "SelfOv", "inverted_terminal", "itr_extent"]


def distinct4_frac(s: str) -> float:
    n = len(s) - 3
    if n <= 0:
        return 0.0
    return len({s[i:i + 4] for i in range(n)}) / min(256, n)


def is_low_complexity(s: str, p: Params) -> bool:
    return distinct4_frac(s) < p.lowc_min_distinct4


def overlap_identity(a: str, b: str, p: Params) -> float:
    """Identity of two equal-length overlaps; windows of ident_window bp, each may shift by +-ident_slack (cumulative)
    so that a few indels do not zero the identity. R7 H4: a shift of k bp between windows costs k edits
    (ident_indel_penalty), so drifting offsets over a long (1.5-5 kb) overlap no longer score as identical."""
    return _overlap_aln(a, b, p)[0]


def banded_ed(a: str, b: str, band: int) -> int:
    """Global edit distance in a diagonal band.

    The overlap scanner's windowed alignment is deliberately cheap, but can
    lose an otherwise excellent overlap when several nearby indels move the
    best diagonal beyond ``ident_slack``.  This bounded fallback is only used
    for a failed candidate and therefore keeps the common path unchanged.
    """
    n, m = len(a), len(b)
    inf = n + m + 1
    band = max(0, int(band)) + abs(n - m)
    prev = {j: j for j in range(min(m, band) + 1)}
    for i, ch in enumerate(a, 1):
        cur = {}
        for j in range(max(0, i - band), min(m, i + band) + 1):
            best = i if j == 0 else inf
            if j:
                best = min(best, prev.get(j - 1, inf) + (ch != b[j - 1]),
                           cur.get(j - 1, inf) + 1)
            best = min(best, prev.get(j, inf) + 1)
            cur[j] = best
        prev = cur
    return prev.get(m, inf)


def _overlap_aln_window(a: str, b: str, p: Params) -> tuple:
    """(identity, d0): d0 = offset of the first window (a[0] ~ b[d0]); see overlap_identity."""
    n = min(len(a), len(b))
    if n == 0:
        return 0.0, 0
    A = np.frombuffer(a[:n].encode(), np.uint8)
    B = np.frombuffer(b.encode(), np.uint8)
    w, s, d, mism = p.ident_window, p.ident_slack, 0, 0
    pen = getattr(p, "ident_indel_penalty", True)
    d0 = None
    for i in range(0, n, w):
        seg = A[i:i + w]
        m = len(seg)
        best = None
        for dd in sorted(range(d - s, d + s + 1), key=lambda x: abs(x - d)):
            j = i + dd
            if j < 0 or j + m > len(B):
                continue
            mm = int((seg != B[j:j + m]).sum())
            if best is None or mm < best[0]:
                best = (mm, dd)
            if mm == 0:
                break
        if best is None:
            best = (m, d)
        mism += best[0] + (abs(best[1] - d) if pen and d0 is not None else 0)
        if d0 is None:
            d0 = best[1]
        d = best[1]
    return max(0.0, 1.0 - mism / n), (d0 or 0)


def _overlap_aln(a: str, b: str, p: Params) -> tuple:
    """Window alignment with a banded edit-distance fallback (BUG A)."""
    n = min(len(a), len(b))
    if n == 0:
        return 0.0, 0
    ident, d0 = _overlap_aln_window(a, b, p)
    # BUG A: a cluster of indels can make the greedy window walk score below
    # the strict overlap threshold even though the global overlap is good.
    # Bound both work and memory: mitochondrial terminal overlaps are small;
    # very long comparisons retain the old result.
    if ident < p.overlap_identity and n <= 20_000:
        ed = banded_ed(a[:n], b[:n], max(4, p.ident_slack * 4))
        ident = max(ident, max(0.0, 1.0 - ed / n))
    return ident, d0


@dataclass
class SelfOv:
    shift: int          # seq[shift:] ~ seq[:L-shift]
    ov: int
    identity: float
    copies: float
    low_complexity: bool


def inverted_terminal(seq: str, p: Params) -> SelfOv | None:
    """H4 (DESIGN_GFA_AND_GRAPH.md §7.2.2; §7.5 ruling 5: diagnosis only). Inverted terminal repeat: the end of seq is the
    reverse complement of its start (seq[L-ov:] ~ revcomp(seq[:ov])), overlap_min <= ov <= overlap_max, identity >=
    overlap_identity, not low complexity. Never used to cut or circularise: telomeric ITRs of linear mt (Chlamydomonas, some
    cnidarians, yeasts) are real sequence. SelfOv.shift is L - ov (where the repeat starts at the end), copies 0."""
    L = len(seq)
    W = min(p.overlap_max + p.ident_window, L // 2)
    if W < p.overlap_min:
        return None
    t = revcomp(seq[L - W:])            # ITR of length ov  <=>  t[:ov] ~ seq[:ov]
    A = np.frombuffer(seq[:W].encode(), np.uint8)
    B = np.frombuffer(t.encode(), np.uint8)
    w, ov, mism = p.ident_window, 0, 0
    for i in range(0, W, w):
        mm = int((A[i:i + w] != B[i:i + w]).sum())
        m = min(w, W - i)
        if (mism + mm) / (i + m) > 1 - p.overlap_identity or mm > (1 - p.overlap_identity) * w + 1:
            # refine inside the failing window: extend base by base while matching
            j = i
            while j < W and A[j] == B[j]:
                j += 1
            ov = j
            break
        mism += mm
        ov = i + m
    if ov < p.overlap_min or ov > p.overlap_max:
        return None
    ident = overlap_identity(t[:ov], seq[:ov], p)
    if ident < p.overlap_identity or is_low_complexity(seq[:ov], p):
        return None
    return SelfOv(L - ov, ov, ident, 0.0, False)


# ---- unified ITR extent (PLAN_beat_himt_20261209 section 8.3) -----------------------------------------------------------------------
# Lives here (layer-neutral) because sdbg/linear.py must use it and sdbg never imports core; mtasm.core.itr re-exports it.
_RC_ITR = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _rc_itr(s: str) -> str:
    return s.translate(_RC_ITR)[::-1]


def itr_extent(seq, max_len=3000, min_len=50, band=16, xdrop=30, mismatch=-3, gap=-3, min_identity=0.98):
    """-> (len5, len3, identity): ITR length at the 5' end, at the 3' end (they differ by the net indel) and the identity of the
    alignment (matches / columns); (0, 0, 0.0) when min(len5, len3) < min_len or identity < min_identity."""
    s = seq.upper()
    n = min(max_len, len(s) // 2)
    a, b = s[:n], _rc_itr(s)[:n]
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
