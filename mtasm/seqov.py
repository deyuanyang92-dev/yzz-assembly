"""Layer-neutral sequence-overlap primitives (moved unchanged from core/circ.py for P2): window identity of two overlaps, low
complexity, the SelfOv record and the inverted-terminal-repeat scan. Imports only config / io (no sdbg, no core), so sdbg/linear.py
can use the same ITR test as the verdict without sdbg -> core. mtasm.core.circ re-exports every name (same objects)."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from mtasm.config import Params
from mtasm.io.fastx import revcomp

__all__ = ["distinct4_frac", "is_low_complexity", "overlap_identity", "_overlap_aln", "SelfOv", "inverted_terminal"]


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


def _overlap_aln(a: str, b: str, p: Params) -> tuple:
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
