"""S7 canonical start (DESIGN 5.8): rotate / reverse-complement a circular mt sequence so that the best COX1 hit starts at 0 on the
+ strand. Rotation and reverse-complement invariant. Two passes (REVIEW_A6A7 HIGH 1): the cut point of the input may lie inside
COX1 (or COX1 may carry a frameshift), so pass 1 searches the circle doubled (seq+seq: COX1 is contiguous wherever the cut is),
pass 2 repeats the search on the pass-1 result; the two must agree, otherwise canon='unstable'.
The hit table of pass 2 is reused when the pass-1 result has the same md5 as the input (no second diamond run).
"""
from __future__ import annotations
import hashlib
import tempfile
from dataclasses import dataclass
from pathlib import Path
from mtasm.config import Params
from mtasm.core import genes
from mtasm.io.fastx import revcomp, write_fasta  # noqa: F401  (revcomp lives in io/fastx.py; re-exported here)


@dataclass
class CanonResult:
    seq: str
    canon: str = "none"            # ok | unstable | none (no COX1 hit: sequence unchanged)
    shift: int = 0                 # total rotation applied (0-based start in the original orientation)
    flipped: bool = False          # reverse-complemented
    passes: int = 0
    shift2: int = 0                # start shift found in pass 2 (0 when stable)
    md5: str = ""
    skipped_pass2: bool = False    # S9: pass 2 skipped (single clean COX1 hit)


def seq_md5(seq: str) -> str:
    return hashlib.md5(seq.upper().encode()).hexdigest()


def _locate_default(p: Params, workdir):
    def f(seq: str):
        wd = Path(tempfile.mkdtemp(prefix="mtasm_canon_", dir=workdir))
        fa = wd / "q.fa"
        write_fasta(fa, [("q", seq)], width=0)
        return genes.locate_pcg(fa, p, wd)
    return f


def _cox1_start(seq: str, locate) -> tuple | None:      # (start, strand, clean)
    """(start0 in seq (mod L), strand) of the best COX1 hit on the doubled circle, or None. Best = highest score, then the
    lexicographically smallest rotated sequence (rotation / reverse-complement invariant); hits are merged across frameshifts by
    genes.locate_pcg."""
    L = len(seq)
    hits = [h for h in locate(seq + seq) if h.gene == "COX1"]
    if not hits:
        return None
    # a hit whose start lies in the second copy duplicates one of the first copy; a '-' strand hit is described by its END
    # (the gene start on the reverse strand is the right-hand end of the hit)
    # Phase 1 #4 (REVIEW_arch_codex MED 4): equal scores are broken by the oriented circular sequence each hit would produce, not
    # by the input coordinate (pos % L depends on where the input was cut, so two copies of COX1 gave rotation-dependent output)
    def pos(h):
        return (h.start if h.strand > 0 else h.end) % L

    def pick(pool):
        top = max(round(h.score, 3) for h in pool)
        tied = [h for h in pool if round(h.score, 3) == top]
        if len(tied) == 1:
            return tied[0]
        return min(tied, key=lambda h: (_apply(seq, pos(h), h.strand), h.strand < 0, pos(h)))
    # all hits compete: the two copies of a hit on the doubled circle give the same rotation, and a first-copy filter dropped a '-'
    # hit that straddles the input's cut point (it has no twin), so which copies competed depended on the cut
    best = pick(hits)
    # clean = one unsplit hit, the only COX1 hit starting in the first copy, not touching the doubled sequence's edges (S9 CPU: then
    # pass 2 on the rotated sequence cannot differ and is skipped)
    first = [h for h in hits if (h.start if h.strand > 0 else h.end - 1) < L]
    clean = best.nfrag == 1 and len(first) == 1 and best.start > 0 and best.end < 2 * L
    if best.strand > 0:
        return best.start % L, 1, clean
    return best.end % L, -1, clean


def _apply(seq: str, start: int, strand: int) -> str:
    """Rotate so that gene start is 0 on the + strand. For strand -1, start is the (exclusive) end of the hit on the input."""
    if strand > 0:
        return seq[start:] + seq[:start]
    rc = revcomp(seq)
    L = len(seq)
    return rc[(L - start) % L:] + rc[:(L - start) % L]


def canon(seq: str, p: Params | None = None, workdir=None, locate=None) -> CanonResult:
    """locate(seq) -> list[GeneHit] (default: diamond via core.genes.locate_pcg); injectable for tests."""
    p = p or Params()
    seq = seq.upper()
    locate = locate or _locate_default(p, workdir)
    res = CanonResult(seq=seq, md5=seq_md5(seq))
    cur = seq
    for k in range(max(1, p.canon_passes)):
        hit = _cox1_start(cur, locate)
        if hit is None:
            if k == 0:
                return res                         # canon=none, sequence unchanged
            res.canon = "unstable"
            break
        start, strand, clean = hit
        L = len(cur)
        nxt = _apply(cur, start, strand)
        res.passes = k + 1
        if k == 0:
            res.shift = start if strand > 0 else (L - start) % L
            res.flipped = strand < 0
            res.canon = "ok"
            if nxt == cur:                         # same md5: the hit table of pass 1 is the table of pass 2 (v1 D1)
                break
            if clean and p.canon_skip_clean:      # S9: single clean COX1 hit (no frameshift split): pass 2 is redundant
                res.skipped_pass2 = True
                cur = nxt
                break
        else:
            res.shift2 = min(start, L - start) if strand > 0 else L
            res.canon = "ok"
            if res.shift2 > p.canon_stable_tol:    # pass 2 had to move the start: it is only stable if a verification search agrees
                hv = _cox1_start(nxt, locate)
                if hv is None or hv[1] < 0 or min(hv[0], L - hv[0]) > p.canon_stable_tol:
                    res.canon = "unstable"
        cur = nxt
    res.seq = cur
    res.md5 = seq_md5(cur)
    return res
