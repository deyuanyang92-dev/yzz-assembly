"""S evidence per sequence that needs no reads: untrimmed terminal overlap, concatemer / dimer, inverted terminal repeat (DESIGN_asmqc 5.2).
Reuses core.circ (terminal_overlap, tandem_cut, inverted_terminal) and core.decide.is_dimer; only the overlap thresholds are the qc ones."""
from __future__ import annotations
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, replace

from ..config import Params
from ..core import circ
from ..core.decide import is_dimer
from .params import QcParams


@dataclass
class StructEv:
    length: int
    overlap: int | None = None          # terminal direct overlap (bp) that was not cut
    overlap_identity: float | None = None
    trimmed_length: int | None = None   # length after cutting the overlap / the tandem to one monomer
    concatemer: bool = False
    period: int | None = None
    copies: float | None = None
    dimer: bool = False
    itr: int | None = None              # inverted terminal repeat length (diagnosis only)
    overlap_method: str | None = None   # "window" (core circ.terminal_overlap) | "global" (minimap2 recheck, REVIEW_asmqc12 HIGH-2)
    suggest_seq: str | None = None      # the trimmed sequence (written to suggest/ only; qc never edits its input)


def qc_core_params(p: Params | None, qp: QcParams) -> Params:
    """Core params with the qc overlap thresholds (core default identity 0.99, qc 0.98)."""
    return replace(p or Params(), overlap_min=qp.overlap_min, overlap_identity=qp.overlap_id)


def analyze(seq: str, p: Params | None = None, qp: QcParams | None = None) -> StructEv:
    qp = qp or QcParams()
    cp = qc_core_params(p, qp)
    ev = StructEv(length=len(seq))
    td = circ.tandem_cut(seq, cp)
    dimer = is_dimer(seq, cp)
    if td is not None or dimer:
        ev.concatemer, ev.dimer = True, dimer
        if td is not None:
            ev.period, ev.copies, ev.trimmed_length, ev.suggest_seq = td.period, td.copies, td.period, td.seq
        else:
            for o in circ.self_overlaps(seq, cp):
                if o.copies >= cp.tandem_min_copies and o.shift >= cp.dimer_min_period and o.identity >= cp.dimer_identity and not o.low_complexity:
                    ev.period, ev.copies, ev.trimmed_length, ev.suggest_seq = o.shift, o.copies, o.shift, seq[:o.shift]
                    break
    else:
        to = circ.terminal_overlap(seq, cp)
        # Core BUG A now has a banded fallback.  QC retains its historical
        # evidence label: overlaps missed by the cheap window pass are still
        # independently confirmed and reported as method=global.
        if to is not None and circ._overlap_aln_window(seq[to.shift:], seq[:to.ov], cp)[0] < cp.overlap_identity:
            to = None
        if to is not None:
            ev.overlap, ev.overlap_identity, ev.overlap_method = to.ov, to.identity, "window"
            ev.trimmed_length, ev.suggest_seq = to.shift, seq[:to.shift]
        elif qp.overlap_recheck:
            g = global_overlap(seq, cp, qp)
            if g is not None:
                ev.overlap, ev.overlap_identity, ev.overlap_method = g[1], g[2], "global"
                ev.trimmed_length, ev.suggest_seq = g[0], seq[:g[0]]
    it = circ.inverted_terminal(seq, cp)
    if it is not None:
        ev.itr = it.ov
    return ev


def _minimap2() -> str | None:
    from .refcmp import _mm
    m = _mm()
    return m if (os.path.sep in m and os.path.exists(m)) or shutil.which(m) else None


def global_overlap(seq: str, p: Params, qp: QcParams, slack: int = 30) -> tuple | None:
    """REVIEW_asmqc12 HIGH-2: core circ._overlap_aln scores identity in 100 bp windows with +-3 bp indel slack, so one 12 bp homopolymer
    indel inside a 2.8 kb end overlap drops the window identity to ~0.69 and the overlap is missed. Each self-overlap candidate the window
    identity rejected (ov >= overlap_min, < tandem_min_copies copies, not low complexity) is re-aligned globally with minimap2 asm20:
    query = seq[:ov+pad], target = seq[L-ov-pad:]. Accepted when the alignment starts at the query start (<= slack) and runs to the
    target end (<= slack), covers >= 0.9 ov, identity (matches / block) >= overlap_id, and the overlap is not one unit of a junction
    tandem. Returns (shift = trimmed length, overlap, identity) or None (also when minimap2 is unavailable)."""
    mm = _minimap2()
    if mm is None:
        return None
    L = len(seq)
    pad = qp.overlap_recheck_pad
    tried = set()
    for o in circ.self_overlaps(seq, p):
        win_ident = circ._overlap_aln_window(seq[o.shift:], seq[:o.ov], p)[0]
        if not (p.overlap_min <= o.ov and o.copies < p.tandem_min_copies and not o.low_complexity) or win_ident >= p.overlap_identity:
            continue
        n = min(o.ov + pad, L)
        if n in tried:
            continue
        tried.add(n)
        q, t0 = seq[:n], L - n
        t = seq[t0:]
        with tempfile.TemporaryDirectory(prefix="qc_ov_") as d:
            qf, tf = os.path.join(d, "q.fa"), os.path.join(d, "t.fa")
            with open(qf, "w") as f:
                f.write(">q\n" + q + "\n")
            with open(tf, "w") as f:
                f.write(">t\n" + t + "\n")
            r = subprocess.run([mm, "-cx", "asm20", "--secondary=no", tf, qf], capture_output=True, text=True)
        best = None
        for l in r.stdout.splitlines():
            x = l.split("\t")
            if len(x) < 11 or x[4] != "+":
                continue
            qs, ts, te, tl, mt, bl = int(x[2]), int(x[7]), int(x[8]), int(x[6]), int(x[9]), int(x[10])
            if qs > slack or te < tl - slack or bl <= 0:
                continue
            shift = t0 + ts - qs
            ov = L - shift
            ident = mt / bl
            if ov < p.overlap_min or bl < 0.9 * ov or ident < p.overlap_identity or not (0 < shift < L):
                continue
            if best is None or bl > best[3]:
                best = (shift, ov, round(ident, 4), bl)
        if best and not circ._junction_tandem(seq, best[1], p):
            return best[:3]
    return None
