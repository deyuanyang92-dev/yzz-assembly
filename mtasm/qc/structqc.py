"""S evidence per sequence that needs no reads: untrimmed terminal overlap, concatemer / dimer, inverted terminal repeat (DESIGN_asmqc 5.2).
Reuses core.circ (terminal_overlap, tandem_cut, inverted_terminal) and core.decide.is_dimer; only the overlap thresholds are the qc ones."""
from __future__ import annotations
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
        if to is not None:
            ev.overlap, ev.overlap_identity = to.ov, to.identity
            ev.trimmed_length, ev.suggest_seq = to.shift, seq[:to.shift]
    it = circ.inverted_terminal(seq, cp)
    if it is not None:
        ev.itr = it.ov
    return ev
