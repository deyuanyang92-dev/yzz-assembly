"""S7 circularity verdict per replicon and overall status (DESIGN 5.9 / 7; shared by function A and B).
Gene count is never a gate (no-gene-gate): gene_completeness is evidence only. A replicon is 'circle' iff
  circ.circular == yes, repcheck in {ok, none, unchecked}, no E2 conflict, and it is not a tandem dimer (>= dimer_min_period self-repeat
  at >= dimer_identity) unless repcheck == ok.
Otherwise partial with reason: repeat_conflict | low_depth | circ_unverified | circ_hint | annotated_only.
Length outside [screen_min, screen_max] is a warning only.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from mtasm.config import Params
from mtasm.core import circ
from mtasm.core.paths import RepliconSet

TERMINAL = ("foreign_only", "numt_only", "not_found", "resource_limit", "error")
KIND = {"complete": "circles", "complete_with_partial": "circles+genes", "partial": "genes"}


@dataclass
class Decision:
    status: str = "not_found"
    kind: str = "none"
    mt_circles: list = field(default_factory=list)     # Replicon (verdict circle)
    mt_partial: list = field(default_factory=list)     # Replicon (partial rings + linears)
    excluded: list = field(default_factory=list)       # Replicon (unassigned_circle ...)
    reasons: list = field(default_factory=list)        # sorted unique reasons of mt_partial
    length_warnings: dict = field(default_factory=dict)   # id -> 'short' | 'long'
    n_unresolved: int = 0
    exit_code: int = 0

    def summary(self) -> dict:
        return {"status": self.status, "kind": self.kind, "circles": [r.id for r in self.mt_circles],
                "partial": [(r.id, r.reason) for r in self.mt_partial], "excluded": [r.id for r in self.excluded],
                "reasons": self.reasons, "length_warnings": self.length_warnings, "n_unresolved": self.n_unresolved}


def is_dimer(seq: str, p: Params) -> bool:
    """Tandem self-repeat of period >= dimer_min_period at identity >= dimer_identity (a ring that is two copies of the real one)."""
    for o in circ.self_overlaps(seq, p):
        if o.copies >= p.tandem_min_copies and o.shift >= p.dimer_min_period and o.identity >= p.dimer_identity \
                and not o.low_complexity:
            return True
    return False


def verdict_of(r, p: Params, has_reads: bool = True) -> None:
    """Set r.verdict / r.reason / r.gene_completeness untouched (never gates)."""
    if r.role == "unassigned_circle":
        r.verdict, r.reason = "excluded", "unassigned_circle"
        return
    ev = r.circ
    seq = r.best.seq if r.best is not None else ""
    dimer = bool(seq) and ev.circular == "yes" and r.repcheck != "ok" and is_dimer(seq, p)
    if ev.circular == "yes" and r.repcheck in ("ok", "none", "unchecked") and not ev.conflict and not dimer:
        r.verdict, r.reason = "circle", ""
        return
    r.verdict = "partial"
    if r.repcheck in ("conflict", "unresolved") or dimer or (ev.conflict and ev.circular == "yes"):
        r.reason = "repeat_conflict"
    elif has_reads and r.depth < p.min_depth and ev.circular in ("unverified", "hint", "no", ""):
        r.reason = "low_depth"              # priority over circ_unverified / circ_hint (REVIEW_A6A7 MED 4)
    elif ev.circular == "annotated":
        r.reason = "annotated_only"
    elif ev.circular == "hint":
        r.reason = "circ_hint"
    else:
        r.reason = "circ_unverified"


def decide(rs: RepliconSet, p: Params | None = None, has_reads: bool = True, terminal: str | None = None) -> Decision:
    """rs: S6 RepliconSet. terminal: caller-detected clean terminal state used only when no mt sequence is output
    (foreign_only | numt_only | not_found | resource_limit | error)."""
    p = p or Params()
    d = Decision(n_unresolved=len(rs.unresolved))
    for r in rs.replicons:
        verdict_of(r, p, has_reads)
        (d.mt_circles if r.verdict == "circle" else d.mt_partial).append(r)
    for r in rs.linears:                               # linear / broken fragments are always partial
        r.verdict = "partial"
        if r.reason not in ("linear_molecule", "broken", "linear_or_broken", "annotated_only", "low_depth", "repeat_conflict", "circ_unverified"):
            r.reason = "linear_or_broken"
        d.mt_partial.append(r)
    for r in rs.unassigned:
        r.verdict, r.reason = "excluded", "unassigned_circle"
        d.excluded.append(r)
    d.excluded.extend(rs.redundant)                  # S9 F: contained in an mt ring; listed, never partial
    for r in d.mt_circles + d.mt_partial:
        L = r.best.length if r.best is not None else 0
        if L and L < p.screen_min:
            d.length_warnings[r.id] = "short"
        elif L > p.screen_max:
            d.length_warnings[r.id] = "long"
    d.reasons = sorted({r.reason for r in d.mt_partial})
    if d.mt_circles and not d.mt_partial:
        d.status, d.kind = "complete", "circles"
    elif d.mt_circles:
        d.status, d.kind = "complete_with_partial", "circles+genes"
    elif d.mt_partial:
        d.status, d.kind = "partial", "genes"
    else:
        t = terminal if terminal in TERMINAL else "not_found"
        d.status, d.kind = t, "none"
        d.exit_code = 3 if t == "error" else 0
    return d
