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
from mtasm.core import circ, foreign
from mtasm.core.paths import RepliconSet
from mtasm.model import BRIDGE_REASONS   # low-complexity repeat (desert) not closed: repeat_unspanned | repeat_masked_broken

TINY_CIRCLE_MIN = 100      # A4 (T16a): unassigned gene-less rings shorter than this are assembly specks, dropped
TERMINAL = ("foreign_only", "numt_only", "not_found", "resource_limit", "error")
# partial3 A: thread failure reasons an unresolved_part may carry (walks.resolve_walks, sdbg/thread.thread_sdbg) when
# Params.unres_reason_passthrough is on; kept as they are instead of being folded into linear_or_broken.
THREAD_REASONS = ("no_unique_start", "dead_end", "no_pair", "walk_cap", "hairpin", "multi_cycle", "unspellable")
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
    dropped_tiny: int = 0                              # A4: unassigned gene-less rings shorter than TINY_CIRCLE_MIN, dropped from export / status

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


NUMT_DEPTH_FRAC = 0.5      # R6: a linear partial at >= this x the deepest circle's depth looks like mt, never a NUMT


def _covered(hits) -> int:
    iv = sorted((min(h.start, h.end), max(h.start, h.end)) for h in hits)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if cs is None or s > ce:
            if cs is not None:
                tot += ce - cs
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + (ce - cs if cs is not None else 0)


def numt_partial(r, circles: list, p: Params) -> bool:
    """R6: a linear partial next to complete circle(s) is a NUMT candidate (nuclear contig carrying an mt insert) when
      - at least one circle exists (without one, a linear piece may be the only / a real linear mt: never touched),
      - every gene it carries is also on a circle (a gene the circles lack may be a real extra mt piece),
      - its depth is known and < NUMT_DEPTH_FRAC x the deepest circle (an mt-derived piece shares the circle's copy number;
        unknown depth (0, no reads / no GFA depth) never vetoes nor supports),
      - and its genes are sparse (gene-covered fraction < numt_gene_frac) or it has a long gene-free flank (>= numt_flank on
        either side; DESIGN v1 §5.4 numt_flag asks both flanks + length > max_mt_len for contigs without a circle).
    Real multi-ring mt are circles (never linears) and are not affected.
    R7 H2 (numt_rule="strict", default): sparse genes AND a long flank (or > max_mt_len), depth known on both sides, and never
    over a linear_molecule diagnosis; the R6 OR-rule with unknown depth is numt_rule="r6"."""
    c = r.best
    if not circles or c is None or not c.genes or not c.length:
        return False
    on_circ = {h.gene.upper() for x in circles if x.best is not None for h in (x.best.genes or ())}
    if {h.gene.upper() for h in c.genes} - on_circ:
        return False
    dmax = max((x.depth for x in circles), default=0.0)
    lo = min(min(h.start, h.end) for h in c.genes)
    hi = max(max(h.start, h.end) for h in c.genes)
    known = r.depth > 0 and dmax > 0
    if getattr(p, "numt_rule", "strict") != "r6" and getattr(r, "reason", "") == "linear_molecule":
        return False                                    # strict: never over a linear_molecule diagnosis
    return numt_like(_covered(c.genes) / c.length, max(lo, c.length - hi), r.depth / dmax if known else None, p, length=c.length)


def numt_like(gene_frac: float, flank: int, depth_ratio: float | None, p: Params | None = None, length: int = 0) -> bool:
    """Pure NUMT rule shared by numt_partial (R6 / R7 H2) and mtasm qc (DESIGN_asmqc 5.1).
    gene_frac: gene-covered fraction of the sequence; flank: longest gene-free flank (bp); depth_ratio: depth / deepest circle's depth,
    None = unknown (no reads / no GFA depth); length: sequence length (strict rule only: longer than max_mt_len counts as nuclear context).
    numt_rule == "r6": depth_ratio >= NUMT_DEPTH_FRAC vetoes (unknown never vetoes); then sparse OR long flank.
    numt_rule == "strict" (default): depth_ratio known and < NUMT_DEPTH_FRAC, AND sparse (gene_frac < numt_gene_frac), AND (flank >= numt_flank
    or length > max_mt_len)."""
    p = p or Params()
    sparse = gene_frac < p.numt_gene_frac
    long_flank = flank >= p.numt_flank
    if getattr(p, "numt_rule", "strict") == "r6":
        if depth_ratio is not None and depth_ratio >= NUMT_DEPTH_FRAC:
            return False
        return sparse or long_flank
    if not (depth_ratio is not None and depth_ratio < NUMT_DEPTH_FRAC):
        return False
    return sparse and (long_flank or length > p.max_mt_len)


def decide(rs: RepliconSet, p: Params | None = None, has_reads: bool = True, terminal: str | None = None,
           foreign_probe=None) -> Decision:
    """rs: S6 RepliconSet. terminal: caller-detected clean terminal state used only when no mt sequence is output
    (foreign_only | numt_only | not_found | resource_limit | error).
    foreign_probe: core.foreign.ForeignProbe (or a stand-in with evidence() / contained()); with it and Params.foreign_extra the
    R1-B rules run after the NUMT rule (foreign_mt exclusion + relaxed redundancy). None = pre-R1-B behaviour."""
    p = p or Params()
    d = Decision(n_unresolved=len(rs.unresolved))
    for r in rs.replicons:
        verdict_of(r, p, has_reads)
        (d.mt_circles if r.verdict == "circle" else d.mt_partial).append(r)
    for r in rs.linears:                               # linear / broken fragments are always partial
        if r.s6_reason is None:                        # Phase 1 #3: decide from the S6 evidence, not from a previous decision
            r.s6_reason, r.s6_role = r.reason, r.role
        r.reason, r.role = r.s6_reason, r.s6_role
        if numt_partial(r, d.mt_circles, p):          # R6: unless a NUMT candidate next to complete circle(s)
            r.role, r.verdict, r.reason = "numt", "excluded", "numt_candidate"
            d.excluded.append(r)
            continue
        r.verdict = "partial"
        if r.reason not in ("linear_molecule", "broken", "linear_or_broken", "annotated_only", "low_depth", "repeat_conflict", "circ_unverified") \
                and r.reason not in THREAD_REASONS and r.reason not in BRIDGE_REASONS:
            r.reason = "linear_or_broken"
        if r.reason == "linear_molecule":              # PLAN 10.2 d / T15a: an end-to-end resolved linear molecule counts as complete (topology stays separate)
            r.verdict = "linear_molecule"
        d.mt_partial.append(r)                         # (mt_partial keeps every non-circle mt record for export; status counts verdict == "partial" only)
    for r in rs.unassigned:
        if r.best is not None and r.best.length < TINY_CIRCLE_MIN:      # A4 (T16a): a <100 bp "ring" is an assembly speck, not a replicon
            d.dropped_tiny += 1
            continue
        r.verdict, r.reason = "excluded", "unassigned_circle"
        d.excluded.append(r)
    d.excluded.extend(rs.redundant)                  # S9 F: contained in an mt ring; listed, never partial
    if foreign_probe is not None and p.foreign_extra:
        foreign.apply(d, p, foreign_probe, has_reads)             # R1-B (PLAN_beat_himt 7.3): after numt_partial
    for r in d.mt_circles + d.mt_partial:
        L = r.best.length if r.best is not None else 0
        if L and L < p.screen_min:
            d.length_warnings[r.id] = "short"
        elif L > p.screen_max:
            d.length_warnings[r.id] = "long"
    broken = [r for r in d.mt_partial if r.verdict != "linear_molecule"]      # verdict partial: ring / linear pieces not resolved end to end
    n_main = len(d.mt_circles) + (len(d.mt_partial) - len(broken))            # circles + linear_molecule (T15a)
    d.reasons = sorted({r.reason for r in broken})
    if n_main and not broken:
        d.status = "complete"
        d.kind = "circles" if not len(d.mt_partial) else "linear" if not d.mt_circles else "circles+linear"     # T15a: report the real topology
    elif n_main:
        d.status, d.kind = "complete_with_partial", "circles+genes"
    elif d.mt_partial:
        d.status, d.kind = "partial", "genes"
    else:
        t = terminal if terminal in TERMINAL else "not_found"
        d.status, d.kind = t, "none"
        d.exit_code = 3 if t == "error" else 0
    return d
