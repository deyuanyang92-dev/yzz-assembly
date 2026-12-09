"""Verdict: pure functions evidence -> (status, reasons) (DESIGN_asmqc 1.3, 5.1, 5.3). No tools, no I/O; thresholds are QcParams.
Sequence classes, T / S / R reasons, ref warnings (never gating), run aggregation.
fail rule (DESIGN 5.3 "主 mt 有 >= 2 类致命问题同时成立"): fatal reasons (foreign / misassembly / incomplete) on mt_main from >= 2 different
evidence classes (T genes/taxon, S structure, R reads; CODE_CLASS). Several R reasons alone stay suspect_* (DESIGN 7.1 Asterina HiMT)."""
from __future__ import annotations
from dataclasses import dataclass, field

from ..config import Params
from ..core.decide import numt_like
from .params import QcParams

# most severe first
ORDER = ["no_output", "fail", "suspect_foreign", "suspect_misassembly", "suspect_incomplete", "unverified", "pass_with_warnings", "pass"]
RANK = {s: i for i, s in enumerate(ORDER)}
EXIT = {"pass": 0, "pass_with_warnings": 0, "unverified": 2, "suspect_incomplete": 3, "suspect_misassembly": 3, "suspect_foreign": 3,
        "fail": 4, "no_output": 4}
SEV_STATUS = {"foreign": "suspect_foreign", "misassembly": "suspect_misassembly", "incomplete": "suspect_incomplete",
              "unverified": "unverified", "warning": "pass_with_warnings", "fatal": "fail"}
FATAL = ("foreign", "misassembly", "incomplete")
# evidence class of each gating reason code (fail rule)
CODE_CLASS = {"foreign": "T", "pcg_missing": "T",
              "concatemer": "S", "overlap_untrimmed": "S",
              "zero_cov_gap": "R", "junction_conflict": "R", "circular_unsupported": "R", "indel_cluster": "R", "breakpoint": "R",
              "uncrossed_join": "R", "consensus_frameshift": "R", "linear_broken": "R"}
# 5 <= median < 10 (H1, REVIEW_asmqc34): checks that cannot be decided at this depth give an unverified reason, never a silent pass
UNCHECKED_DEPTH = ("circular_unchecked_depth", "gap_unchecked_depth", "join_unchecked_depth")


def worst(statuses) -> str:
    st = [s for s in statuses if s in RANK]
    return min(st, key=RANK.__getitem__) if st else "pass"


@dataclass
class Reason:
    code: str
    seq: str | None
    value: object
    threshold: str
    severity: str            # foreign | misassembly | incomplete | unverified | warning

    def as_dict(self) -> dict:
        return {"code": self.code, "seq": self.seq, "value": self.value, "threshold": self.threshold, "severity": self.severity}


@dataclass
class SeqEv:
    """Everything known about one candidate sequence. genes: geneqc.SeqGenes; struct: structqc.StructEv; ref: refcmp.compare dict | None."""
    label: str
    name: str
    length: int
    declared: str
    genes: object
    struct: object
    ref: dict | None = None
    depth: float | None = None          # median depth; None = no read evidence
    reads: object = None                # readqc.ReadEv (None = not mapped)
    redundant_of_main: bool = False     # set by the caller (needs an alignment against mt_main)
    main_identity: float | None = None  # identity of the alignment to the main candidate (set with redundant_of_main)
    cls: str = ""
    status: str = ""
    reasons: list = field(default_factory=list)


def main_key(e: SeqEv) -> tuple:
    """Ordering of mt candidates; the largest is mt_main (shared by classify and run._redundant_flags, REVIEW_asmqc12 LOW-1).
    Depth is not part of the key: the reads are mapped by the classes found before reading them, so mt_main must not change once depth is
    known (near-identical copies split reads at random)."""
    return (e.genes.pcg_frac, e.length)


def class_of(e: SeqEv, p: Params, qp: QcParams) -> str:
    """Pre-class without the main-relative ones: non_mt | numt_like | foreign | mt_candidate. The NUMT checks come before the foreign
    check (REVIEW_asmqc12 MED-2/4): a few scattered, low-identity hits are a NUMT-like fragment whatever lineage they vote for.
    numt_min_pcg counts first-round PCGs only (masked-round rescues cannot lift a fragment to a candidate)."""
    g = e.genes
    if g is None or not g.pcg:
        return "non_mt"
    if len(g.pcg) - len(getattr(g, "rescued", []) or []) < qp.numt_min_pcg:
        # scattered hits: poor identity = NUMT-like; also any <3-gene hit set (cannot be a main mt)
        return "numt_like"
    if g.median_pident is not None and g.median_pident < qp.numt_pident and g.pcg_frac < qp.pcg_incomplete:
        return "numt_like"
    # depth ratio is applied in classify (needs mt_main's depth); None = unknown, which never marks a NUMT under the strict rule
    if numt_like(g.gene_cov_frac, g.flank, None, p, length=e.length):
        return "numt_like"
    if g.foreign:
        return "foreign"
    return "mt_candidate"


def classify(evs: list, p: Params, qp: QcParams) -> None:
    """Sets e.cls for every SeqEv of ONE run (label). e.redundant_of_main is consulted for non-main candidates."""
    cand = []
    for e in evs:
        e.cls = class_of(e, p, qp)
        if e.cls == "mt_candidate":
            cand.append(e)
    if not cand:
        return
    main = max(cand, key=main_key)
    main.cls = "mt_main"
    mg = set(main.genes.pcg)
    for e in cand:
        if e is main:
            continue
        g = e.genes
        if e.depth is not None and main.depth and numt_like(g.gene_cov_frac, g.flank, e.depth / main.depth, p, length=e.length):
            e.cls = "numt_like"          # strict NUMT rule with the read depth ratio (DESIGN 5.1)
        elif e.redundant_of_main:
            e.cls = "redundant"
        elif not (set(e.genes.pcg) & mg):
            ok = True
            if e.depth is not None and main.depth:
                ok = qp.extra_depth_lo <= e.depth / main.depth <= qp.extra_depth_hi
            e.cls = "mt_extra" if ok else "numt_like"
        elif e.genes.pcg_frac < qp.pcg_incomplete:
            e.cls = "numt_like"          # partial, divergent copy of mt_main genes
        else:
            e.cls = "mt_conflict"        # shares PCGs with mt_main, is itself a fairly complete mt, but is not an >= 95 % copy
                                         # (REVIEW_asmqc12 MED-3: a second, different mt; was silently 'redundant')


def judge_sequence(e: SeqEv, p: Params, qp: QcParams, taxon: str | None, reads_checked: bool = False) -> None:
    """Fills e.reasons / e.status for an mt_main / mt_extra / foreign sequence (other classes are not graded)."""
    R = e.reasons
    g, s = e.genes, e.struct
    n = e.name
    if e.cls == "foreign":
        R.append(Reason("foreign", n, {"in_frac": g.in_frac, "n_genes": len(g.pcg), "best_group": g.best_group,
                                       "median_pident": g.median_pident, "contaminant": g.contaminant_gene},
                        f"in_frac<{qp.foreign_in_frac} with >={qp.vote_min_genes} genes, or PCG pident>={qp.contaminant_pident} outside taxon",
                        "foreign"))
    if e.cls in ("mt_main", "mt_extra", "foreign"):
        if s is not None:
            if s.concatemer:
                R.append(Reason("concatemer", n, {"period": s.period, "copies": round(s.copies or 0, 3), "dimer": s.dimer,
                                                  "trimmed_length": s.trimmed_length}, "tandem copies>=1.3 or dimer", "misassembly"))
            elif s.overlap:
                R.append(Reason("overlap_untrimmed", n, {"overlap": s.overlap, "identity": round(s.overlap_identity or 0, 4),
                                                         "trimmed_length": s.trimmed_length},
                                f">={qp.overlap_min}bp id>={qp.overlap_id}", "misassembly"))
    if e.cls in ("mt_main", "mt_extra"):
        # MED-5 option (a): >= pcg_missing_core expected PCGs missing, not counting the short, often-unannotated ATP8 / ND4L, is
        # incomplete even when pcg_frac >= pcg_incomplete (7/13 with COX2/COX3/ATP6/ND2/ND6 gone is not a complete mt)
        missing = list(getattr(g, "missing", []) or [])
        core = [x for x in missing if x not in qp.pcg_missing_ignore]
        val = {"pcg_frac": round(g.pcg_frac, 3), "missing": missing}
        if g.pcg_frac < qp.pcg_incomplete or len(core) >= qp.pcg_missing_core:
            R.append(Reason("pcg_missing", n, val, f"pcg_frac<{qp.pcg_incomplete} or >={qp.pcg_missing_core} PCGs missing "
                                                   f"(ignoring {','.join(qp.pcg_missing_ignore)})", "incomplete"))
        elif g.pcg_frac < qp.pcg_warn:
            R.append(Reason("genes_missing", n, val, f"pcg_frac<{qp.pcg_warn}", "warning"))
        if g.frame_warn:
            R.append(Reason("frameshift_or_stop", n, g.frame_warn, "diamond stop / frameshift (warning only without reads)", "warning"))
        if g.dup:
            R.append(Reason("duplicate_genes", n, g.dup, "same PCG twice", "warning"))
        if g.mixed:
            R.append(Reason("taxon_mixed", n, round(g.in_frac, 3), f"{qp.foreign_in_frac}<=in_frac<{qp.mixed_in_frac}", "warning"))
        if not taxon:
            R.append(Reason("taxon_unchecked", n, g.best_group, "no --taxon: best_group reported only", "warning"))
        elif g.taxon_absent_in_db:
            R.append(Reason("taxon_absent_in_db", n, taxon, "taxon not in library lineages", "warning"))
        elif g.in_frac is None:
            R.append(Reason("taxon_unchecked", n, len(g.pcg), f"<{qp.vote_min_genes} genes: no vote", "warning"))
        if e.cls == "mt_main" and not (qp.len_min <= e.length <= qp.len_max):
            R.append(Reason("length_atypical", n, e.length, f"[{qp.len_min},{qp.len_max}]", "warning"))
        if not reads_checked:
            R.append(Reason("read_qc_unchecked", n, None, "no --reads: read evidence not checked", "unverified"))
        else:
            R.extend(read_reasons(e, p, qp))
        if e.ref:
            R.extend(ref_warnings(e, qp))
    if e.cls == "mt_main":
        cl = sorted({CODE_CLASS.get(r.code, "?") for r in R if r.severity in FATAL})
        if len(cl) >= 2:
            R.append(Reason("multiple_fatal", n, {"classes": cl, "codes": [r.code for r in R if r.severity in FATAL]},
                            "fatal reasons from >=2 evidence classes (T/S/R)", "fatal"))
    sev = [r.severity for r in R]
    if e.cls in ("mt_main", "mt_extra", "foreign"):
        e.status = worst([SEV_STATUS[x] for x in sev] + ["pass"])
    else:
        e.status = "-"


def read_reasons(e: SeqEv, p: Params, qp: QcParams) -> list:
    """R reasons from e.reads (readqc.ReadEv) for a graded sequence (DESIGN 3, 5.1)."""
    r, n, out = e.reads, e.name, []
    if r is None or r.band == "none":
        dep = None if r is None else r.depth_median
        return [Reason("unchecked_low_depth", n, dep, f"median depth<{qp.qc_min_depth}: read checks skipped", "unverified")]
    med = r.depth_median
    if r.low_depth_gaps:
        out.append(Reason("gap_unchecked_depth", n, r.low_depth_gaps[:10],
                          f">={qp.zero_gap_low_min}bp with 0 reads at median<{qp.zero_gap_med}: gap or sampling dropout", "unverified"))
    if r.zero_gaps:
        out.append(Reason("zero_cov_gap", n, r.zero_gaps[:10], f">={qp.zero_gap_min}bp with 0 reads (median>={qp.zero_gap_med})", "incomplete"))
    if r.low_cov:
        out.append(Reason("low_cov_region", n, r.low_cov[:10], f"<{qp.low_cov_frac}x median over >={qp.low_cov_len}bp", "warning"))
    if r.high_cov:
        out.append(Reason("high_cov_region", n, r.high_cov[:10], f">{qp.high_cov_frac}x median over >={qp.high_cov_len}bp", "warning"))
    if r.divergence is not None and r.divergence > qp.divergence_warn:
        out.append(Reason("high_read_divergence", n, r.divergence, f"median read divergence>{qp.divergence_warn}", "warning"))
    jv = {"span": r.span_reads, "clipped": r.clipped}
    if e.declared == "circular":
        if r.clip_conflict:
            out.append(Reason("junction_conflict", n, jv, f"clipped>={p.span_min_reads} and clipped/(clipped+span)>={p.clip_conflict_frac}",
                              "misassembly"))
        elif r.span_reads < p.span_min_reads and med >= qp.junction_med:
            out.append(Reason("circular_unsupported", n, jv, f"declared circular, <{p.span_min_reads} spanning reads (median>={qp.junction_med})",
                              "incomplete"))
        elif r.span_reads < p.span_min_reads:
            out.append(Reason("circular_unchecked_depth", n, {**jv, "median": med},
                              f"declared circular, <{p.span_min_reads} spanning reads at median<{qp.junction_med}", "unverified"))
    else:
        t = r.topology_reads
        lin = dict(r.linear or {})
        if t == "circular":
            if e.declared == "linear":
                out.append(Reason("circular_by_reads", n, jv, f"declared linear, >={p.span_min_reads} reads run through its ends", "warning"))
        elif t == "linear_molecule":
            itr = getattr(e.struct, "itr", None) if e.struct is not None else None
            if itr:
                out.append(Reason("linear_topology", n, {"itr": itr, **jv}, "read ends pile up at both ends, inverted terminal repeat", "warning"))
            else:
                out.append(Reason("linear_no_itr", n, jv, "read ends pile up at both ends, no inverted terminal repeat", "warning"))
        elif t == "linear_broken":
            out.append(Reason("linear_broken", n, {k: lin.get(k) for k in ("left", "right", "broken_ends")},
                              f"reads run >={qp.linear_overhang}bp past an end: >=max({qp.linear_cross},{qp.linear_cross_frac}x reads there)",
                              "incomplete"))
        else:
            code = "linear_end_unresolved" if e.declared == "linear" else "topology_unresolved"
            out.append(Reason(code, n, {k: lin.get(k) for k in ("left", "right")},
                              "neither spanning reads nor end pile-ups at both ends", "unverified"))
    for c in r.indel_clusters:
        if c["call"] == "misassembly":
            out.append(Reason("indel_cluster", n, {**c, "corrected_length": r.corrected_length},
                              f">={qp.indel_min}bp indel, support>=max({qp.indel_support},frac x cover), cover>={qp.indel_cover}", "misassembly"))
        else:
            out.append(Reason("repeat_length_variable", n, c, "tandem-repeat indel with reference-allele reads too", "warning"))
    for b in r.breakpoints:
        out.append(Reason("breakpoint", n, b, f"clips>={qp.bp_clip}bp, support>=max({qp.bp_support},frac x cover)", "misassembly"))
    for u in r.uncrossed:
        if med >= qp.junction_med:
            out.append(Reason("uncrossed_join", n, u, f"no read crosses pos +-{qp.cross_flank}bp (depth>0, median>={qp.junction_med})", "misassembly"))
        else:
            out.append(Reason("join_unchecked_depth", n, u, f"no read crosses pos +-{qp.cross_flank}bp, read ends pile up on both sides, "
                              f"median<{qp.junction_med}", "unverified"))
    if r.frame_edits:
        out.append(Reason("consensus_frameshift", n, r.frame_edits[:10], "read consensus changes the frame inside a PCG", "misassembly"))
    if r.edit_density > qp.edit_density:
        out.append(Reason("consensus_errors", n, {"edits": r.edits, "per_kb": r.edit_density}, f">{qp.edit_density} consensus edits per kb",
                          "warning"))
    return out


def ref_warnings(e: SeqEv, qp: QcParams, same=0.98, order_only=0.85) -> list:
    """F evidence: warnings only, never a status above pass_with_warnings (DESIGN 4.6)."""
    r, out = e.ref, []
    ident = r.get("nt_identity", 0.0)
    if ident >= same:
        if abs(r["len_delta"]) > max(50, 0.005 * e.length):
            out.append(Reason("length_vs_ref", e.name, r["len_delta"], "|delta|>max(50bp,0.5%)", "warning"))
        if r.get("max_unaligned", 0) >= 500:
            out.append(Reason("ref_unaligned_block", e.name, r["max_unaligned"], ">=500bp", "warning"))
    elif ident >= order_only and r.get("order_differs"):
        out.append(Reason("gene_order_differs", e.name, True, "same_order false", "warning"))
    return out


def judge_run(evs: list, p: Params, qp: QcParams, taxon: str | None, reads_checked: bool = False) -> dict:
    """evs: SeqEv of one run (classified here). Returns {status, reasons, recommended, classes, extra}."""
    total = sum(e.length for e in evs)
    if not evs or total < qp.min_total_bp:
        return {"status": "no_output", "reasons": [Reason("no_output", None, total, f"no sequence or total<{qp.min_total_bp}bp", "fatal")],
                "recommended": [], "classes": {}, "extra": {}, "summary": {}}
    classify(evs, p, qp)
    for e in evs:
        e.reasons = []
        judge_sequence(e, p, qp, taxon, reads_checked)
    graded = [e for e in evs if e.cls in ("mt_main", "mt_extra")]
    reasons: list = []
    mains = [e for e in evs if e.cls == "mt_main"]
    if not mains:
        foreign = [e for e in evs if e.cls == "foreign"]
        status = "suspect_foreign" if foreign else "fail"
        if not foreign:
            reasons.append(Reason("no_mt_sequence", None, {e.name: e.cls for e in evs}, "no sequence with >=3 PCG hits", "fatal"))
        for e in foreign:
            reasons.extend(e.reasons)
        return {"status": status, "reasons": reasons, "recommended": [], "classes": {e.name: e.cls for e in evs}, "extra": {}, "summary": {}}
    status = worst([e.status for e in graded])
    for e in graded:
        reasons.extend(e.reasons)
    m = mains[0]
    others = [e for e in evs if e.cls in ("redundant", "numt_like", "non_mt")]
    foreign = [e for e in evs if e.cls == "foreign"]
    conflict = [e for e in evs if e.cls == "mt_conflict"]
    extra = {}
    if conflict:
        reasons.append(Reason("conflicting_mt_candidate", None,
                              [{"seq": e.name, "pcg": len(e.genes.pcg), "identity_to_main": e.main_identity, "best_group": e.genes.best_group,
                                "in_frac": e.genes.in_frac} for e in conflict],
                              f"shares PCGs with {mains[0].name} but is not a >={qp.redundant_id} copy", "warning"))
    if others:
        bp = sum(e.length for e in others)
        extra = {"n": len(others), "bp": bp, "classes": {e.name: e.cls for e in others}}
        reasons.append(Reason("extra_sequences", None, extra, "redundant / numt_like / non_mt sequences present", "warning"))
        if bp > qp.extra_dominant * mains[0].length:
            reasons.append(Reason("extra_sequences_dominant", None, bp, f">{qp.extra_dominant}x mt_main length", "warning"))
    if foreign:
        reasons.append(Reason("foreign_sequences", None, [e.name for e in foreign], "mt_main present but other sequences are foreign", "warning"))
    if (others or foreign or conflict) and RANK[status] > RANK["pass_with_warnings"]:
        status = "pass_with_warnings"
    summary = {"main": m.name, "main_length": m.length, "main_status": m.status, "main_depth": m.depth,
               "corrected_length": getattr(m.reads, "corrected_length", None),
               "n_seq": len(evs), "n_by_class": {c: sum(1 for e in evs if e.cls == c) for c in sorted({e.cls for e in evs})}}
    return {"status": status, "reasons": reasons, "recommended": [e.name for e in graded],
            "classes": {e.name: e.cls for e in evs}, "extra": extra, "summary": summary}
