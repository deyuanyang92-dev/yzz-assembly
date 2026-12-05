"""S6 repeat check (DESIGN 5.6 repcheck): do the reads agree with the assembled length of a copy>=2 repeat?

For each repeat (rs, re) on a circular candidate, take reads whose alignment covers the repeat plus repcheck_flank bp on both
sides; the number of read bases between the two flank anchors (from the cs string) is compared with the assembled distance.
Median difference > max(repcheck_abs, repcheck_rel * repeat length) = conflict. Status: none | unchecked | unresolved | ok | conflict.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from statistics import median
from mtasm.config import Params
from mtasm.io.paf import Paf, parse_cs


@dataclass
class RepCheck:
    status: str = "none"
    items: list = field(default_factory=list)     # per repeat: {start, end, n, median_delta, status}


def query_span(a: Paf, t1: int, t2: int):
    """Read bases consumed between target positions t1 < t2 (both inside the alignment) from the cs string, else None."""
    if t1 < a.tstart or t2 > a.tend or "cs" not in a.tags:
        return None
    tpos, qpos, q1, q2 = a.tstart, 0, None, None
    for op, arg in parse_cs(a.tags["cs"]):
        if op in (":", "="):
            n = arg if op == ":" else len(arg)
            for t, name in ((t1, "q1"), (t2, "q2")):
                if tpos <= t <= tpos + n:
                    v = qpos + (t - tpos)
                    if name == "q1" and q1 is None:
                        q1 = v
                    if name == "q2" and q2 is None:
                        q2 = v
            tpos += n
            qpos += n
        elif op == "*":
            for t, name in ((t1, "q1"), (t2, "q2")):
                if tpos <= t <= tpos + 1:
                    v = qpos + (t - tpos)
                    if name == "q1" and q1 is None:
                        q1 = v
                    if name == "q2" and q2 is None:
                        q2 = v
            tpos += 1
            qpos += 1
        elif op == "+":
            qpos += len(arg)
        elif op == "-":
            n = len(arg)
            for t, name in ((t1, "q1"), (t2, "q2")):
                if tpos <= t < tpos + n:
                    if name == "q1" and q1 is None:
                        q1 = qpos
                    if name == "q2" and q2 is None:
                        q2 = qpos
            tpos += n
        if q1 is not None and q2 is not None:
            break
    return None if q1 is None or q2 is None else q2 - q1


def repeat_check(L: int, repeats: list, pafs: list | None, p: Params) -> RepCheck:
    """L: candidate length; repeats: [(start, end)] on the candidate; pafs: alignments to ext_seq(seq, pad) or None (no reads)."""
    if not repeats:
        return RepCheck("none")
    if pafs is None:
        return RepCheck("unchecked")
    f = p.repcheck_flank
    out, worst = [], "ok"
    for rs, re_ in repeats:
        deltas, seen = [], set()
        for k in (0, 1, 2):
            lo, hi = rs - f + k * L, re_ + f + k * L
            if lo < 0:
                continue
            for a in pafs:
                if a.qname in seen or a.tstart > lo or a.tend < hi:
                    continue
                q = query_span(a, lo, hi)
                if q is not None:
                    seen.add(a.qname)
                    deltas.append(q - (hi - lo))
        it = {"start": rs, "end": re_, "n": len(deltas)}
        if len(deltas) < p.repcheck_min_reads:
            it.update(status="unresolved", median_delta=None)
            worst = "unresolved" if worst == "ok" else worst
        else:
            m = float(median(deltas))
            bad = abs(m) > max(p.repcheck_abs, p.repcheck_rel * (re_ - rs))
            it.update(status="conflict" if bad else "ok", median_delta=m)
            if bad:
                worst = "conflict"
        out.append(it)
    return RepCheck(worst, out)
