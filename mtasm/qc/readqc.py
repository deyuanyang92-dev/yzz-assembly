"""R evidence of mtasm qc (DESIGN_asmqc 3): reads -> depth, junction, indel clusters, breakpoints, consensus, linear ends.

Sampling (sample_levels): one fixed-seed hash sample of at most qc_max_bases (reads.sample, salt "qc"), split in one pass into nested
levels of qc_start_bases * qc_escalate^k bases (own salt, see sample.hash_key); the caller maps level after level and stops when every
mt_main reaches qc_target_depth.
Mapping (map_bucket): minimap2 -c --cs --secondary=no, supplementary alignments kept, against ext_seq(seq, pad) for EVERY sequence (circle
or not). Positions are folded mod L: on a linear sequence a read running past an end shows as an overhang (or as junction-spanning
read when the sequence really is a circle), on a circle the junction is read like any other position.
analyze() is pure (no tools): Paf lists in, ReadEv out; the verdict turns ReadEv into reasons (verdict.read_reasons)."""
from __future__ import annotations
import os
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import tools
from ..config import Params
from ..core import circ, polish
from ..io.fastx import read_fastx
from ..io.paf import Paf, parse_cs, read_paf
from ..reads import sample as rsample
from .params import QcParams

SALT = "qc"                 # hash domain of the qc sample (independent of the assembler's own sample)
LEVEL_SALT = "qc_level"     # nested levels inside the qc sample


# ------------------------------------------------------------------------------------------------ sampling
def level_bases(total: float, qp: QcParams) -> list:
    """Cumulative bases of each level: start, start*esc, ... up to min(qc_max_bases, total)."""
    cap = min(qp.qc_max_bases, total) if total > 0 else qp.qc_max_bases
    out, b = [], float(qp.qc_start_bases)
    while b < cap:
        out.append(b)
        b *= qp.qc_escalate
    out.append(cap)
    return out


def sample_levels(paths, workdir, p: Params, qp: QcParams) -> dict:
    """Writes workdir/bucket<k>.fa (reads of level k not in level k-1). Returns meta {est_bases, sample_bases, levels (cumulative bases),
    fracs, buckets, bucket_reads, bucket_bases, pad_len (p99 read length), sampled, source}."""
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    info = rsample.sample(list(paths), wd, p, max_bases=int(qp.qc_max_bases), salt=SALT)
    src = info["path"]
    total = info.get("bases") or info["est_bases"]
    lv = level_bases(total, qp)
    fr = [min(1.0, b / total) if total else 1.0 for b in lv]
    fr[-1] = 1.0
    buckets = [wd / f"bucket{k}.fa" for k in range(len(lv))]
    tmp = [b.with_name(b.name + ".tmp") for b in buckets]
    fhs = [open(t, "w") for t in tmp]
    nr, nb, lens = [0] * len(lv), [0] * len(lv), []
    try:
        for r in read_fastx(src):
            u = rsample.u_of(r.name, p.seed, LEVEL_SALT)
            k = next(i for i, f in enumerate(fr) if u < f or i == len(fr) - 1)
            fhs[k].write(f">{r.name}\n{r.seq}\n")
            nr[k] += 1
            nb[k] += len(r.seq)
            lens.append(len(r.seq))
    finally:
        for fh in fhs:
            fh.close()
    for t, b in zip(tmp, buckets):
        os.replace(t, b)
    if info.get("sampled") or str(Path(src).resolve()) not in {str(Path(x).resolve()) for x in paths}:
        try:
            os.unlink(src)                       # the qc sample is only needed as buckets
        except OSError:
            pass
    pad = int(np.percentile(lens, 99)) if lens else 0
    return {"est_bases": info["est_bases"], "sample_bases": int(sum(nb)), "sampled": bool(info.get("sampled")), "levels": lv,
            "fracs": fr, "buckets": [str(b) for b in buckets], "bucket_reads": nr, "bucket_bases": nb, "pad_len": pad,
            "seed": p.seed, "salt": SALT}


def map_bucket(refs: dict, bucket: str, out_paf, p: Params, threads: int, workdir) -> None:
    """minimap2 -c --cs --secondary=no (supplementary kept) of one bucket against refs (name -> sequence, already extended)."""
    out_paf = Path(out_paf)
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    ref = wd / (out_paf.stem + ".ref.fa")
    with open(ref, "w") as fh:
        for k, s in refs.items():
            fh.write(f">{k}\n{s}\n")
    tmp = out_paf.with_name(out_paf.name + ".tmp")
    with open(tmp, "wb") as fh:
        tools.run(["minimap2", "-x", p.map_preset, "-c", "--cs", "--secondary=no", "-t", threads, ref, bucket],
                  log=wd / (out_paf.stem + ".log"), stdout=fh)
    os.replace(tmp, out_paf)
    ref.unlink(missing_ok=True)


def load_pafs(paths, names) -> dict:
    out = {n: [] for n in names}
    for f in paths:
        for a in read_paf(f):
            if a.tname in out:
                out[a.tname].append(a)
    return out


# ------------------------------------------------------------------------------------------------ evidence
@dataclass
class ReadEv:
    topology_declared: str = "unknown"
    n_aln: int = 0                  # alignments kept (>= min_aln_len, >= min_read_id)
    n_reads: int = 0
    divergent: int = 0              # alignments >= min_aln_len below min_read_id (counted only)
    band: str = "none"              # none (< qc_min_depth) | low (< qc_target_depth) | normal
    depth_median: float = 0.0
    depth_min: int = 0
    depth_mean: float = 0.0
    divergence: float | None = None
    zero_gaps: list = field(default_factory=list)      # [start, end) 0-based, folded
    low_cov: list = field(default_factory=list)
    high_cov: list = field(default_factory=list)
    span_reads: int = 0
    clipped: int = 0
    clip_conflict: bool = False
    topology_reads: str = ""        # circular | linear_molecule | linear_broken | unresolved (read verdict on the ends / junction)
    linear: dict | None = None      # per-end counts
    indel_clusters: list = field(default_factory=list)
    breakpoints: list = field(default_factory=list)
    uncrossed: list = field(default_factory=list)      # internal joins no read crosses (alignment ends pile up on both sides; clips not checked)
    low_depth_gaps: list = field(default_factory=list)  # qc_min_depth <= median < zero_gap_med: zero-coverage runs >= zero_gap_low_min
    skipped_checks: list = field(default_factory=list)  # read checks not done (or weakened) at this depth (DESIGN 3.3 / 3.8)
    edits: int = 0                  # consensus edit events (a deletion run = 1)
    edit_density: float = 0.0       # per kb
    frame_edits: list = field(default_factory=list)
    corrected_length: int | None = None

    def as_dict(self) -> dict:
        return dict(self.__dict__)


def _runs(mask: np.ndarray, circular: bool) -> list:
    """[start, end) runs of True in mask; on a circle a run through position 0 is one run (start > end means it wraps)."""
    L = len(mask)
    if L == 0 or not mask.any():
        return []
    if mask.all():
        return [[0, L]]
    d = np.diff(np.concatenate(([0], mask.astype(np.int8), [0])))
    st, en = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    runs = [[int(s), int(e)] for s, e in zip(st, en)]
    if circular and len(runs) > 1 and runs[0][0] == 0 and runs[-1][1] == L:
        last = runs.pop()
        runs[0] = [last[0], runs[0][1]]
    return runs


def _rlen(r, L) -> int:
    return r[1] - r[0] if r[1] > r[0] else L - r[0] + r[1]


def _kmers(s: str, k: int) -> set:
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def _tandem(seq: str, pos: int, kind: str, ins: str, n: int, circular: bool, qp: QcParams) -> bool:
    """Is the inserted / deleted sequence a copy of its flanks (tandem repeat unit)? k-mer containment >= tandem_contain."""
    L = len(seq)
    ext = seq + seq if circular else seq
    w = n + 50
    if kind == "del":
        unit = ext[pos:pos + n] if circular else seq[pos:pos + n]
        lo, hi = pos - w, pos + n + w
        left = ext[(lo % L):(lo % L) + w] if circular else seq[max(0, lo):pos]
        right = ext[(pos + n) % L:((pos + n) % L) + w] if circular else seq[pos + n:hi]
        ctx = left + "N" + right
    else:
        unit = ins
        lo = pos - w
        left = ext[(lo % L):(lo % L) + w] if circular else seq[max(0, lo):pos]
        right = ext[pos % L:(pos % L) + w] if circular else seq[pos:pos + w]
        ctx = left + "N" + right
    k = max(5, min(15, len(unit) // 2))
    ku = _kmers(unit, k)
    if not ku:
        return False
    return len(ku & _kmers(ctx, k)) / len(ku) >= qp.tandem_contain


def _fold(a: Paf, L: int) -> tuple:
    k = a.tstart // L
    return a.tstart - k * L, a.tend - k * L


def _indel_clusters(seq, pafs, cov, frac, circular, qp: QcParams) -> list:
    L = len(seq)
    ev = []                                   # (kind, pos, len, seq, read)
    for a in pafs:
        cs = a.tags.get("cs")
        if not cs:
            continue
        t = a.tstart
        for op, arg in parse_cs(cs):
            if op == ":":
                t += arg
            elif op == "=":
                t += len(arg)
            elif op == "*":
                t += 1
            elif op == "-":
                if len(arg) >= qp.indel_min:
                    ev.append(("del", t % L, len(arg), arg, a.qname))
                t += len(arg)
            elif op == "+":
                if len(arg) >= qp.indel_min:
                    ev.append(("ins", t % L, len(arg), arg, a.qname))
    out = []
    ev.sort(key=lambda x: x[1])
    groups, cur = [], []
    for e in ev:                              # position groups (any kind / length): the non-reference reads at a site
        if cur and e[1] - cur[-1][1] > qp.indel_merge:
            groups.append(cur)
            cur = []
        cur.append(e)
    if cur:
        groups.append(cur)
    for grp in groups:
        site_reads = {e[4] for e in grp}
        for kind in ("ins", "del"):
            es = sorted((e for e in grp if e[0] == kind), key=lambda x: x[2])
            subs, s = [], []
            for e in es:                      # length sub-clusters within +-indel_len_tol of the first length
                if s and e[2] > s[0][2] * (1 + qp.indel_len_tol):
                    subs.append(s)
                    s = []
                s.append(e)
            if s:
                subs.append(s)
            for s in subs:
                reads = {e[4] for e in s}
                pos = sorted(e[1] for e in s)[len(s) // 2]
                n = sorted(e[2] for e in s)[len(s) // 2]
                cover = int(cov[pos]) if kind == "del" else int(min(cov[pos], cov[(pos - 1) % L]))
                cover = max(cover, len(reads))
                support = len(reads)
                if cover < qp.indel_cover or support < max(qp.indel_support, frac * cover):
                    continue
                rep = next(e[3] for e in s if e[2] == n)
                tandem = _tandem(seq, pos, kind, rep, n, circular, qp)
                ref_reads = max(0, cover - len(site_reads))
                variable = tandem and ref_reads >= max(qp.indel_support, qp.repeat_ref_frac * cover)
                out.append({"pos": pos + 1, "kind": kind, "len": n, "support": support, "cover": cover, "ref_reads": ref_reads,
                            "tandem": tandem, "call": "repeat_length_variable" if variable else "misassembly"})
    return out


def _breakpoints(pafs, L, ext_len, cov, frac, linear, p: Params, qp: QcParams) -> list:
    w = p.clip_window
    excl = max(w, p.end_zone) if linear else w
    clips = {"L": [], "R": []}
    for a in pafs:
        ts, te = _fold(a, L)
        lo, ro = circ.left_overhang(a), circ.right_overhang(a)
        if lo >= qp.bp_clip and a.tstart > w:
            clips["L"].append((ts, a.qname))
        if ro >= qp.bp_clip and a.tend < ext_len - w:
            clips["R"].append((te if te <= L else te - L, a.qname))
    out = []
    for side, lst in clips.items():
        lst = [(x % L, q) for x, q in lst if excl <= x % L <= L - excl]
        lst.sort()
        grp = []
        for x in lst + [(None, None)]:
            if grp and (x[0] is None or x[0] - grp[-1][0] > qp.bp_merge):
                reads = {q for _, q in grp}
                pos = grp[len(grp) // 2][0]
                cover = max(int(cov[min(pos, L - 1)]), len(reads))
                if len(reads) >= max(qp.bp_support, frac * cover):
                    out.append({"pos": pos + 1, "side": side, "support": len(reads), "cover": cover})
                grp = []
            if x[0] is not None:
                grp.append(x)
    return out


def _consensus(seq, edits, hits, pcg_names, group: int = 30) -> tuple:
    """(events, frame_edits): a run of adjacent single-base deletions is one event; indel events inside one PCG hit within `group` bp of
    each other form one group (compensating edits such as +1 +1 +1 restore the frame), and a group whose net length % 3 != 0 is a
    frame_edit."""
    dels = sorted(e.pos for e in edits if e.kind == "del")
    runs, cur = [], []
    for x in dels:
        if cur and x != cur[-1] + 1:
            runs.append(cur)
            cur = []
        cur.append(x)
    if cur:
        runs.append(cur)
    indels = [(r[0], -len(r)) for r in runs] + [(e.pos, len(e.payload)) for e in edits if e.kind == "ins"]
    n_ev = sum(1 for e in edits if e.kind == "sub") + len(indels)
    spans = [(h.qstart - 1, h.qend, h.gene) for h in hits if h.gene in pcg_names]
    groups = []                     # [gene, first pos, last pos, net delta]
    for pos, d in sorted(indels):
        g = next((gn for s, e, gn in spans if s <= pos < e), None)
        if not g:
            continue
        last = next((x for x in reversed(groups) if x[0] == g), None)
        if last is not None and pos - last[2] <= group:
            last[2], last[3] = pos, last[3] + d
        else:
            groups.append([g, pos, pos, d])
    fe = [{"pos": s + 1, "delta": d, "gene": g} for g, s, _e, d in groups if d % 3 != 0]
    return n_ev, fe


def _uncrossed(pafs, L, cov, spanned, breakpoints, p: Params, qp: QcParams) -> list:
    """Internal positions that no read crosses by >= cross_flank on both sides while depth > 0 there: two pieces joined that no read
    connects (e.g. the two telomeres of a linear molecule joined into a circle, or a chimera whose reads end rather than clip).
    Reported only when read ends pile up on both sides of the point (alignment ends / starts within +-linear_pile_win, each side
    >= max(linear_pile_min, end_pileup_frac x median)), i.e. two molecule ends; a random low-depth dip has scattered read ends.
    Positions within cross_flank of a zero-coverage base (zero_cov_gap), of a reported breakpoint, or of the sequence ends when the
    junction is not spanned are left out."""
    f = qp.cross_flank
    if L <= 4 * f:
        return []
    d = np.zeros(L + 1, np.int64)
    for a in pafs:
        s, n = a.tstart + f, (a.tend - f) - (a.tstart + f)
        if n <= 0:
            continue
        if n >= L:
            d[0] += 1
            d[L] -= 1
            continue
        s %= L
        e = s + n
        d[s] += 1
        if e <= L:
            d[e] -= 1
        else:
            d[L] -= 1
            d[0] += 1
            d[e - L] -= 1
    cross = np.cumsum(d[:L])
    near = np.convolve((cov == 0).astype(np.int64), np.ones(2 * f + 1, np.int64), "same") > 0
    mask = (cross == 0) & ~near
    if not spanned:
        mask[:f + p.end_zone] = False
        mask[L - f - p.end_zone:] = False
    runs = _runs(mask, spanned)
    if not runs:
        return []

    def dist(a, b):
        x = abs(a - b) % L
        return min(x, L - x)

    med = float(np.median(cov))
    thr = max(qp.linear_pile_min, p.end_pileup_frac * med)
    win = qp.linear_pile_win
    out = []
    for r in runs:
        mid = (r[0] + _rlen(r, L) // 2) % L
        if any(dist(b["pos"] - 1, mid) <= f + qp.bp_merge for b in breakpoints):
            continue
        ends = sum(1 for a in pafs if dist(a.tend, mid) <= win)
        starts = sum(1 for a in pafs if dist(a.tstart, mid) <= win)
        if ends < thr or starts < thr:
            continue
        seg = cov[r[0]:r[1]] if r[1] > r[0] else np.concatenate((cov[r[0]:], cov[:r[1]]))
        out.append({"pos": int(mid) + 1, "start": r[0], "end": r[1], "depth": int(seg.min()), "ends": ends, "starts": starts})
    return out


def _linear_ends(pafs, L, med, p: Params, qp: QcParams) -> dict:
    """Per end: reads there, overhang reads (run >= linear_overhang past the end; a read through the end into the wrap copy counts at both
    ends), pile-up reads (implied read end within +-linear_pile_win of the sequence end)."""
    side = {"left": {"n": 0, "over": 0, "pile": 0}, "right": {"n": 0, "over": 0, "pile": 0}}
    z, win = p.end_zone, qp.linear_pile_win
    for a in pafs:
        ts, te = _fold(a, L)
        lo, ro = circ.left_overhang(a), circ.right_overhang(a)
        if te - L + (ro if te > L else 0) >= qp.linear_overhang and te > L:
            # runs through the end into the start (the wrap copy): continuous sequence across both ends
            side["right"]["n"] += 1
            side["right"]["over"] += 1
            side["left"]["n"] += 1
            side["left"]["over"] += 1
            continue
        te = min(te, L)
        if ts <= z:
            s = side["left"]
            s["n"] += 1
            past = lo - ts
            if past >= qp.linear_overhang:
                s["over"] += 1
            elif abs(ts - lo) <= win:
                s["pile"] += 1
        if te >= L - z:
            s = side["right"]
            s["n"] += 1
            past = ro - (L - te)
            if past >= qp.linear_overhang:
                s["over"] += 1
            elif abs(te + ro - L) <= win:
                s["pile"] += 1
    thr = max(qp.linear_pile_min, p.end_pileup_frac * med)
    broken = [k for k, s in side.items() if s["over"] >= max(qp.linear_cross, qp.linear_cross_frac * s["n"])]
    pile = all(s["pile"] >= thr for s in side.values())
    side["call"] = "linear_broken" if broken else "linear_molecule" if pile else "unresolved"
    side["broken_ends"] = broken
    side["pile_threshold"] = round(thr, 1)
    return side


def analyze(seq: str, declared: str, pafs: list, ext_len: int, hits: list, p: Params, qp: QcParams) -> ReadEv:
    """pafs: alignments of one sequence mapped as ext_seq(seq, ext_len - len(seq)). declared: circular | linear | unknown."""
    L = len(seq)
    ev = ReadEv(topology_declared=declared)
    keep = []
    for a in pafs:
        if a.alen < qp.min_aln_len:
            continue
        if a.identity < qp.min_read_id:
            ev.divergent += 1
            continue
        keep.append(a)
    ev.n_aln, ev.n_reads = len(keep), len({a.qname for a in keep})
    if L == 0:
        return ev
    edits, cov = polish.vote_edits_cov(seq, keep, p) if keep else ([], np.zeros(L, np.int64))
    med = float(np.median(cov))
    ev.depth_median, ev.depth_mean = round(med, 1), round(float(cov.mean()), 1)
    linear = declared == "linear"
    inner = cov[p.end_zone:L - p.end_zone] if linear and L > 2 * p.end_zone else cov
    ev.depth_min = int(inner.min()) if len(inner) else 0
    if keep:
        dv = sorted(float(a.tags["de"]) if "de" in a.tags else 1.0 - a.identity for a in keep)
        ev.divergence = round(dv[len(dv) // 2], 5)
    ev.band = "none" if med < qp.qc_min_depth else "low" if med < qp.qc_target_depth else "normal"
    if ev.band == "none":
        ev.skipped_checks = [f"all read checks (median<{qp.qc_min_depth})"]
        return ev
    frac_i = qp.low_band_frac if ev.band == "low" else qp.indel_frac
    frac_b = qp.low_band_frac if ev.band == "low" else qp.bp_frac
    circular_ext = not linear
    # coverage
    mask_ends = np.zeros(L, bool)
    if linear:
        mask_ends[:p.end_zone] = True
        mask_ends[max(0, L - p.end_zone):] = True
    zero = _runs((cov == 0) & ~mask_ends, not linear)
    if med >= qp.zero_gap_med:
        ev.zero_gaps = [r for r in zero if _rlen(r, L) >= qp.zero_gap_min]
    else:                                   # 5-10x: short dropouts are expected; only long runs are reported, as unverified
        ev.low_depth_gaps = [r for r in zero if _rlen(r, L) >= qp.zero_gap_low_min]
        ev.skipped_checks.append(f"zero_cov_gap (median<{qp.zero_gap_med}): runs >={qp.zero_gap_low_min}bp reported as gap_unchecked_depth")
    ev.low_cov = [r for r in _runs((cov < qp.low_cov_frac * med) & (cov > 0) & ~mask_ends, not linear) if _rlen(r, L) >= qp.low_cov_len]
    ev.high_cov = [r for r in _runs(cov > qp.high_cov_frac * med, not linear) if _rlen(r, L) >= qp.high_cov_len]
    # junction (k*L in the extended reference)
    st = circ.junction_stats(keep, L, ext_len, p)
    ev.span_reads, ev.clipped = st["span"], st["clipped"]
    ev.clip_conflict = st["clipped"] >= p.span_min_reads and st["clipped"] / max(1, st["clipped"] + st["span"]) >= p.clip_conflict_frac
    # ends: a linear (or undeclared) sequence that no read spans is judged on its ends
    spanned = ev.span_reads >= p.span_min_reads and not ev.clip_conflict
    if declared != "circular":
        ev.linear = _linear_ends(keep, L, med, p, qp)
        ev.topology_reads = "circular" if spanned else ev.linear["call"]
    else:
        ev.topology_reads = "circular" if spanned else "unresolved"
    ev.indel_clusters = _indel_clusters(seq, keep, cov, frac_i, circular_ext, qp)
    ev.breakpoints = _breakpoints(keep, L, ext_len, cov, frac_b, linear, p, qp)
    ev.uncrossed = _uncrossed(keep, L, cov, spanned, ev.breakpoints, p, qp)
    if med < qp.junction_med:
        ev.skipped_checks.append(f"uncrossed_join (median<{qp.junction_med}): joins reported as join_unchecked_depth")
        if declared == "circular" and not spanned and not ev.clip_conflict:
            ev.skipped_checks.append(f"circular_unsupported (median<{qp.junction_med}): reported as circular_unchecked_depth")
    n_ev, ev.frame_edits = _consensus(seq, edits, hits or [], set(p.pcg_names), qp.frame_group)
    ev.edits = n_ev
    ev.edit_density = round(n_ev / (L / 1000.0), 3)
    mis = [c for c in ev.indel_clusters if c["call"] == "misassembly"]
    if mis:
        ev.corrected_length = L + sum(c["len"] if c["kind"] == "ins" else -c["len"] for c in mis)
    return ev
