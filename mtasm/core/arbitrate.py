"""D-arb: collect, evaluate, veto and deterministically rank mt candidates."""
from __future__ import annotations

import dataclasses
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from mtasm.config import Params
from mtasm.core import circ, paths, polish as pl
from mtasm.io.fastx import read_fastx, revcomp, write_fasta
from mtasm.io.paf import parse_cs
from mtasm.model import PathCand

SRC_ORDER = ("seed", "sdbg", "flye", "flyem")       # flyem: LC3 low-depth flye --meta source (never in arb_sources; gated by depth)
FLYE_META_ARGS = ("--meta", "--min-overlap", "1000")


@dataclass
class Metric:
    id: str
    source: str
    length: int
    circular: bool = False
    kind: str = "linear"
    span: int = 0
    clipped: int = 0
    zero_win: int = 0
    consist: float = 0.0
    edits_kb: float = 0.0
    pcg: int = 0
    demote: int = 0
    frame_warn: list = field(default_factory=list)
    indel_bad: int = 0          # LC5: candidate-specific indel sites agreed by < arb_indel_support of the spanning reads
    indel_cds: int = 0          # integ_r1: of those, frame-breaking (len % 3 != 0) sites inside a PCG hit (ranked first)
    foreign: bool = False
    veto: list = field(default_factory=list)
    seq: str = ""


def _get(m, name, default=None):
    return m.get(name, default) if isinstance(m, dict) else getattr(m, name, default)


def veto(m, p: Params) -> list:
    """Return all hard-veto reasons (frame warnings are ranking only)."""
    out = []
    if _get(m, "circular", False) and _get(m, "span", 0) < p.arb_span_min:
        out.append("span")
    if _get(m, "zero_win", 0) > 0:
        out.append("zero_cov")
    if _get(m, "consist", 0.0) < p.arb_consist_min:
        out.append("inconsistent")
    if _get(m, "foreign", False):
        out.append("foreign")
    if _get(m, "length", 0) < p.screen_min or _get(m, "pcg", 0) == 0:
        out.append("junk")
    return out


def rank_key(m, p: Params):
    """Key for ``max``; the final id tie makes the result reproducible."""
    source = _get(m, "source", "")
    try:
        src = SRC_ORDER.index(source)
    except ValueError:
        src = len(SRC_ORDER)
    cds = _get(m, "indel_cds", 0) if p.arb_indel_cds_first else 0
    return (not bool(_get(m, "veto", [])), _get(m, "pcg", 0), -_get(m, "demote", 0), -cds, -_get(m, "indel_bad", 0),
            -len(_get(m, "frame_warn", []) or []),
            min(_get(m, "span", 0), p.arb_span_cap),
            round(_get(m, "consist", 0.0), 2),
            -round(_get(m, "edits_kb", 0.0), 2), -src, _get(m, "id", ""))


def close_by_reads(seq: str, reads, p: Params, workdir=None, min_reads: int | None = None):
    """Close a linear candidate using reads that leave its right end and re-enter its left half."""
    # circ.map_reads creates a TemporaryDirectory *inside* workdir.  Unlike
    # mkdtemp, TemporaryDirectory(dir=...) requires that parent to exist.
    # Keep this public helper safe for callers that give it a fresh path.
    if workdir is not None:
        workdir = Path(workdir)
        workdir.mkdir(parents=True, exist_ok=True)
    min_reads = p.span_min_reads if min_reads is None else min_reads
    L = len(seq)
    rl = circ._reads_list(reads)
    byq = dict(rl)
    pf = circ.map_reads({"end": seq}, reads, p, workdir=workdir)["end"]
    hangs = []
    for a in pf:
        if a.tend < L - p.clip_window or circ.right_overhang(a) < p.span_anchor \
                or a.tend - a.tstart < p.span_anchor or a.qname not in byq:
            continue
        q = byq[a.qname]
        h = q[a.qend:] if a.strand == "+" else revcomp(q[:a.qstart])
        hangs.append((a.qname, h))
    if len(hangs) < min_reads:
        return None, {"hang": len(hangs)}
    named = [(f"h{i}", h) for i, (_n, h) in enumerate(hangs)]
    pf2 = circ.map_reads({"left": seq}, named, p, workdir=workdir)["left"]
    sol = []
    for a in pf2:
        if a.strand == "+" and a.tstart < L / 2 and a.tend - a.tstart >= p.span_anchor:
            sol.append((a.qstart - a.tstart, int(a.qname[1:]), a))
    if len(sol) < min_reads:
        return None, {"hang": len(hangs), "reenter": len(sol)}
    sol.sort(key=lambda x: x[0])
    med = sol[len(sol) // 2][0]
    agree = [x for x in sol if abs(x[0] - med) <= max(10, .01 * abs(med))]
    if len(agree) < min_reads:
        return None, {"hang": len(hangs), "reenter": len(sol), "agree": len(agree)}
    _gap, i, a = agree[len(agree) // 2]
    h = hangs[i][1]
    return seq[a.tstart:] + h[:a.qstart], {"hang": len(hangs), "reenter": len(sol), "agree": len(agree), "gap": med}


def _close(c: PathCand, reads, p: Params, wd: Path) -> PathCand:
    # _close is normally handed a per-candidate directory (close_0, close_1,
    # ...), so it cannot rely on arbitrate() having created the parent itself.
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    if paths.e1_of(c):
        return c
    cut, method, _ = circ.circularize(c.seq, p)
    if method:
        return dataclasses.replace(c, seq=cut, length=len(cut), kind=method)
    ring, _info = close_by_reads(c.seq, reads, p, wd)
    if ring:
        cut, method, _ = circ.circularize(ring, p)
        ring = cut if method else ring
        return dataclasses.replace(c, seq=ring, length=len(ring), kind="overlap")
    return c


def evaluate(c: PathCand, raw_reads, p: Params, wd, end_ok: bool = False) -> Metric:
    """Polish and map one candidate independently (never competitive mapping).

    end_ok (low-depth mode): for a non-circular candidate a read whose alignment reaches a contig end (within
    recruit_end_slack) counts as consistent: it runs off the end of a partial molecule, which is no sign of a misjoin."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    seq, _ = pl.polish(c.seq, raw_reads, p, wd)
    L = len(seq)
    circular = bool(paths.e1_of(c))
    rl = circ._reads_list(raw_reads)
    ref = circ.ext_seq(seq, circ.pad_for(rl, p)) if circular else seq
    pf = circ.map_reads({"c": ref}, raw_reads, p, workdir=wd)["c"]
    js = circ.junction_stats(pf, L, len(ref), p) if circular else {"span": 0, "clipped": 0}
    diff = np.zeros(L + 1, np.int64)
    for a in pf:
        paths._add_span(diff, a.tstart, a.tend, L)
    cov = np.cumsum(diff[:L])
    wins = cov[:(L // 100) * 100].reshape(-1, 100).min(axis=1) if L >= 100 else cov
    slack = p.recruit_end_slack
    full = sum(a.qcov >= .95 or (end_ok and not circular and (a.tstart < slack or a.tlen - a.tend < slack)) for a in pf)
    edits = pl.vote_edits_cov(seq, pf, p)[0]
    m = Metric(id=c.id, source=c.source, length=L, circular=circular, kind=c.kind,
               span=js["span"], clipped=js["clipped"], zero_win=int((wins == 0).sum()),
               consist=full / max(1, len(pf)), edits_kb=len(edits) / max(1, L) * 1000, seq=seq)
    m._reads = _read_indels(pf)                  # LC5 (private: not a dataclass field, never serialised)
    return m


# ------------------------------------------------------------------------------------------------ LC5 indel support
def _cs_indels(a):
    """(target position, op, sequence) of every indel in a's cs string; op '-' = target bases absent from the query,
    '+' = query bases inserted before the target position."""
    t = a.tstart
    for op, arg in parse_cs(a.tags.get("cs", "")):
        if op == ":":
            t += arg
        elif op == "=":
            t += len(arg)
        elif op == "*":
            t += 1
        elif op == "-":
            yield t, "-", arg
            t += len(arg)
        elif op == "+":
            yield t, "+", arg


def _cs_tq(a):
    """[(target position, query position on the query's forward strand)] at every cs op boundary of a."""
    t, q, sgn = a.tstart, (a.qstart if a.strand == "+" else a.qend), (1 if a.strand == "+" else -1)
    pts = [(t, q)]
    for op, arg in parse_cs(a.tags.get("cs", "")):
        n = arg if op == ":" else len(arg) if op in "=-+" else 1
        dt = 0 if op == "+" else n
        dq = 0 if op == "-" else n
        t, q = t + dt, q + sgn * dq
        pts.append((t, q))
    return pts


def _t2q(pts: list, x: int) -> int:
    """Query position aligned to target position x (pts from _cs_tq; inside an op it moves along with the target)."""
    for (t0, q0), (t1, q1) in zip(pts, pts[1:]):
        if t0 <= x <= t1:
            if t1 == t0:
                return q0
            return q0 + (q1 - q0) * (x - t0) // (t1 - t0)
    return pts[-1][1] if x > pts[-1][0] else pts[0][1]


def _read_indels(pf) -> list:
    """[(tstart, tend, sorted indel positions)] of the reads mapped to one candidate (a '-' covers its deleted range)."""
    out = []
    for a in pf:
        if "cs" not in a.tags:
            continue
        pos = []
        for t, op, s in _cs_indels(a):
            pos.append((t, t + len(s) if op == "-" else t))
        out.append((a.tstart, a.tend, pos))
    return out


def _site_window(x: str, t: int, op: str, s: str, pad: int = 2) -> tuple:
    """Window on x around an indel of s at t: the period-len(s) run containing it (a homopolymer for 1 bp), +- pad."""
    k = len(s)
    if op == "-":
        v, i, j = x, t, t + k
    else:
        v, i, j = x[:t] + s + x[t:], t, t + k
    while i > 0 and i - 1 + k < len(v) and v[i - 1] == v[i - 1 + k]:
        i -= 1
    while j < len(v) and v[j] == v[j - k]:
        j += 1
    if op == "+":
        j -= k
    return max(0, i - pad), min(len(x), j + pad)


def _support(reads: list, lo: int, hi: int, L: int, circular: bool) -> tuple:
    """(spanning reads, reads with no indel inside [lo, hi)) on one candidate; circular refs are ext_seq (offset L)."""
    span = agree = 0
    for ts, te, pos in reads:
        for o in (range(0, max(te, hi) + 1, L) if circular and L > 0 else (0,)):
            if ts <= lo + o and te >= hi + o:
                span += 1
                if not any(a < hi + o and b >= lo + o for a, b in pos):
                    agree += 1
                break
    return span, agree


def cds_frameshift(pos: int, seq: str, pcg_iv) -> bool:
    """integ_r1: an indel of len(seq) % 3 != 0 at 0-based pos inside a PCG hit interval [s, e) breaks that PCG's frame."""
    return len(seq) % 3 != 0 and any(s <= pos < e for s, e in pcg_iv or [])


def indel_support(metrics: list, p: Params, wd) -> dict:
    """LC5: for every ordered pair (X, Y) of non-junk candidates, map Y to X (asm5, cs) and test each X-specific indel
    (<= arb_indel_max bp) against X's own read alignments.  A site counts against X when >= arb_indel_min_span reads span
    its window and < arb_indel_support of them agree with X (no read indel inside the window).
    The site counts only when Y's version is itself read-supported (>= arb_indel_min_span reads span the matching
    window on Y and >= arb_indel_support of them agree with Y): in a read-noisy repeat where no candidate's version is
    supported, nobody is penalised (q22 10x: AT-microsatellite read noise otherwise outweighed one unsupported +C in ND5).
    Returns {id: [{"pos", "op", "seq", "span", "agree", "alt", "alt_span", "alt_agree"}]} of the failing sites; sets
    m.indel_bad."""
    out: dict = {}
    if p.arb_indel_min_span <= 0:
        return out
    pool = [m for m in metrics if getattr(m, "_reads", None) is not None and m.seq and "junk" not in (m.veto or [])]
    if len(pool) < 2:
        return out
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    by_id = {m.id: m for m in pool}
    for x in pool:
        others = [(y.id, y.seq) for y in pool if y is not x]
        pafs = circ.map_reads({x.id: x.seq}, others, p, preset="asm5", workdir=wd)[x.id]
        sites = {}
        for a in pafs:
            if a.alen < 1000 or a.nmatch < 0.95 * a.alen:
                continue                       # not the same molecule
            for t, op, s in _cs_indels(a):
                if len(s) > p.arb_indel_max:
                    continue
                lo, hi = _site_window(x.seq, t, op, s)
                sites.setdefault((lo, hi), []).append((t, op, s, a))
        bad = []
        L = len(x.seq)
        for (lo, hi), hits in sorted(sites.items(), key=lambda kv: kv[0])[:500]:
            span, agree = _support(x._reads, lo, hi, L, x.circular)
            if span < p.arb_indel_min_span or agree >= p.arb_indel_support * span:
                continue
            alt = None
            for t, op, s, a in hits:                   # Y's version of the site must itself be read-supported
                y = by_id.get(a.qname)
                if y is None:
                    continue
                pts = _cs_tq(a)
                ql, qh = sorted((_t2q(pts, lo), _t2q(pts, hi)))
                ys, ya = _support(y._reads, ql, qh, len(y.seq), y.circular)
                if ys >= p.arb_indel_min_span and ya >= p.arb_indel_support * ys:
                    alt = (y.id, ys, ya)
                    break
            if alt:
                t, op, s, _a = hits[0]
                bad.append({"pos": t, "op": op, "seq": s, "span": span, "agree": agree,
                            "alt": alt[0], "alt_span": alt[1], "alt_agree": alt[2],
                            "cds": cds_frameshift(t, s, getattr(x, "_pcg_iv", None))})
        x.indel_bad = len(bad)
        x.indel_cds = sum(b["cds"] for b in bad)
        if bad:
            out[x.id] = bad
    return out


def consensus_frameshift(table: list) -> list:
    """LC5: PCGs with a frame warning in every admissible (non-vetoed) arbitration row: the reads support no candidate
    with an intact frame, so the output carries the frameshift (status warning consensus_frameshift:<gene>)."""
    rows = [r for r in table or [] if isinstance(r, dict) and "frame_warn" in r and not r.get("veto")]
    if not rows:
        return []
    common = set(rows[0].get("frame_warn") or [])
    for r in rows[1:]:
        common &= set(r.get("frame_warn") or [])
    return sorted(common)


def _source_set(p: Params) -> list[str]:
    return list(dict.fromkeys(x.strip() for x in p.arb_sources.split(",") if x.strip() in SRC_ORDER))


def _flye_circular(info) -> set:
    """Contig names flye marks circular (assembly_info.txt column 4 'Y')."""
    out = set()
    try:
        for line in open(info):
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(f) < 4:
                continue
            if f[3] == "Y":
                out.add(f[0])
    except OSError:
        pass
    return out


def gather(sdbg_cands: list, rec_fq, seed_info, p: Params, wd, low_depth: bool = False) -> tuple[list, list]:
    """Collect enabled S/R/F sources; unavailable optional sources are reported, not fatal.
    low_depth (LC3): with "flye" enabled, also flye --meta --min-overlap 1000 (source "flyem"; its circular contigs are
    kind "overlap", i.e. closed, as flye resolved the overlap)."""
    from mtasm import tools
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    enabled = _source_set(p)
    out, missing = [], []
    if "sdbg" in enabled:
        out.extend(dataclasses.replace(c, source="sdbg") for c in sdbg_cands
                   if paths.e1_of(c) or c.length >= p.screen_min)
    if "seed" in enabled:
        bait = (seed_info or {}).get("bait_fa") if isinstance(seed_info, dict) else None
        if bait and Path(bait).is_file():
            for r in read_fastx(bait):
                if len(r.seq) >= p.screen_min:
                    out.append(PathCand(id=f"seed_{r.name}", seq=r.seq, length=len(r.seq), kind="linear", source="seed"))
        else:
            missing.append("seed")
    if "flye" in enabled:
        if tools.find("flye") is None:
            missing.append("flye")
        else:
            try:
                from mtasm.asm.flye import run_flye
                fwd = wd / "flye"
                run_flye(rec_fq, p, fwd)
                fa = fwd / "assembly.fasta"
                if not fa.is_file():
                    missing.append("flye")
                else:
                    for r in read_fastx(fa):
                        if len(r.seq) >= p.screen_min:
                            out.append(PathCand(id=f"flye_{r.name}", seq=r.seq, length=len(r.seq), kind="linear", source="flye"))
            except Exception:
                missing.append("flye")
        if low_depth and tools.find("flye") is not None:
            try:
                from mtasm.asm.flye import run_flye
                fwd = wd / "flye_meta"
                run_flye(rec_fq, p, fwd, extra=FLYE_META_ARGS)
                fa = fwd / "assembly.fasta"
                if fa.is_file():
                    circular = _flye_circular(fwd / "assembly_info.txt")
                    for r in read_fastx(fa):
                        if len(r.seq) >= p.screen_min:
                            out.append(PathCand(id=f"flyem_{r.name}", seq=r.seq, length=len(r.seq),
                                                kind="overlap" if r.name in circular else "linear", source="flyem"))
                else:
                    missing.append("flyem")
            except Exception:
                missing.append("flyem")
    # IDs are keys in mapping/polish helpers and must be unique across tools.
    for i, c in enumerate(out):
        c.id = f"arb{i}_{c.source}_{c.id}"
    return out, sorted(set(missing))


def _genes(metrics: list[Metric], p: Params, wd: Path) -> None:
    if not metrics:
        return
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    fa = wd / "arb.fa"
    write_fasta(fa, [(m.id, m.seq) for m in metrics], width=0)
    try:
        # QC is normally an unstaged post-export subsystem.  D-arb reuses its
        # batch gene evaluator without making qc/* part of the core's static
        # import closure (pipeline provenance keeps the two cache domains
        # separate), so load this optional adapter lazily.
        import importlib
        geneqc = importlib.import_module("mtasm.qc.geneqc")
        QcParams = importlib.import_module("mtasm.qc.params").QcParams
        p2 = dataclasses.replace(p, diamond_threads=max(1, p.threads))
        gs = geneqc.run(fa, {m.id: m.length for m in metrics}, p.taxon, p2, QcParams(), wd / "geneqc")
        for m in metrics:
            g = gs[m.id]
            m.pcg, m.frame_warn, m.foreign = len(g.pcg), list(g.frame_warn), bool(g.foreign)
            m._pcg_iv = [(h.qstart - 1, h.qend) for h in g.hits if h.gene in p.pcg_names]
    except Exception:
        # Core gene detection remains the authority.  If the QC database is
        # unavailable, retain candidates and rank without frame information.
        tmp = [PathCand(id=m.id, seq=m.seq, length=m.length) for m in metrics]
        try:
            paths.annotate_cands(tmp, p, workdir=wd)
            for m, c in zip(metrics, tmp):
                m.pcg = c.uniq_genes
        except Exception:
            pass


def _write_table(table: list[dict], path: Path) -> None:
    cols = ("rank", "source", "id", "kind", "length", "span", "span_ratio", "clipped", "zero_win",
            "consist", "edits_kb", "pcg", "demote", "indel_cds", "indel_bad", "frame_warn", "foreign", "veto")
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in table:
            fh.write("\t".join(json.dumps(row.get(k, ""), separators=(",", ":")) if isinstance(row.get(k), (list, dict))
                               else str(row.get(k, "")) for k in cols) + "\n")


def arbitrate(cands: list, rec_fq, seed_info, p: Params, wd, low_depth: bool = False) -> tuple[list, list]:
    """Return candidates in best-first order and JSON/TSV-ready evidence rows."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    gargs = {"low_depth": True} if low_depth else {}          # keyword only when set (tests stub gather positionally)
    gathered, missing = gather(cands, rec_fq, seed_info, p, wd, **gargs)
    sources = {c.source for c in gathered}
    if not gathered and cands:
        return cands, [{"legacy_sdbg_only": True, "arb_source_missing": missing}]
    if not gathered:
        return [], [{"arb_source_missing": missing}]
    # Regression protection: with S as the sole available source, do not
    # polish, close, rename, filter, or reorder anything.
    if sources == {"sdbg"}:
        return cands, [{"legacy_sdbg_only": True, "arb_source_missing": missing}]
    closed = [_close(c, rec_fq, p, wd / f"close_{i}") for i, c in enumerate(gathered)]
    eargs = {"end_ok": True} if low_depth else {}             # keyword only when set (tests stub evaluate positionally)
    metrics = [evaluate(c, rec_fq, p, wd / f"eval_{i}", **eargs) for i, c in enumerate(closed)]
    _genes(metrics, p, wd)
    for m in metrics:
        m.veto = veto(m, p)
    try:
        bad_sites = indel_support(metrics, p, wd / "indel")
    except Exception as e:                       # evidence only: a mapping failure never stops the arbitration
        bad_sites = {"error": str(e)[:200]}
    # Uncapped span support is a coarse confidence tier before the existing
    # rank.  Within the >=50% tier all historical ordering remains unchanged.
    non_vetoed = [m for m in metrics if not m.veto and m.circular]
    smax = max((_get(m, "span", 0) for m in non_vetoed), default=0)
    for m in metrics:
        m.demote = int(bool(m.circular and not m.veto and smax and m.span < 0.5 * smax))

    def order_key(m):
        return rank_key(m, p)

    order = sorted(range(len(metrics)), key=lambda i: order_key(metrics[i]), reverse=True)
    ordered = []
    table = []
    for rank, i in enumerate(order, 1):
        m, c = metrics[i], closed[i]
        c.seq, c.length = m.seq, len(m.seq)
        # try_ordered receives candidates but not the evidence table.  Carry
        # admissibility privately without changing PathCand's serialized API.
        c._arb_veto = bool(m.veto)
        ordered.append(c)
        row = dataclasses.asdict(m)
        row.pop("seq", None)
        row["span_ratio"] = round(m.span / smax, 3) if smax else 0.0
        row["rank"] = rank
        if rank == 1:
            row["winner"] = True
        if missing:
            row["arb_source_missing"] = missing
        if m.id in bad_sites:
            row["indel_sites"] = bad_sites[m.id][:20]
        table.append(row)
    _write_table(table, wd / "arb.tsv")
    return ordered, table


def usable_decision(dec) -> bool:
    return any(r.verdict in ("circle", "linear_molecule") for r in dec.mt_circles + dec.mt_partial)


def _canon_kmers(seq: str, k: int, circular: bool) -> set:
    s = seq.upper()
    if circular and len(s) >= k:
        s = s + s[:k - 1]                      # wrap-around k-mers: a rotated copy shares every k-mer
    r = revcomp(s)
    n = len(s)
    return {min(s[i:i + k], r[n - k - i:n - i]) for i in range(n - k + 1)}


def dedup_extras(main, extras: list, p: Params) -> tuple[list, dict]:
    """L6: drop extra candidates that are copies of the main or of an extra kept before them.

    Containment of X = |K(X) & (K(main) | K(kept extras))| / |K(X)| over canonical k-mers (strand- and
    rotation-invariant).  X is dropped when containment >= p.extra_dup_contain.  Returns (kept, {id: "dup(c)"}).
    """
    thr = getattr(p, "extra_dup_contain", 0.8)
    if thr <= 0 or not extras:
        return list(extras), {}
    k = max(1, int(getattr(p, "extra_dup_k", 15)))
    pool = _canon_kmers(main.seq or "", k, bool(paths.e1_of(main)))
    kept, dropped = [], {}
    for x in extras:
        kx = _canon_kmers(x.seq or "", k, bool(paths.e1_of(x)))
        c = len(kx & pool) / len(kx) if kx else 1.0
        if c >= thr:
            dropped[x.id] = f"dup({c:.3f})"
            continue
        kept.append(x)
        pool |= kx
    return kept, dropped


GRAPH_TWIN_MIN = 0.95      # mutual canonical k-mer containment for a graph twin (same molecule, not merely overlapping)


def graph_twin(cand, graph_cands: list, p: Params):
    """Graph path of a winner that has none (seed / flye source): the candidate in graph_cands (sDBG, carries segs) that is the same
    molecule -- same circularity and mutual canonical k-mer containment >= GRAPH_TWIN_MIN (strand / rotation invariant, k =
    p.extra_dup_k).  Used only for the GFA diagnostics (mito.gfa P line, mito.paths.tsv, FASTA graph_path); the chosen sequence
    is never changed.  Returns (twin or None, min containment); ties keep the first (graph_cands order)."""
    if getattr(cand, "segs", None) or not cand.seq:
        return None, 0.0
    k = max(1, int(getattr(p, "extra_dup_k", 15)))
    circ0 = bool(paths.e1_of(cand))
    kc = _canon_kmers(cand.seq, k, circ0)
    best, bc = None, 0.0
    for g in graph_cands:
        if not getattr(g, "segs", None) or not g.seq or bool(paths.e1_of(g)) != circ0:
            continue
        kg = _canon_kmers(g.seq, k, circ0)
        if not kc or not kg:
            continue
        shared = len(kc & kg)
        c = min(shared / len(kc), shared / len(kg))
        if c >= GRAPH_TWIN_MIN and c > bc:
            best, bc = g, c
    return best, bc


def try_ordered(ordered: list, build, p: Params):
    """Run ``build(candidate) -> value, decision`` with bounded fallback.

    A failed winner is replaced only by a later candidate carrying circular
    evidence, as required by D-arb.  Kept separate for a cheap unit test.
    """
    first = None
    admissible = [(i, c) for i, c in enumerate(ordered)
                  if not _get(c, "_arb_veto", False) and not _get(c, "veto", [])]
    for attempt, (i, c) in enumerate(admissible[:max(1, p.arb_max_tries)]):
        if attempt and not paths.e1_of(c):
            continue
        value, dec = build(c)
        if first is None:
            first = (value, dec, i)
        if usable_decision(dec):
            return value, dec, i
    return first if first is not None else (None, None, -1)
