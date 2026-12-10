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
from mtasm.model import PathCand

SRC_ORDER = ("seed", "sdbg", "flye")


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
    return (not bool(_get(m, "veto", [])), _get(m, "pcg", 0), -_get(m, "demote", 0),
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


def evaluate(c: PathCand, raw_reads, p: Params, wd) -> Metric:
    """Polish and map one candidate independently (never competitive mapping)."""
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
    full = sum(a.qcov >= .95 for a in pf)
    edits = pl.vote_edits_cov(seq, pf, p)[0]
    return Metric(id=c.id, source=c.source, length=L, circular=circular, kind=c.kind,
                  span=js["span"], clipped=js["clipped"], zero_win=int((wins == 0).sum()),
                  consist=full / max(1, len(pf)), edits_kb=len(edits) / max(1, L) * 1000, seq=seq)


def _source_set(p: Params) -> list[str]:
    return list(dict.fromkeys(x.strip() for x in p.arb_sources.split(",") if x.strip() in SRC_ORDER))


def gather(sdbg_cands: list, rec_fq, seed_info, p: Params, wd) -> tuple[list, list]:
    """Collect enabled S/R/F sources; unavailable optional sources are reported, not fatal."""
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
            "consist", "edits_kb", "pcg", "demote", "frame_warn", "foreign", "veto")
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in table:
            fh.write("\t".join(json.dumps(row.get(k, ""), separators=(",", ":")) if isinstance(row.get(k), (list, dict))
                               else str(row.get(k, "")) for k in cols) + "\n")


def arbitrate(cands: list, rec_fq, seed_info, p: Params, wd) -> tuple[list, list]:
    """Return candidates in best-first order and JSON/TSV-ready evidence rows."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    gathered, missing = gather(cands, rec_fq, seed_info, p, wd)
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
    metrics = [evaluate(c, rec_fq, p, wd / f"eval_{i}") for i, c in enumerate(closed)]
    _genes(metrics, p, wd)
    for m in metrics:
        m.veto = veto(m, p)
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
