"""R1-B (PLAN_beat_himt_20261209 7.3): foreign-organism mt pieces next to a complete mt ring, and the relaxed redundancy rule.

A non-main sequence X (partial / linear / extra ring) is a FOREIGN mt (another organism's mitochondrion carried in the library:
contamination, symbiont, cross-run bleed) when ALL of
  F1  no nucleotide homology to the main ring(s): fraction of X aligned (minimap2 asm20 + default (mega)blastn e <= foreign_blastn_evalue; megablast reproduces the plan's 0 / 0 on Pione, -task blastn finds 65%-identity diverged blocks of 150-540 bp) < foreign_f1_max
  F2  only diverged duplicate genes: X has >= foreign_min_pcg PCGs; every PCG of X has its best diamond blastp hit among ALL main-ring
      proteins on the same-named gene, and the median aa identity of those hits is < foreign_aa_max. ANY PCG of X that has no
      same-named main-ring counterpart (no hit, or best hit is another gene, or the main ring lacks the gene) vetoes: a fragment that
      carries a gene the main ring lacks is a real second chromosome and is never foreign.
  F3  at least one independent hint: (a) |GC(X) - GC(main)| >= foreign_gc_diff points, (b) depth(X)/depth(main) < foreign_depth_ratio,
      (c) taxon vote in_frac(X) < foreign_in_frac (needs --taxon).
Pure rules (foreign_extra, redundant_into) take precomputed evidence so asmqc can reuse them; ForeignProbe computes the evidence
with minimap2 / blastn / diamond. apply() is called by decide.decide() after the NUMT rule. Relaxed redundancy (c3): a partial Y
contained (cover >= redundant_ext_cov at identity >= redundant_ext_identity) in another sequence Z, with depth(Y) == 0 or <= depth(Z),
inherits Z's fate (redundant, or foreign_mt when Z is foreign).
"""
from __future__ import annotations
import statistics
import tempfile
from pathlib import Path

from .. import tools
from ..config import Params
from . import circ
from .taxon import taxon_vote

REASON = "foreign_mt"


# ------------------------------------------------------------------------------------------------ pure rules
def gc_percent(seq: str) -> float:
    s = seq.upper()
    n = sum(s.count(c) for c in "ACGT")
    return 100.0 * (s.count("G") + s.count("C")) / n if n else 0.0


def foreign_extra(ev: dict, p: Params) -> tuple:
    """Pure F1-F3 rule. ev keys:
      f1_cov     fraction of X with nucleotide homology to the main ring(s)
      pcg        [{"gene": name, "best": same/other gene name of the best main-ring blastp hit or None, "ident": 0..1 or None}]
      gc_x, gc_m GC percent of X / of the main ring(s)
      depth_ratio depth(X)/depth(main) or None (unknown)
      in_frac    taxon vote in_frac of X or None (no taxon / no hit)
    Returns (is_foreign, detail); detail carries every number and the failed rule codes."""
    pcg = ev.get("pcg") or []
    idents = [x["ident"] for x in pcg if x.get("ident") is not None]
    f1 = ev.get("f1_cov")
    f1_ok = f1 is not None and f1 < p.foreign_f1_max
    vetoed = [x["gene"] for x in pcg if not x.get("best") or x["best"] != x["gene"] or x.get("ident") is None]
    med = statistics.median(idents) if idents else None
    f2_ok = len(pcg) >= p.foreign_min_pcg and not vetoed and med is not None and med < p.foreign_aa_max
    gc_x, gc_m = ev.get("gc_x"), ev.get("gc_m")
    a = gc_x is not None and gc_m is not None and abs(gc_x - gc_m) >= p.foreign_gc_diff
    dr = ev.get("depth_ratio")
    b = dr is not None and dr < p.foreign_depth_ratio
    inf = ev.get("in_frac")
    c = inf is not None and inf < p.foreign_in_frac
    f3_ok = a or b or c
    failed = [n for n, ok in (("F1", f1_ok), ("F2", f2_ok), ("F3", f3_ok)) if not ok]
    detail = {"F1_cov": None if f1 is None else round(f1, 4), "F2_n_pcg": len(pcg), "F2_median_aa": None if med is None else round(med, 3),
              "F2_veto": vetoed, "F3a_gc": a, "F3b_depth": b, "F3c_taxon": c,
              "gc_x": None if gc_x is None else round(gc_x, 1), "gc_main": None if gc_m is None else round(gc_m, 1),
              "depth_ratio": None if dr is None else round(dr, 3), "in_frac": None if inf is None else round(inf, 3),
              "failed": failed}
    return (not failed), detail


def redundant_into(cov: float, identity: float, depth_y: float, depth_z: float, p: Params) -> bool:
    """Pure c3 rule: Y is contained in Z (cover / identity) and has no independent read support (depth 0) or is not deeper than Z."""
    return cov >= p.redundant_ext_cov and identity >= p.redundant_ext_identity and (depth_y <= 0 or depth_y <= depth_z)


def evidence_text(detail: dict) -> str:
    """One-line F1-F3 summary for candidates.tsv / FASTA headers."""
    return (f"F1_cov={detail.get('F1_cov')};F2_pcg={detail.get('F2_n_pcg')};F2_median_aa={detail.get('F2_median_aa')};"
            f"F3a_gc={int(bool(detail.get('F3a_gc')))}({detail.get('gc_x')}/{detail.get('gc_main')});"
            f"F3b_depth={int(bool(detail.get('F3b_depth')))}({detail.get('depth_ratio')});"
            f"F3c_taxon={int(bool(detail.get('F3c_taxon')))}({detail.get('in_frac')})")


# ------------------------------------------------------------------------------------------------ evidence (tools)
def _union(iv) -> int:
    tot, end = 0, -1
    for s0, e0 in sorted(iv):
        s0 = max(s0, end)
        if e0 > s0:
            tot += e0 - s0
            end = e0
    return tot


def _is_ring(r) -> bool:
    return getattr(r, "verdict", "") == "circle"


def _ref_seq(r) -> str:
    return r.best.seq * 2 if _is_ring(r) else r.best.seq     # a ring is aligned doubled so a hit across the junction stays one block


def _protein(seq: str, h, gencode: int) -> str:
    from Bio.Seq import Seq
    s = seq[h.start:h.end]
    if h.strand < 0:
        s = str(Seq(s).reverse_complement())
    if len(s) % 3 == 0:
        return str(Seq(s).translate(table=gencode)).rstrip("*").replace("*", "X")
    # a diamond frameshift alignment (length not a multiple of 3, e.g. one indel in the gene): a single frame is garbage after the
    # indel, so all three frames are joined with X and the local alignment picks the in-frame stretches
    return "X".join(str(Seq(s[f: f + (len(s) - f) // 3 * 3]).translate(table=gencode)).replace("*", "X") for f in range(3))


def _pcg_hits(r, p: Params) -> list:
    return [h for h in (r.best.genes or ()) if h.gene in p.pcg_names]


class ForeignProbe:
    """Computes F1-F3 evidence and containment with minimap2 / blastn / diamond (work files under workdir)."""

    def __init__(self, p: Params, workdir=None):
        self.p = p
        self.wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="mtasm_foreign_"))
        self.wd.mkdir(parents=True, exist_ok=True)
        self.notes: list = []

    # F1 -----------------------------------------------------------------------------------------
    def _nuc_cov(self, x, mains, wd: Path) -> float:
        p = self.p
        L = len(x.best.seq)
        iv = []
        refs = {m.id: _ref_seq(m) for m in mains}
        for a in circ.map_reads(refs, [x.best.seq], p, preset="asm20", workdir=wd).values():
            iv += [(q.qstart, q.qend) for q in a]
        if tools.find("blastn") is None:
            self.notes.append("blastn_missing: F1 used minimap2 asm20 only")
        else:
            from ..io.fastx import write_fasta
            write_fasta(wd / "x.fa", [("x", x.best.seq)], width=0)
            write_fasta(wd / "m.fa", [(k, v) for k, v in refs.items()], width=0)
            out = wd / "blastn.tsv"
            try:
                with open(out, "wb") as fh:
                    tools.run(["blastn", "-query", wd / "x.fa", "-subject", wd / "m.fa", "-evalue", p.foreign_blastn_evalue,
                               "-outfmt", "6 qstart qend", "-num_threads", max(1, p.threads)], log=wd / "blastn.log", stdout=fh, timeout=p.tool_timeout)
                for line in open(out):
                    f = line.split()
                    if len(f) >= 2:
                        a, b = int(f[0]), int(f[1])
                        iv.append((min(a, b) - 1, max(a, b)))
            except tools.ToolError as e:
                self.notes.append(f"blastn_failed: {e}")
        return min(1.0, _union(iv) / max(1, L))

    # F2 -----------------------------------------------------------------------------------------
    def _proteins(self, x, mains, wd: Path) -> tuple:
        """(X PCG proteins [(gene, aa)], main-ring proteins {pid: (gene, aa)})."""
        p = self.p
        xs = [(h.gene, _protein(x.best.seq, h, p.gencode)) for h in _pcg_hits(x, p)]
        mp: dict = {}
        for m in mains:
            for j, h in enumerate(_pcg_hits(m, p)):
                mp[f"{h.gene}|{m.id}|{j}"] = (h.gene, _protein(m.best.seq, h, p.gencode))
        return [(g, a) for g, a in xs if len(a) >= 20], {k: v for k, v in mp.items() if len(v[1]) >= 20}

    def _blastp(self, xs: list, mp: dict, wd: Path) -> list:
        """[{gene, best, ident}] per X protein; best = gene name of the best main-ring hit (None = no hit)."""
        p = self.p
        from ..io.fastx import write_fasta
        res = [{"gene": g, "best": None, "ident": None} for g, _ in xs]
        if not xs or not mp:
            return res
        write_fasta(wd / "m.faa", [(k, v[1]) for k, v in mp.items()], width=0)
        write_fasta(wd / "x.faa", [(f"x{i}", a) for i, (_, a) in enumerate(xs)], width=0)
        tools.run(["diamond", "makedb", "--in", wd / "m.faa", "-d", wd / "mdb", "--quiet"], log=wd / "diamond.log", timeout=p.tool_timeout)
        out = wd / "blastp.tsv"
        tools.run(["diamond", "blastp", "-q", wd / "x.faa", "-d", wd / "mdb", "--ultra-sensitive", "-e", p.foreign_blastp_evalue, "-k", 1,
                   "--threads", 1, "--quiet", "-f", 6, "qseqid", "sseqid", "pident", "-o", out], log=wd / "diamond.log", timeout=p.tool_timeout)
        if out.exists():
            for line in open(out):
                f = line.rstrip("\n").split("\t")
                if len(f) >= 3 and f[0].startswith("x"):
                    i = int(f[0][1:])
                    if res[i]["best"] is None:
                        res[i].update(best=f[1].split("|")[0], ident=float(f[2]) / 100.0)
        return res

    # evidence -----------------------------------------------------------------------------------
    def evidence(self, x, mains: list) -> dict:
        p = self.p
        wd = self.wd / f"fx_{x.id}"
        wd.mkdir(parents=True, exist_ok=True)
        xs, mp = self._proteins(x, mains, wd)
        pcg = self._blastp(xs, mp, wd) if len(xs) >= p.foreign_min_pcg else [{"gene": g, "best": None, "ident": None} for g, _ in xs]
        total = sum(len(m.best.seq) for m in mains)
        gc_m = sum(gc_percent(m.best.seq) * len(m.best.seq) for m in mains) / max(1, total)
        dmax = max((m.depth for m in mains), default=0.0)
        ratio = x.depth / dmax if (x.depth > 0 and dmax > 0) else None
        in_frac = None
        if p.taxon and len(xs) >= 2:
            from ..io.fastx import write_fasta
            write_fasta(wd / "xt.fa", [(x.id, x.best.seq)], width=0)
            v = taxon_vote(wd / "xt.fa", p.taxon, p, workdir=wd / "tax").get(x.id)
            if v is not None and v.n_total > 0:
                in_frac = v.n_in / v.n_total
        return {"f1_cov": self._nuc_cov(x, mains, wd), "pcg": pcg, "gc_x": gc_percent(x.best.seq), "gc_m": gc_m,
                "depth_ratio": ratio, "in_frac": in_frac, "notes": list(self.notes)}

    def contained(self, y, z) -> tuple:
        """(cover of Y, identity) of the alignments of Y to Z (asm20, primary, both strands; Z doubled when a ring);
        identity = matches / aligned columns over the aligned blocks."""
        wd = self.wd / f"red_{y.id}_{z.id}"
        wd.mkdir(parents=True, exist_ok=True)
        al = circ.map_reads({z.id: _ref_seq(z)}, [y.best.seq], self.p, preset="asm20", workdir=wd).get(z.id, [])
        if not al:
            return 0.0, 0.0
        cov = _union([(a.qstart, a.qend) for a in al]) / max(1, len(y.best.seq))
        nm, ln = sum(a.nmatch for a in al), sum(a.alen for a in al)
        return cov, (nm / ln if ln else 0.0)


# ------------------------------------------------------------------------------------------------ decide hook
def split_mains(circles: list, p: Params) -> tuple:
    """(main rings, extra rings): a circle at >= foreign_main_depth_frac x the deepest circle's depth (or every circle when no depth
    is known) is a main ring; the others are tested as X."""
    dmax = max((c.depth for c in circles), default=0.0)
    if dmax <= 0:
        return list(circles), []
    mains = [c for c in circles if c.depth >= p.foreign_main_depth_frac * dmax]
    return mains, [c for c in circles if c not in mains]


def apply(d, p: Params, probe) -> None:
    """Mutates the Decision d (decide.decide, after the NUMT rule): foreign_mt exclusion, then relaxed redundancy (c3).
    Excluded replicons move to d.excluded with role foreign / redundant, verdict excluded and reason foreign_mt / redundant."""
    if probe is None or not p.foreign_extra or not d.mt_circles:
        return
    mains, extra_rings = split_mains(d.mt_circles, p)
    foreign: list = []
    for x in list(d.mt_partial) + extra_rings:
        if x.best is None or not x.best.seq or len(_pcg_hits(x, p)) < p.foreign_min_pcg:
            continue
        ok, detail = foreign_extra(probe.evidence(x, mains), p)
        x.foreign = detail
        if ok:
            foreign.append(x)
    for x in foreign:
        x.role, x.verdict, x.reason = "foreign", "excluded", REASON
    # c3: a partial contained in a longer (or equal-length, smaller id) sequence Z - kept, ring or foreign - with no independent
    # depth follows Z: redundant, or foreign_mt when Z's chain ends in a foreign sequence
    cur = d.mt_circles + d.mt_partial                 # the foreign ones are still listed here (removed below)
    order = sorted(cur, key=lambda r: (-r.best.length, r.id))
    rank = {id(r): i for i, r in enumerate(order)}
    fate: dict = {}
    for y in sorted([r for r in d.mt_partial if r.verdict == "partial" and r.best is not None and r.best.seq], key=lambda r: (r.best.length, r.id)):
        for z in order:
            if rank[id(z)] >= rank[id(y)]:
                break
            cov, ident = probe.contained(y, z)
            if redundant_into(cov, ident, y.depth, z.depth, p):
                fate[id(y)] = (z, cov, ident)
                break
    foreign_ids = {id(r) for r in foreign}
    for y in [r for r in d.mt_partial if id(r) in fate]:     # (fate keys are ids of partials only)
        z, cov, ident = fate[id(y)]
        while id(z) in fate:
            z = fate[id(z)][0]
        if id(z) in foreign_ids:
            y.role, y.verdict, y.reason = "foreign", "excluded", REASON
        else:
            y.role, y.verdict, y.reason = "redundant", "excluded", "redundant"
        y.foreign = {**y.foreign, "contained_in": fate[id(y)][0].id, "cover": round(cov, 4), "identity": round(ident, 4)}
    gone = {id(r) for r in cur if r.verdict == "excluded"}
    d.mt_circles = [r for r in d.mt_circles if id(r) not in gone]
    d.mt_partial = [r for r in d.mt_partial if id(r) not in gone]
    d.excluded.extend(r for r in cur if id(r) in gone)
