"""R1-B (PLAN_beat_himt_20261209 7.3): foreign-organism mt pieces next to a complete mt ring, and the relaxed redundancy rule.

A non-main sequence X (partial / linear / extra ring) is a FOREIGN mt (another organism's mitochondrion carried in the library:
contamination, symbiont, cross-run bleed) when ALL of
  F1  no nucleotide homology to the main ring(s): fraction of X aligned (minimap2 asm20 + default megablast e <= foreign_blastn_evalue,
      only blocks with pident >= foreign_f1_min_pid; megablast on purpose: F1 excludes NUMT / redundant copies (>= ~90% nt), the ~65% blocks
      that -task blastn finds between any two metazoan orthologs must not count) < foreign_f1_max
  F2  only diverged duplicate genes (R3 9.2 M3): the FULL sequence of X is searched with diamond blastx --frameshift 15 against ALL
      main-ring PCG proteins; non-overlapping sites (greedy by bitscore, overlap < 30%) give gene = best hit's gene and identity. X has
      sites for >= foreign_min_pcg distinct genes and the median site identity is < foreign_aa_max. VETO: an annotated PCG interval of X
      without a same-named site, or any site whose best hit is not the annotated gene of its interval (a fragment that carries a gene the
      main ring lacks is a real second chromosome and is never foreign).
  F3  at least one independent hint: (a) |GC(X) - GC(main)| >= foreign_gc_diff points, (b) depth(X)/depth(main) < foreign_depth_ratio,
      (c) taxon vote in_frac(X) < foreign_in_frac (needs --taxon and hits on >= 2 distinct genes of X).
Pure rules (foreign_extra, redundant_into) take precomputed evidence so asmqc can reuse them; ForeignProbe computes the evidence
with minimap2 / blastn / diamond. apply() is called by decide.decide() after the NUMT rule. Relaxed redundancy (c3, R3 9.1, three tiers):
a partial Y contained (cover >= redundant_ext_cov) in another sequence Z inherits Z's fate (redundant, or foreign_mt when Z is foreign) when
  1. reads exist, depth(Z) > 0 and depth(Y) == 0 (no read belongs to Y: a graph artefact) and identity >= redundant_zero_identity (0.85)
  2. depth(Y) > 0, identity >= redundant_ext_identity (0.98) and depth(Y) <= depth(Z)
  3. no reads at all (or depth(Z) == 0 too: no depth evidence), identity >= redundant_ext_identity (0.98).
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
      pcg        [{"gene": annotated (or site) gene name, "best": gene of the best main-ring blastx site on it or None, "ident": 0..1 or None}]
                 one entry per annotated PCG interval of X plus one per site outside every annotated interval; F2 counts the distinct
                 "best" genes with an identity
      skipped    "F1" when F1 failed and the blastx step was skipped (L3)
      gc_x, gc_m GC percent of X / of the main ring(s)
      depth_ratio depth(X)/depth(main) or None (unknown)
      in_frac    taxon vote in_frac of X or None (no taxon / no hit)
    Returns (is_foreign, detail); detail carries every number and the failed rule codes."""
    pcg = ev.get("pcg") or []
    idents = [x["ident"] for x in pcg if x.get("ident") is not None]
    genes = {x["best"] for x in pcg if x.get("ident") is not None and x.get("best")}
    f1 = ev.get("f1_cov")
    f1_ok = f1 is not None and f1 < p.foreign_f1_max
    vetoed = [x["gene"] for x in pcg if not x.get("best") or x["best"] != x["gene"] or x.get("ident") is None]
    med = statistics.median(idents) if idents else None
    f2_ok = len(genes) >= p.foreign_min_pcg and not vetoed and med is not None and med < p.foreign_aa_max
    gc_x, gc_m = ev.get("gc_x"), ev.get("gc_m")
    a = gc_x is not None and gc_m is not None and abs(gc_x - gc_m) >= p.foreign_gc_diff
    dr = ev.get("depth_ratio")
    b = dr is not None and dr < p.foreign_depth_ratio
    inf = ev.get("in_frac")
    c = inf is not None and inf < p.foreign_in_frac
    f3_ok = a or b or c
    failed = [n for n, ok in (("F1", f1_ok), ("F2", f2_ok), ("F3", f3_ok)) if not ok]
    if ev.get("skipped") and not f1_ok:                 # F1 failed first: F2 / F3 were not evaluated (diamond skipped)
        failed = ["F1"]
    detail = {"F1_cov": None if f1 is None else round(f1, 4), "F2_n_pcg": len(genes), "F2_median_aa": None if med is None else round(med, 3),
              "F2_veto": vetoed, "F3a_gc": a, "F3b_depth": b, "F3c_taxon": c,
              "gc_x": None if gc_x is None else round(gc_x, 1), "gc_main": None if gc_m is None else round(gc_m, 1),
              "depth_ratio": None if dr is None else round(dr, 3), "in_frac": None if inf is None else round(inf, 3),
              "failed": failed}
    return (not failed), detail


def redundant_into(cov: float, identity: float, depth_y: float, depth_z: float, has_reads: bool, p: Params) -> bool:
    """Pure c3 rule (R3 9.1, three tiers). Y is covered by Z at cov >= redundant_ext_cov and
      1. has_reads, depth_z > 0, depth_y == 0 : identity >= redundant_zero_identity (no read comes from Y: a graph artefact)
      2. depth_y > 0                           : identity >= redundant_ext_identity and depth_y <= depth_z
      3. otherwise (no reads, or no depth evidence in either: depth_y == depth_z == 0): identity >= redundant_ext_identity."""
    if cov < p.redundant_ext_cov:
        return False
    if has_reads and depth_z > 0 and depth_y <= 0:
        return identity >= p.redundant_zero_identity
    if depth_y > 0:
        return identity >= p.redundant_ext_identity and depth_y <= depth_z
    return identity >= p.redundant_ext_identity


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
    """Protein of a main-ring PCG hit. In-frame (length % 3 == 0): plain translation; otherwise (a frameshift alignment of the draft ring)
    the longest stop-free stretch over the three frames."""
    from Bio.Seq import Seq
    s = seq[h.start:h.end]
    if h.strand < 0:
        s = str(Seq(s).reverse_complement())
    if len(s) % 3 == 0:
        return str(Seq(s).translate(table=gencode)).rstrip("*").replace("*", "X")
    best = ""
    for f in range(3):
        for seg in str(Seq(s[f: f + (len(s) - f) // 3 * 3]).translate(table=gencode)).split("*"):
            if len(seg) > len(best):
                best = seg
    return best


def _tax_genes(path, qid: str) -> int:
    """Distinct genes (sseqid field 2: acc|gene|...) among the taxon-vote hits (tax.dmd) of one query."""
    genes: set = set()
    try:
        for line in open(path):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] == qid:
                parts = f[1].split("|")
                if len(parts) > 1:
                    genes.add(parts[1].lower())
    except OSError:
        pass
    return len(genes)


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
                               "-outfmt", "6 qstart qend pident", "-num_threads", max(1, p.threads)], log=wd / "blastn.log", stdout=fh, timeout=p.tool_timeout)
                for line in open(out):
                    f = line.split()
                    if len(f) >= 3 and float(f[2]) >= p.foreign_f1_min_pid:      # only high-identity homology counts (R3 9.2 M1)
                        a, b = int(f[0]), int(f[1])
                        iv.append((min(a, b) - 1, max(a, b)))
            except tools.ToolError as e:
                self.notes.append(f"blastn_failed: {e}")
        return min(1.0, _union(iv) / max(1, L))

    # F2 -----------------------------------------------------------------------------------------
    def _main_proteins(self, mains) -> dict:
        """{pid: (gene, aa)} of every main-ring PCG (drafts of the main ring: deep, few frameshifts)."""
        p = self.p
        mp: dict = {}
        for m in mains:
            for j, h in enumerate(_pcg_hits(m, p)):
                aa = _protein(m.best.seq, h, p.gencode)
                if len(aa) >= 20:
                    mp[f"{h.gene}|{m.id}|{j}"] = (h.gene, aa)
        return mp

    def _sites(self, x, mp: dict, wd: Path) -> list:
        """Non-overlapping blastx sites of the FULL X against the main-ring proteins (diamond --frameshift 15, native frameshift handling):
        [{gene, ident, start, end, bits}] (0-based half-open on X), greedy by bitscore, overlap < 30% of the shorter site."""
        p = self.p
        from ..io.fastx import write_fasta
        if not mp or not x.best.seq:
            return []
        write_fasta(wd / "xfull.fa", [("x", x.best.seq)], width=0)
        write_fasta(wd / "m.faa", [(k, v[1]) for k, v in mp.items()], width=0)
        tools.run(["diamond", "makedb", "--in", wd / "m.faa", "-d", wd / "mdb", "--quiet"], log=wd / "diamond.log", timeout=p.tool_timeout)
        out = wd / "blastx.tsv"
        tools.run(["diamond", "blastx", "-q", wd / "xfull.fa", "-d", wd / "mdb", "--frameshift", 15, "--query-gencode", p.gencode,
                   "--ultra-sensitive", "-e", p.foreign_blastp_evalue, "-k", 100, "--threads", 1, "--quiet",
                   "-f", 6, "qseqid", "sseqid", "pident", "qstart", "qend", "bitscore", "-o", out], log=wd / "diamond.log", timeout=p.tool_timeout)
        rows = []
        if out.exists():
            for line in open(out):
                f = line.rstrip("\n").split("\t")
                if len(f) >= 6:
                    a, b = int(f[3]), int(f[4])
                    if abs(b - a) + 1 >= 60:
                        rows.append({"gene": f[1].split("|")[0], "ident": float(f[2]) / 100.0, "start": min(a, b) - 1, "end": max(a, b),
                                     "bits": float(f[5])})
        sites: list = []
        for r in sorted(rows, key=lambda r: -r["bits"]):
            if all(min(r["end"], q["end"]) - max(r["start"], q["start"]) < 0.3 * min(r["end"] - r["start"], q["end"] - q["start"]) for q in sites):
                sites.append(r)
        return sorted(sites, key=lambda r: r["start"])

    def _pcg_entries(self, x, sites: list) -> list:
        """[{gene, best, ident}]: one entry per annotated PCG interval of X (best = gene of the site(s) lying in it: None when no site, the
        foreign gene name when a site names another gene; ident of the highest-bitscore same-named site) plus one per site outside all
        annotated PCG intervals."""
        p = self.p
        used: set = set()
        out = []
        for h in _pcg_hits(x, p):
            att = [i for i, s_ in enumerate(sites)
                   if min(h.end, s_["end"]) - max(h.start, s_["start"]) >= 0.5 * (s_["end"] - s_["start"])]
            used.update(att)
            if not att:
                out.append({"gene": h.gene, "best": None, "ident": None})
                continue
            other = [sites[i] for i in att if sites[i]["gene"] != h.gene]
            if other:
                o = max(other, key=lambda r: r["bits"])
                out.append({"gene": h.gene, "best": o["gene"], "ident": o["ident"]})
            else:
                o = max((sites[i] for i in att), key=lambda r: r["bits"])
                out.append({"gene": h.gene, "best": h.gene, "ident": o["ident"]})
        out += [{"gene": s_["gene"], "best": s_["gene"], "ident": s_["ident"]} for i, s_ in enumerate(sites) if i not in used]
        return out

    # evidence -----------------------------------------------------------------------------------
    def evidence(self, x, mains: list) -> dict:
        p = self.p
        self.notes = []                                   # per X (R3 9.2 L1)
        wd = self.wd / f"fx_{x.id}"
        wd.mkdir(parents=True, exist_ok=True)
        total = sum(len(m.best.seq) for m in mains)
        gc_m = sum(gc_percent(m.best.seq) * len(m.best.seq) for m in mains) / max(1, total)
        dmax = max((m.depth for m in mains), default=0.0)
        ratio = x.depth / dmax if (x.depth > 0 and dmax > 0) else None
        ev = {"f1_cov": self._nuc_cov(x, mains, wd), "pcg": [], "gc_x": gc_percent(x.best.seq), "gc_m": gc_m,
              "depth_ratio": ratio, "in_frac": None}
        if ev["f1_cov"] >= p.foreign_f1_max:              # F1 fails: no need for blastx / taxon vote (R3 9.2 L3)
            ev["skipped"] = "F1"
            ev["notes"] = list(self.notes)
            return ev
        sites = self._sites(x, self._main_proteins(mains), wd)
        ev["pcg"] = self._pcg_entries(x, sites)
        if p.taxon and len({e["best"] for e in ev["pcg"] if e.get("best")}) >= 2:
            from ..io.fastx import write_fasta
            write_fasta(wd / "xt.fa", [(x.id, x.best.seq)], width=0)
            v = taxon_vote(wd / "xt.fa", p.taxon, p, workdir=wd / "tax").get(x.id)
            ngene = _tax_genes(wd / "tax" / "tax.dmd", x.id)
            if v is not None and v.n_total > 0 and ngene >= 2:           # F3c needs hits on >= 2 distinct genes of X (R3 9.2 M3')
                ev["in_frac"] = v.n_in / v.n_total
        ev["notes"] = list(self.notes)
        return ev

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


def apply(d, p: Params, probe, has_reads: bool = True) -> None:
    """Mutates the Decision d (decide.decide, after the NUMT rule): foreign_mt exclusion, then relaxed redundancy (c3).
    Excluded replicons move to d.excluded with role foreign / redundant, verdict excluded and reason foreign_mt / redundant."""
    if probe is None or not p.foreign_extra or not d.mt_circles:
        return
    mains, extra_rings = split_mains(d.mt_circles, p)
    foreign: list = []
    for x in list(d.mt_partial) + extra_rings:
        if x.best is None or not x.best.seq or len(_pcg_hits(x, p)) < 1:      # entry gate: >= 1 annotated PCG (draft annotation may miss genes, R3 9.2 H2)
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
    for y in sorted([r for r in d.mt_partial if r.verdict in ("partial", "linear_molecule") and r.best is not None and r.best.seq], key=lambda r: (r.best.length, r.id)):
        for z in order:
            if rank[id(z)] >= rank[id(y)]:
                break
            cov, ident = probe.contained(y, z)
            if redundant_into(cov, ident, y.depth, z.depth, has_reads, p):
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
