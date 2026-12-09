"""T evidence: one diamond blastx per candidate FASTA against metasm.dmnd gives gene names, taxon lineage, nearest accession and the
genetic code of the nearest references (DESIGN_asmqc 4). Library headers: acc|gene|gencode|lineage (lineage ';'-separated).
Detection always uses gencode 5 (core Params.gencode); the inferred gencode (4.2) is reported, not used for detection.
rRNA (nhmmer) is not part of this step."""
from __future__ import annotations
import statistics
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

from ..config import Params
from ..core.genes import canon_gene, db_dir, run_diamond
from .params import QcParams

FIELDS = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "slen", "evalue", "bitscore", "btop", "qseq_translated"]

TAXON_GENCODE = {"vertebrata": 2, "cnidaria": 4, "porifera": 4, "echinodermata": 9, "platyhelminthes": 9, "annelida": 5,
                 "mollusca": 5, "arthropoda": 5, "tunicata": 13}


@dataclass
class GHit:
    seq: str
    gene: str | None            # canonical (COX1 ...) or None when the library gene name is not a known PCG
    acc: str
    pident: float
    qstart: int                 # 1-based, qstart <= qend
    qend: int
    strand: int
    sfrac: float                # aligned subject length / slen
    bits: float
    lineage: list
    gencode: int | None
    stops: int
    frameshift: bool
    slen: int = 0               # library record length (aa); 0 = unknown
    rescued: bool = False       # found by the masked second round (counts for pcg, not for the vote / numt_min_pcg)


@dataclass
class SeqGenes:
    hits: list = field(default_factory=list)       # all GHit (every library gene, -k 1 range-culled)
    pcg: list = field(default_factory=list)        # canonical PCGs found (sorted)
    n_expected: int = 13
    pcg_frac: float = 0.0
    dup: list = field(default_factory=list)
    best_acc: str | None = None
    cox1_pident: float | None = None
    median_pident: float | None = None
    best_group: str | None = None
    in_frac: float | None = None                   # None: no taxon, or fewer than vote_min_genes genes
    n_vote_genes: int = 0
    taxon_checked: bool = False
    taxon_absent_in_db: bool = False
    foreign: bool = False
    mixed: bool = False
    known_contaminant: bool = False
    contaminant_gene: str | None = None
    frame_warn: list = field(default_factory=list)  # genes with an internal stop / frameshift
    gene_cov_frac: float = 0.0
    flank: int = 0
    gencode: int | None = None
    rescued: list = field(default_factory=list)    # PCGs accepted only thanks to masked-round hits
    missing: list = field(default_factory=list)    # expected PCGs (from best_acc) not found
    n_primary: int = 0                              # PCGs accepted from first-round hits alone (numt_min_pcg uses this)
    fused_split: list = field(default_factory=list) # library records suspected fused and replaced (REVIEW_asmqc12 HIGH-1)


@lru_cache(maxsize=4)
def load_db_index(faa: str) -> tuple:
    """From the headers / lengths of the library FASTA next to the dmnd:
    (0) acc -> frozenset of canonical PCGs, (1) set of lowercase lineage tokens, (2) PCG -> median record length (aa),
    (3) lowercase token -> number of accessions, (4) lowercase token -> most common lineage prefix (list, root first).
    Tests may pass a 2-tuple; (2)-(4) are then treated as absent."""
    genes: dict = defaultdict(set)
    toks: set = set()
    lens: dict = defaultdict(list)
    lin_of: dict = {}

    def _rec(h, n):
        x = h.split("|")
        if len(x) < 4:
            return
        g = canon_gene(x[1])
        if g:
            genes[x[0]].add(g)
            lens[g].append(n)
        lin = x[3].split(";")
        toks.update(t.lower() for t in lin)
        lin_of.setdefault(x[0], lin)

    h, n = None, 0
    with open(faa) as f:
        for l in f:
            if l.startswith(">"):
                if h is not None:
                    _rec(h, n)
                h, n = l[1:].strip(), 0
            else:
                n += len(l.strip())
    if h is not None:
        _rec(h, n)
    tok_n: Counter = Counter()
    pref: dict = defaultdict(Counter)
    for lin in lin_of.values():
        for i, t in enumerate(lin):
            tok_n[t.lower()] += 1
            pref[t.lower()][tuple(lin[:i])] += 1
    return ({k: frozenset(v) for k, v in genes.items()}, toks, {g: statistics.median(v) for g, v in lens.items()}, dict(tok_n),
            {t: list(c.most_common(1)[0][0]) for t, c in pref.items()})


def normalise_taxon(taxon: str | None, index: tuple | None, min_acc: int) -> tuple:
    """REVIEW_asmqc12 MED-4: a taxon with 1..min_acc-1 library accessions (e.g. a family with one record) makes every true sample of a
    sister family 'foreign'. Climb the library lineage of the taxon to the first ancestor with >= min_acc accessions.
    Returns (taxon_used, normalised_from or None). Absent taxa are left alone (taxon_absent_in_db)."""
    if not taxon or not index or len(index) < 5 or min_acc <= 1:
        return taxon, None
    t = taxon.lower()
    n = index[3].get(t, 0)
    if n == 0 or n >= min_acc:
        return taxon, None
    for anc in reversed(index[4].get(t, [])):
        if index[3].get(anc.lower(), 0) >= min_acc:
            return anc, taxon
    return taxon, None


def _lin(s: str) -> list:
    x = s.split("|")
    return x[3].split(";") if len(x) > 3 else []


def parse_rows(rows) -> list:
    """diamond rows (FIELDS order, strings) -> list[GHit]."""
    out = []
    for r in rows:
        q, s, pid, _ln, qs, qe, ss, se, sl = r[:9]
        bits = float(r[10])
        btop = r[11] if len(r) > 11 else ""
        aa = r[12] if len(r) > 12 else ""
        x = s.split("|")
        gc = int(x[2]) if len(x) > 2 and x[2].isdigit() else None
        qs, qe = int(qs), int(qe)
        out.append(GHit(q, canon_gene(x[1]) if len(x) > 1 else None, x[0], float(pid), min(qs, qe), max(qs, qe), 1 if qe >= qs else -1,
                        min(1.0, (abs(int(se) - int(ss)) + 1) / max(int(sl), 1)), bits, _lin(s), gc,
                        aa.count("*"), ("\\" in btop) or ("/" in btop), int(sl)))
    return out


def infer_gencode(hits: list, taxon: str | None, given: int | None, qp: QcParams) -> tuple:
    """DESIGN 4.2: (code, source). --gencode, then the taxon map, then the bitscore-weighted majority of the nearest references' codes
    (< gencode_ambiguous share -> 5, 'ambiguous')."""
    if given is not None:
        return given, "--gencode"
    if taxon and taxon.lower() in TAXON_GENCODE:
        return TAXON_GENCODE[taxon.lower()], "taxon"
    w: Counter = Counter()
    for h in hits:
        if h.gencode is not None:
            w[h.gencode] += h.bits
    if not w:
        return 5, "default"
    code, v = w.most_common(1)[0]
    return (code, "hits") if v / sum(w.values()) >= qp.gencode_ambiguous else (5, "ambiguous")


def _merge(hs: list, gap: int) -> list:
    """same-gene fragments on one strand closer than gap are one gene (frameshift / partial); returns the merged spans."""
    hs = sorted(hs, key=lambda h: (h.strand, h.qstart))
    out: list = []
    for h in hs:
        if out and out[-1][2] == h.strand and h.qstart - out[-1][1] <= gap:
            out[-1][1] = max(out[-1][1], h.qend)
            out[-1][3].append(h)
        else:
            out.append([h.qstart, h.qend, h.strand, [h]])
    return out


def accepted(hits: list, p: Params) -> dict:
    """PCG -> best-bitscore hit for every PCG whose hits cover >= pcg_min_qcov of the reference protein (summed sfrac)."""
    per: dict = defaultdict(list)
    for h in hits:
        if h.gene in p.pcg_names:
            per[h.gene].append(h)
    out = {}
    for g, hs in per.items():
        if min(1.0, sum(x.sfrac for x in {(x.acc, x.qstart): x for x in hs}.values())) >= p.pcg_min_qcov:
            out[g] = max(hs, key=lambda x: x.bits)
    return out


def analyze(hits: list, length: int, taxon: str | None, p: Params, qp: QcParams, index: tuple | None = None) -> SeqGenes:
    """One sequence's gene evidence from its diamond hits (pure; no tools). index = load_db_index() result or None."""
    sg = SeqGenes(hits=hits)
    per: dict = defaultdict(list)
    for h in hits:
        if h.gene in p.pcg_names:
            per[h.gene].append(h)
    best_per_gene = accepted(hits, p)
    primary = accepted([h for h in hits if not h.rescued], p)        # first round only: numt_min_pcg and the taxon vote
    sg.rescued = sorted(set(best_per_gene) - set(primary))
    sg.n_primary = len(primary)
    for g in best_per_gene:
        hs = per[g]
        if len(_merge(hs, p.pcg_join_gap)) > 1:
            sg.dup.append(g)
        if any(x.stops or x.frameshift for x in hs):
            sg.frame_warn.append(g)
    sg.dup.sort(); sg.frame_warn.sort()
    sg.pcg = sorted(best_per_gene)
    # nearest reference (bitscore-weighted accession vote over PCG hits) and the genes that reference has
    votes: Counter = Counter()
    for h in best_per_gene.values():
        votes[h.acc] += h.bits
    if votes:
        sg.best_acc = votes.most_common(1)[0][0]
    exp = index[0].get(sg.best_acc) if index and sg.best_acc else None
    exp = set(exp) & set(p.pcg_names) if exp else set(p.pcg_names)
    sg.n_expected = len(exp) or p.n_pcg
    sg.pcg_frac = len(set(sg.pcg) & exp) / sg.n_expected if exp else 0.0
    sg.missing = sorted(exp - set(sg.pcg)) if sg.pcg else []
    if "COX1" in best_per_gene:
        sg.cox1_pident = best_per_gene["COX1"].pident
    if best_per_gene:
        sg.median_pident = statistics.median(h.pident for h in best_per_gene.values())
    # gene-covered fraction / longest gene-free flank (numt_like inputs)
    iv = sorted((h.qstart - 1, h.qend) for h in best_per_gene.values())
    cov, ce = 0, -1
    for s, e in iv:
        s = max(s, ce)
        if e > s:
            cov += e - s
            ce = e
    sg.gene_cov_frac = cov / length if length else 0.0
    if iv:
        sg.flank = max(min(s for s, _ in iv), length - max(e for _, e in iv))
    # taxon vote (REVIEW_asmqc12 MED-4): the best first-round hit of each accepted PCG votes with its query span; sub-threshold
    # fragments and masked-round (rescued) hits do not vote (they are the least reliable assignments)
    tot = inn = 0.0
    grp: Counter = Counter()
    for h in primary.values():
        span = h.qend - h.qstart + 1
        tot += span
        if taxon and taxon.lower() in (t.lower() for t in h.lineage):
            inn += span
        if len(h.lineage) > p.taxon_depth_index:
            grp[h.lineage[p.taxon_depth_index]] += span
    if grp:
        sg.best_group = max(grp.items(), key=lambda kv: (kv[1], kv[0]))[0]
    sg.n_vote_genes = len(primary)
    if taxon and index is not None and taxon.lower() not in index[1]:
        sg.taxon_absent_in_db = True                       # nothing to vote against: neutral (taxon_unchecked)
    elif taxon:
        sg.taxon_checked = True
        if sg.n_vote_genes >= qp.vote_min_genes and tot > 0:
            sg.in_frac = inn / tot
            sg.foreign = sg.in_frac < qp.foreign_in_frac
            sg.mixed = qp.foreign_in_frac <= sg.in_frac < qp.mixed_in_frac
            if sg.in_frac < qp.mixed_in_frac:
                for g, h in primary.items():
                    if h.pident >= qp.contaminant_pident and not (taxon.lower() in (t.lower() for t in h.lineage)):
                        sg.known_contaminant, sg.contaminant_gene = True, g
                        sg.foreign = True
                        break
    return sg


def run_diamond_rows(fasta, p: Params, db: Path, workdir: Path) -> list:
    """The single diamond call (gencode 5, p.diamond_*). Separate function so tests can monkeypatch it."""
    return run_diamond(fasta, db / "metasm.dmnd", FIELDS, p, workdir / "qc.dmd", log=workdir / "diamond_qc.log")


def run_region_rows(fasta, p: Params, db: Path, workdir: Path, k: int) -> list:
    """Targeted diamond blastx (gencode 5, range-culling -k k) on short regions around suspect hits. Own command because
    core run_diamond hardcodes -k 1. Separate function so tests can monkeypatch it."""
    from .. import tools
    out = workdir / "qc_fused.dmd"
    cmd = ["diamond", "blastx", "-q", fasta, "-d", db / "metasm.dmnd", "--query-gencode", p.gencode, "-e", p.diamond_evalue,
           "-F", p.diamond_F, "--range-culling", "-k", k, "--threads", max(1, p.threads), "--quiet", "-f", 6, *FIELDS, "-o", out,
           *p.diamond_extra]
    tools.run(cmd, log=workdir / "diamond_qc_fused.log", timeout=p.tool_timeout)
    if not out.exists():
        return []
    with open(out) as f:
        return [l.rstrip("\n").split("\t") for l in f if l.strip()]


def _suspect(h: GHit, med: dict, qp: QcParams) -> bool:
    m = med.get(h.gene) if h.gene else None
    return bool(m and h.slen and h.slen > qp.fused_len_factor * m)


def _fused_guard(fasta, by: dict, p: Params, qp: QcParams, db: Path, wd: Path, index: tuple | None) -> dict:
    """REVIEW_asmqc12 HIGH-1 (qc-time guard; the library fix is mtasm dbcheck). A PCG hit whose library record is > fused_len_factor x
    the gene's median length may be a fused annotation (NC_062036.1|cox1 = cox1+cox2, 1005 aa): under -k 1 range-culling it hides the
    neighbouring gene and its pident / frame are wrong. The region (+-pad) is searched again with -k fused_k; when a normal-length hit
    of ANOTHER PCG on the same strand (sfrac >= pcg_min_qcov) overlaps the suspect span by >= fused_min_ov bp, the suspect hit is
    replaced by the best normal-length hit of each PCG in the region. Returns {seq: [split records]}."""
    if not index or len(index) < 3 or qp.fused_len_factor <= 0:
        return {}
    med = index[2]
    sus = [(q, h) for q, hs in by.items() for h in hs if h.gene in p.pcg_names and _suspect(h, med, qp)]
    if not sus:
        return {}
    from ..io import fastx
    seqs = {r.name: r.seq for r in fastx.read_fastx(fasta) if r.name in {q for q, _ in sus}}
    pad = qp.overlap_recheck_pad
    regs, recs = {}, []
    for i, (q, h) in enumerate(sus):
        s = max(0, h.qstart - 1 - pad)
        e = min(len(seqs[q]), h.qend + pad)
        rid = f"fz{i}"
        regs[rid] = (q, h, s)
        recs.append((rid, seqs[q][s:e]))
    rf = wd / "qc_fused_regions.fa"
    fastx.write_fasta(rf, recs)
    found: dict = defaultdict(list)
    for x in parse_rows(run_region_rows(rf, p, db, wd, qp.fused_k)):
        q, h, off = regs[x.seq]
        x.seq, x.qstart, x.qend = q, x.qstart + off, x.qend + off
        found[id(h)].append(x)
    out: dict = defaultdict(list)
    for q, h, _off in regs.values():
        rh = [x for x in found.get(id(h), []) if x.gene in p.pcg_names and not _suspect(x, med, qp) and x.strand == h.strand]
        span = lambda x: min(x.qend, h.qend) - max(x.qstart, h.qstart) + 1
        others = [x for x in rh if x.gene != h.gene and x.sfrac >= p.pcg_min_qcov and span(x) >= qp.fused_min_ov]
        if not others:
            continue
        best: dict = {}
        for x in rh:
            if span(x) > 0 and (x.gene not in best or x.bits > best[x.gene].bits):
                best[x.gene] = x
        by[q] = [y for y in by[q] if y is not h] + list(best.values())
        out[q].append({"acc": h.acc, "gene": h.gene, "slen": h.slen, "gene_median": med.get(h.gene), "qstart": h.qstart, "qend": h.qend,
                       "replaced_by": sorted(f"{x.gene}:{x.acc}" for x in best.values())})
    return out


def _rescue(fasta, by: dict, p: Params, qp: QcParams, db: Path, wd: Path) -> None:
    """Masked second round as in core locate_pcg: range-culling (-k 1) lets a long neighbour hit hide a short PCG (ATP8, ND4L, COX2 next
    to COX1). REVIEW_asmqc12 MED-1/1b/2: only sequences with >= numt_min_pcg (and < n_pcg) accepted PCGs are rescued; only the merged
    fragment group around each accepted PCG's best hit is set to N (sub-threshold hits are left visible); a PCG that is not accepted
    may be rescued; the best-bitscore new hit per gene is added with rescued=True."""
    from ..io import fastx
    recs, have = [], {}
    for r in fastx.read_fastx(fasta):
        hs = by.get(r.name)
        if not hs:
            continue
        acc = accepted(hs, p)
        if not (qp.numt_min_pcg <= len(acc) < p.n_pcg):
            continue
        have[r.name] = set(acc)
        s = list(r.seq)
        for g, b in acc.items():
            for st, en, strand, grp in _merge([h for h in hs if h.gene == g], p.pcg_join_gap):
                if b in grp:
                    s[st - 1:en] = "N" * (en - st + 1)
        recs.append((r.name, "".join(s)))
    if not recs:
        return
    mf = wd / "qc_masked.fa"
    fastx.write_fasta(mf, recs)
    new: dict = {}
    for h in parse_rows(run_diamond_rows(mf, p, db, wd)):
        if h.gene in p.pcg_names and h.seq in have and h.gene not in have[h.seq]:
            k = (h.seq, h.gene)
            if k not in new or h.bits > new[k].bits:
                new[k] = h
    for (q, _g), h in new.items():
        h.rescued = True
        by[q].append(h)


def run(fasta, lengths: dict, taxon: str | None, p: Params, qp: QcParams, workdir=None, db: Path | None = None) -> dict:
    """qid -> SeqGenes for every sequence of fasta (sequences without hits get an empty SeqGenes). taxon is used as given; callers
    normalise it with normalise_taxon() first (run_qc does)."""
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="mtasm_qcgenes_"))
    wd.mkdir(parents=True, exist_ok=True)
    db = Path(db) if db else db_dir(p)
    rows = run_diamond_rows(fasta, p, db, wd)
    index = db_index(db)
    by: dict = defaultdict(list)
    for h in parse_rows(rows):
        by[h.seq].append(h)
    fused = _fused_guard(fasta, by, p, qp, db, wd, index)
    if qp.rescue_masked:
        _rescue(fasta, by, p, qp, db, wd)
    res = {q: analyze(by.get(q, []), L, taxon, p, qp, index) for q, L in lengths.items()}
    for q, f in fused.items():
        if q in res:
            res[q].fused_split = f
    return res


def db_index(db: Path) -> tuple | None:
    faa = Path(db) / "metasm.faa"
    return load_db_index(str(faa)) if faa.is_file() else None
