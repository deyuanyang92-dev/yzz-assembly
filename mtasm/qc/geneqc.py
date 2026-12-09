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


@lru_cache(maxsize=4)
def load_db_index(faa: str) -> tuple:
    """(acc -> frozenset of canonical PCGs, set of lowercase lineage tokens) from the headers of the library FASTA next to the dmnd."""
    genes: dict = defaultdict(set)
    toks: set = set()
    with open(faa) as f:
        for l in f:
            if not l.startswith(">"):
                continue
            x = l[1:].strip().split("|")
            if len(x) < 4:
                continue
            g = canon_gene(x[1])
            if g:
                genes[x[0]].add(g)
            toks.update(t.lower() for t in x[3].split(";"))
    return {k: frozenset(v) for k, v in genes.items()}, toks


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
                        aa.count("*"), ("\\" in btop) or ("/" in btop)))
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


def analyze(hits: list, length: int, taxon: str | None, p: Params, qp: QcParams, index: tuple | None = None) -> SeqGenes:
    """One sequence's gene evidence from its diamond hits (pure; no tools). index = load_db_index() result or None."""
    sg = SeqGenes(hits=hits)
    per: dict = defaultdict(list)
    for h in hits:
        if h.gene in p.pcg_names:
            per[h.gene].append(h)
    best_per_gene: dict = {}
    for g, hs in per.items():
        if min(1.0, sum(x.sfrac for x in {(x.acc, x.qstart): x for x in hs}.values())) < p.pcg_min_qcov:
            continue
        best_per_gene[g] = max(hs, key=lambda x: x.bits)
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
    # taxon vote: every library hit votes with its query span (as core.taxon.taxon_vote)
    tot = inn = 0.0
    grp: Counter = Counter()
    for h in hits:
        span = h.qend - h.qstart + 1
        tot += span
        if taxon and taxon.lower() in (t.lower() for t in h.lineage):
            inn += span
        if len(h.lineage) > p.taxon_depth_index:
            grp[h.lineage[p.taxon_depth_index]] += span
    if grp:
        sg.best_group = max(grp.items(), key=lambda kv: (kv[1], kv[0]))[0]
    sg.n_vote_genes = len(sg.pcg)
    if taxon and index is not None and taxon.lower() not in index[1]:
        sg.taxon_absent_in_db = True                       # nothing to vote against: neutral (taxon_unchecked)
    elif taxon:
        sg.taxon_checked = True
        if sg.n_vote_genes >= qp.vote_min_genes and tot > 0:
            sg.in_frac = inn / tot
            sg.foreign = sg.in_frac < qp.foreign_in_frac
            sg.mixed = qp.foreign_in_frac <= sg.in_frac < qp.mixed_in_frac
            if sg.in_frac < qp.mixed_in_frac:
                for g, h in best_per_gene.items():
                    if h.pident >= qp.contaminant_pident and not (taxon.lower() in (t.lower() for t in h.lineage)):
                        sg.known_contaminant, sg.contaminant_gene = True, g
                        sg.foreign = True
                        break
    return sg


def run_diamond_rows(fasta, p: Params, db: Path, workdir: Path) -> list:
    """The single diamond call (gencode 5, p.diamond_*). Separate function so tests can monkeypatch it."""
    return run_diamond(fasta, db / "metasm.dmnd", FIELDS, p, workdir / "qc.dmd", log=workdir / "diamond_qc.log")


def _rescue(fasta, by: dict, p: Params, db: Path, wd: Path) -> None:
    """Masked second round as in core locate_pcg: range-culling (-k 1) lets a long neighbour hit hide a short PCG (ATP8, ND4L, COX2 next to
    COX1). Intervals already hit are set to N on sequences with < n_pcg distinct PCGs; only genes not yet seen on that sequence are added."""
    from ..io import fastx
    recs = []
    for r in fastx.read_fastx(fasta):
        hs = by.get(r.name)
        if not hs or len({h.gene for h in hs if h.gene in p.pcg_names}) >= p.n_pcg:
            continue
        s = list(r.seq)
        for h in hs:
            s[h.qstart - 1:h.qend] = "N" * (h.qend - h.qstart + 1)
        recs.append((r.name, "".join(s)))
    if not recs:
        return
    mf = wd / "qc_masked.fa"
    fastx.write_fasta(mf, recs)
    have = {q: {h.gene for h in hs} for q, hs in by.items()}
    for h in parse_rows(run_diamond_rows(mf, p, db, wd)):
        if h.gene is not None and h.gene not in have.get(h.seq, ()):
            by[h.seq].append(h)
            have.setdefault(h.seq, set()).add(h.gene)


def run(fasta, lengths: dict, taxon: str | None, p: Params, qp: QcParams, workdir=None, db: Path | None = None) -> dict:
    """qid -> SeqGenes for every sequence of fasta (sequences without hits get an empty SeqGenes)."""
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="mtasm_qcgenes_"))
    wd.mkdir(parents=True, exist_ok=True)
    db = Path(db) if db else db_dir(p)
    rows = run_diamond_rows(fasta, p, db, wd)
    faa = db / "metasm.faa"
    index = load_db_index(str(faa)) if faa.is_file() else None
    by: dict = defaultdict(list)
    for h in parse_rows(rows):
        by[h.seq].append(h)
    if qp.rescue_masked:
        _rescue(fasta, by, p, db, wd)
    return {q: analyze(by.get(q, []), L, taxon, p, qp, index) for q, L in lengths.items()}
