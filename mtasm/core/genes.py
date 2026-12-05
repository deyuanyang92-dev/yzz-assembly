"""Gene location: PCGs by diamond blastx (gencode 5), rRNAs by nhmmer with Mitom phylum HMMs.

Output: list[GeneHit] with canonical MitoFinder names (COX1..ND6, ATP6, ATP8, CYTB, rrnL, rrnS),
coordinates 0-based half-open on the query sequence, strand +1/-1.
"""
from __future__ import annotations
import os
import re
import tempfile
from pathlib import Path

from ..model import GeneHit
from .. import tools
from ..config import Params

_PCG = {"cox1": "COX1", "coi": "COX1", "co1": "COX1", "cox2": "COX2", "coii": "COX2", "co2": "COX2",
        "cox3": "COX3", "coiii": "COX3", "co3": "COX3", "cob": "CYTB", "cytb": "CYTB", "ctb": "CYTB",
        "atp6": "ATP6", "atpase6": "ATP6", "atp8": "ATP8", "atpase8": "ATP8"}
for _i in range(1, 7):
    _PCG[f"nad{_i}"] = _PCG[f"nd{_i}"] = f"ND{_i}"
_PCG["nad4l"] = _PCG["nd4l"] = "ND4L"


def canon_gene(name: str) -> str | None:
    """Map a reference header gene name (any common synonym) to the canonical name; None if unknown."""
    k = re.sub(r"[^a-z0-9]", "", name.lower())
    if k in _PCG:
        return _PCG[k]
    if k in ("rrnl", "16s", "lsu", "rnl", "16srrna", "rrn16"):
        return "rrnL"
    if k in ("rrns", "12s", "ssu", "rns", "12srrna", "rrn12"):
        return "rrnS"
    return None


def db_dir(p: Params) -> Path:
    return Path(os.environ.get("MTASM_DB", p.db_dir))


def rrna_dir(p: Params) -> Path:
    return Path(os.environ.get("MTASM_RRNA_HMM", p.rrna_hmm_dir))


def _diamond_threads(p: Params, fasta) -> int:
    """S10: diamond_threads 0 = auto -> 1 thread on small queries (S8 profile), p.threads on big ones (seed candidates ~100 MB)."""
    if p.diamond_threads > 0:
        return p.diamond_threads
    try:
        return max(1, p.threads) if os.path.getsize(fasta) >= p.diamond_auto_bytes else 1
    except OSError:
        return 1


def run_diamond(fasta, db: Path, outfmt_fields, p: Params, out, log=None, extra=()):
    """diamond blastx, gencode p.gencode, range-culling -k 1 (DESIGN 3). Returns list of split rows."""
    cmd = ["diamond", "blastx", "-q", fasta, "-d", db, "--query-gencode", p.gencode,
           "-e", p.diamond_evalue, "-F", p.diamond_F, "--range-culling", "-k", 1,
           "--threads", _diamond_threads(p, fasta), "--quiet", "-f", 6, *outfmt_fields, "-o", out, *p.diamond_extra, *extra]
    tools.run(cmd, log=log, timeout=p.tool_timeout)
    rows = []
    if os.path.exists(out):
        with open(out) as f:
            rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
    return rows


def _merge_fragments(hits: list[GeneHit], gap: int) -> list[GeneHit]:
    """Join same-gene, same-node, same-strand fragments closer than gap (frameshift/intron/partial)."""
    hits = sorted(hits, key=lambda h: (h.node, h.gene, h.strand, h.start))
    out: list[GeneHit] = []
    for h in hits:
        if out:
            o = out[-1]
            if o.node == h.node and o.gene == h.gene and o.strand == h.strand and h.start - o.end <= gap:
                out[-1] = GeneHit(o.gene, o.node, o.start, max(o.end, h.end), o.strand,
                                  o.score + h.score, min(1.0, o.qcov + h.qcov), o.source, o.nfrag + h.nfrag)
                continue
        out.append(h)
    return out


def _pcg_round(fasta, p: Params, wd: Path, tag: str) -> list[GeneHit]:
    rows = run_diamond(fasta, db_dir(p) / "ann.dmnd", ["qseqid", "sseqid", "bitscore", "qstart", "qend", "sstart", "send", "slen"],
                       p, wd / f"pcg{tag}.dmd", log=wd / f"diamond_pcg{tag}.log")
    hits = []
    for q, s, bits, qs, qe, ss, se, sl in rows:
        parts = s.split("|")
        g = canon_gene(parts[1]) if len(parts) > 1 else None
        if g is None or g not in p.pcg_names:
            continue
        qs, qe, ss, se, sl = int(qs), int(qe), int(ss), int(se), int(sl)
        qcov = (abs(se - ss) + 1) / sl
        if qcov < p.pcg_min_qcov:
            continue
        hits.append(GeneHit(g, q, min(qs, qe) - 1, max(qs, qe), 1 if qe >= qs else -1,
                            float(bits), qcov, "diamond"))
    return _merge_fragments(hits, p.pcg_join_gap)


def _masked_fasta(fasta, hits: list[GeneHit], out: Path) -> Path | None:
    """Copy of fasta keeping only nodes that already have PCG hits, those intervals set to N."""
    from ..io import fastx
    by: dict = {}
    for h in hits:
        by.setdefault(h.node, []).append(h)
    recs = []
    for r in fastx.read_fastx(fasta):
        if r.name in by:
            s = list(r.seq)
            for h in by[r.name]:
                s[h.start:h.end] = "N" * (h.end - h.start)
            recs.append((r.name, "".join(s)))
    if not recs:
        return None
    fastx.write_fasta(out, recs)
    return out


def locate_pcg(fasta, p: Params, workdir=None) -> list[GeneHit]:
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="mtasm_pcg_"))
    wd.mkdir(parents=True, exist_ok=True)
    hits = _pcg_round(fasta, p, wd, "")
    if p.pcg_rescue_masked and hits:
        # range-culling (-k 1) lets a long neighbour hit hide a short PCG (ND4L next to ND4): mask what was
        # found and search again; only genes still missing on that node are added (never duplicates).
        have: dict = {}
        for h in hits:
            have.setdefault(h.node, set()).add(h.gene)
        todo = [h for h in hits if len(have[h.node] & set(p.pcg_names)) < p.n_pcg]
        mf = _masked_fasta(fasta, todo, wd / "masked.fa") if todo else None
        if mf is not None:
            for h in _pcg_round(mf, p, wd, "_rescue"):
                if h.gene not in have.get(h.node, ()):
                    hits.append(h)
            hits = _merge_fragments(hits, p.pcg_join_gap)
    return hits


def _hmm_len(hmm: Path) -> int:
    with open(hmm) as f:
        for line in f:
            if line.startswith("LENG"):
                return int(line.split()[1])
    raise ValueError(f"{hmm}: no LENG")


def pick_phylum(p: Params) -> str:
    lib = rrna_dir(p)
    names = {x.name.split(".")[0].lower(): x.name.split(".")[0] for x in lib.glob("*.rrnL.hmm")}
    if p.taxon and p.taxon.lower() in names:
        return names[p.taxon.lower()]
    return p.rrna_default_phylum


def _parse_tblout(path):
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        x = line.split()
        yield {"target": x[0], "hmm_from": int(x[4]), "hmm_to": int(x[5]), "ali_from": int(x[6]),
               "ali_to": int(x[7]), "strand": x[11], "evalue": float(x[12]), "score": float(x[13])}


def locate_rrna(fasta, p: Params, workdir=None, phylum: str | None = None) -> list[GeneHit]:
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="mtasm_rrna_"))
    wd.mkdir(parents=True, exist_ok=True)
    phylum = phylum or pick_phylum(p)
    lib = rrna_dir(p)
    out: list[GeneHit] = []
    for gene in p.rrna_names:
        hmm = lib / f"{phylum}.{gene}.hmm"
        if not hmm.exists():
            continue
        leng = _hmm_len(hmm)
        tbl = wd / f"{gene}.tbl"
        tools.run(["nhmmer", "--noali", "--cpu", p.threads, "-E", p.rrna_evalue, "--tblout", tbl, hmm, fasta],
                  log=wd / f"nhmmer_{gene}.log", timeout=p.tool_timeout, stdout=open(os.devnull, "wb"))
        hits = list(_parse_tblout(tbl))
        # chain fragments per (target, strand): sorted by target coordinate, hmm ranges must advance
        groups: dict = {}
        for h in hits:
            h["lo"], h["hi"] = min(h["ali_from"], h["ali_to"]), max(h["ali_from"], h["ali_to"])
            groups.setdefault((h["target"], h["strand"]), []).append(h)
        for (t, st), hs in groups.items():
            hs.sort(key=lambda h: h["lo"])
            chains: list[list[dict]] = []
            for h in hs:
                placed = False
                for ch in chains:
                    last = ch[-1]
                    fwd = st == "+"
                    ok_order = (h["hmm_from"] >= last["hmm_to"] - p.rrna_order_tol) if fwd else (h["hmm_to"] <= last["hmm_from"] + p.rrna_order_tol)
                    if h["lo"] - last["hi"] <= p.rrna_join_gap and ok_order:
                        ch.append(h); placed = True
                        break
                if not placed:
                    chains.append([h])
            for ch in chains:
                cols = sum(h["hmm_to"] - h["hmm_from"] + 1 for h in ch)
                cover = min(1.0, cols / leng)
                if cover < p.rrna_min_cover:
                    continue
                out.append(GeneHit(gene, t, min(h["lo"] for h in ch) - 1, max(h["hi"] for h in ch),
                                   1 if st == "+" else -1, sum(h["score"] for h in ch), cover, "nhmmer"))
    return out


def locate_genes(fasta, p: Params, workdir=None) -> list[GeneHit]:
    return locate_pcg(fasta, p, workdir) + locate_rrna(fasta, p, workdir)


def summarize(hits: list[GeneHit], p: Params) -> dict:
    """gene_completeness dict (evidence only; never a gate)."""
    pcg = {h.gene for h in hits if h.gene in p.pcg_names}
    rr = {h.gene for h in hits if h.gene in p.rrna_names}
    from collections import Counter
    c = Counter(h.gene for h in hits)
    return {"pcg": f"{len(pcg)}/{p.n_pcg}", "rrna": f"{len(rr)}/{p.n_rrna}",
            "missing": sorted((set(p.pcg_names) | set(p.rrna_names)) - pcg - rr),
            "dup": sorted(g for g, n in c.items() if n > 1)}
