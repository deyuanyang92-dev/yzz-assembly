"""Library health check for the protein library behind metasm.dmnd (REVIEW_asmqc12 HIGH-1).

A fused record (e.g. NC_062036.1|cox1, 1005 aa = cox1 + cox2) outscores the true hit under diamond --range-culling -k 1, hides the
neighbouring gene and makes qc report genes_missing / frameshifts / a wrong cox1 identity. A plain length filter (> 1.5x the gene
median) is NOT used to drop records: it removes legitimate long records (sponge atp8 84-90 aa, placozoan nad2 / nad6 ...).

Method: every record is searched (diamond blastp) against one sub-library per gene. A record is flagged when a stretch of it is
explained only by OTHER genes: covered by other-gene hits but not by any same-gene hit (self excluded), at least min_extra_aa
residues and min_extra_frac of its length (defaults 50 aa / 0.15: on metasm.faa NC_062036.1|cox1 scores 232 aa / 0.23,
the next record 40 aa / 0.12). Homologous families (nad2 / nad4 / nad5) do not trigger because the same region is
also covered by same-gene hits.
"""
from __future__ import annotations
import os
import statistics
import tempfile
from collections import defaultdict
from pathlib import Path

from .. import tools
from ..core.genes import canon_gene

COLS = ["record", "gene", "length", "gene_median", "extra_aa", "extra_frac", "other_genes", "same_cov_frac"]


def read_faa(path) -> list:
    """[(header without '>', sequence)]."""
    recs, h, s = [], None, []
    with open(path) as f:
        for l in f:
            l = l.rstrip("\n")
            if l.startswith(">"):
                if h is not None:
                    recs.append((h, "".join(s)))
                h, s = l[1:].strip(), []
            elif h is not None:
                s.append(l.strip())
    if h is not None:
        recs.append((h, "".join(s)))
    return recs


def gene_key(header: str) -> str:
    x = header.split("|")
    g = x[1] if len(x) > 1 else ""
    return canon_gene(g) or g.lower()


def _union(iv: list) -> list:
    out: list = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def _len(iv: list) -> int:
    return sum(e - s for s, e in iv)


def _minus(a: list, b: list) -> list:
    """union a minus union b (half-open intervals)."""
    out = []
    for s, e in a:
        cur = s
        for bs, be in b:
            if be <= cur or bs >= e:
                continue
            if bs > cur:
                out.append([cur, bs])
            cur = max(cur, be)
        if cur < e:
            out.append([cur, e])
    return out


def flag_records(recs: list, rows: list, min_extra_aa: int = 50, min_extra_frac: float = 0.15, long_factor: float = 0.0) -> list:
    """Pure part. rows: (qid, sid, qstart, qend) 1-based of blastp hits between records (qid / sid are headers). Returns one dict per
    flagged record (COLS keys).
    Known limit: two fused records of one source cover each other's extra part with same-gene hits, and neither is flagged
    (meta.faa: NC_062036.1|cox1 1005 aa and NC_062037.1|cox1 799 aa). long_factor > 0 takes same-gene cover only from records
    <= long_factor x the gene median; with check_faa's -k 5 this also removes all same-gene cover from families of long records
    (10 Spiralia cox2 of 267-451 aa get flagged with same_cov_frac 0), so it is off by default and its flags need review."""
    length = {h: len(s) for h, s in recs}
    gk = {h: gene_key(h) for h, _ in recs}
    med: dict = defaultdict(list)
    for h, s in recs:
        med[gk[h]].append(len(s))
    med = {g: statistics.median(v) for g, v in med.items()}
    same: dict = defaultdict(list)
    other: dict = defaultdict(lambda: defaultdict(list))
    for q, s, qs, qe in rows:
        if q == s or q not in gk or s not in gk:
            continue
        iv = [min(qs, qe) - 1, max(qs, qe)]
        if gk[s] == gk[q]:
            if not long_factor or length[s] <= long_factor * med[gk[s]]:
                same[q].append(iv)
        else:
            other[q][gk[s]].append(iv)
    out = []
    for q, per in other.items():
        su = _union(same.get(q, []))
        ou = _union([iv for v in per.values() for iv in v])
        extra = _minus(ou, su)
        ea = _len(extra)
        if ea >= min_extra_aa and ea / length[q] >= min_extra_frac:
            genes = sorted(g for g, v in per.items() if _len(_minus(_union(v), su)) >= min_extra_aa)
            out.append({"record": q, "gene": gk[q], "length": length[q], "gene_median": med[gk[q]], "extra_aa": ea,
                        "extra_frac": round(ea / length[q], 3), "other_genes": ",".join(genes) or "-",
                        "same_cov_frac": round(_len(su) / length[q], 3)})
    return sorted(out, key=lambda d: -d["extra_frac"])


def check_faa(faa, workdir=None, threads: int = 4, evalue: float = 1e-10, k: int = 5, min_extra_aa: int = 50,
              min_extra_frac: float = 0.15, log=None) -> list:
    """Runs the per-gene blastp and returns flag_records(). Needs diamond. Records are addressed by their position (headers can be
    long / contain spaces)."""
    recs = read_faa(faa)
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="mtasm_dbcheck_"))
    wd.mkdir(parents=True, exist_ok=True)
    log = log or wd / "dbcheck.log"
    ids = {f"r{i}": h for i, (h, _) in enumerate(recs)}
    allq = wd / "all.faa"
    with open(allq, "w") as f:
        for i, (_h, s) in enumerate(recs):
            f.write(f">r{i}\n{s}\n")
    by: dict = defaultdict(list)
    for i, (h, _) in enumerate(recs):
        by[gene_key(h)].append(i)
    rows = []
    for g, idx in sorted(by.items()):
        gf = wd / f"g_{len(rows)}_{abs(hash(g)) % 10**8}.faa"
        with open(gf, "w") as f:
            for i in idx:
                f.write(f">r{i}\n{recs[i][1]}\n")
        db = str(gf)[:-4]
        tools.run(["diamond", "makedb", "--in", gf, "-d", db, "--quiet"], log=log)
        out = str(gf)[:-4] + ".tsv"
        tools.run(["diamond", "blastp", "-q", allq, "-d", db + ".dmnd", "-e", evalue, "-k", k, "--threads", threads, "--quiet",
                   "-f", 6, "qseqid", "sseqid", "qstart", "qend", "-o", out], log=log)
        with open(out) as f:
            for l in f:
                x = l.split("\t")
                if len(x) >= 4:
                    rows.append((ids[x[0]], ids[x[1]], int(x[2]), int(x[3])))
    return flag_records(recs, rows, min_extra_aa, min_extra_frac)


def write_report(flags: list, path) -> None:
    with open(path, "w") as f:
        f.write("\t".join(COLS) + "\n")
        for d in flags:
            f.write("\t".join(str(d[c]) for c in COLS) + "\n")


def write_clean(faa, out, drop: set) -> int:
    """Copies faa without the records whose header (or header prefix 'acc|gene|') is in drop; returns the number removed."""
    n = 0
    with open(out, "w") as f:
        for h, s in read_faa(faa):
            key = "|".join(h.split("|")[:2]) + "|"
            if h in drop or key in drop:
                n += 1
                continue
            f.write(f">{h}\n{s}\n")
    return n
