"""Taxon vote: diamond blastx of nodes against the metasm protein library (lineage in the header).

Per node, each query region's best hit (range-culling -k 1) votes with its query span; the node is
'in' when hits whose lineage contains the requested taxon weigh > p.taxon_in_frac (0.5) of the total, 'out' when hits exist
but do not, 'neutral' when there is no hit at all (not foreign: lesson of R4 condition A) or no taxon given.
"""
from __future__ import annotations
import os
import sqlite3
import tempfile
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from .genes import db_dir, run_diamond
from ..model import TaxonVote
from ..config import Params


def _lineage(sseqid: str) -> list[str]:
    parts = sseqid.split("|")
    return parts[3].split(";") if len(parts) > 3 else []


@lru_cache(maxsize=4)
def _lineage_tokens(faa: str) -> frozenset:
    toks: set = set()
    with open(faa) as f:
        for l in f:
            if l.startswith(">"):
                toks.update(t.lower() for t in _lineage(l[1:].strip().split()[0]))
    return frozenset(toks)


MIN_ACC = 5      # same default as qc.params.QcParams.taxon_min_acc (core never imports qc)


@lru_cache(maxsize=4)
def _accessions(faa: str) -> dict:
    """lowercase lineage token -> set of library accessions (first header field minus the _<n> gene suffix)."""
    out: dict = {}
    with open(faa) as f:
        for l in f:
            if l.startswith(">"):
                h = l[1:].strip().split()[0]
                a = h.split("|")[0].rsplit("_", 1)[0]
                for t in _lineage(h):
                    out.setdefault(t.lower(), set()).add(a)
    return out


def _taxa_sqlite() -> Path | None:
    """ete3 NCBI taxonomy sqlite ($MTASM_TAXA_DB, else ~/.etetoolkit/taxa.sqlite), read with the stdlib only; None when absent."""
    f = Path(os.environ.get("MTASM_TAXA_DB") or Path.home() / ".etetoolkit" / "taxa.sqlite")
    return f if f.is_file() else None


def _ancestors(taxon: str) -> list[str]:
    """Names of the NCBI lineage of taxon, nearest ancestor first (taxon itself excluded); [] when unknown / no taxonomy file."""
    f = _taxa_sqlite()
    if f is None:
        return []
    try:
        con = sqlite3.connect(f"file:{f}?mode=ro", uri=True)
        try:
            row = con.execute("SELECT track FROM species WHERE spname = ? COLLATE NOCASE", (taxon,)).fetchone()
            if row is None:
                row = con.execute("SELECT s.track FROM synonym y JOIN species s ON s.taxid = y.taxid WHERE y.spname = ? COLLATE NOCASE", (taxon,)).fetchone()
            if row is None:
                return []
            ids = [int(x) for x in row[0].split(",") if x][1:]          # track = taxon ... root
            names = dict(con.execute(f"SELECT taxid, spname FROM species WHERE taxid IN ({','.join('?' * len(ids))})", ids).fetchall()) if ids else {}
        finally:
            con.close()
    except sqlite3.Error:
        return []
    return [names[i] for i in ids if i in names]


@lru_cache(maxsize=16)
def _resolve(taxon: str, faa: str) -> tuple:
    """(status, taxon_used): 'present' | 'resolved' (deepest ancestor found in the library lineages) | 'absent' (no ancestor found)."""
    toks = _lineage_tokens(faa)
    if taxon.lower() in toks:
        return "present", taxon
    acc = _accessions(faa)
    for anc in _ancestors(taxon):
        if anc.lower() in toks:
            if len(acc.get(anc.lower(), ())) >= MIN_ACC:     # an ancestor with a few accessions would call a true relative foreign (qc MED-4)
                return "resolved", anc
    return "absent", taxon        # no ancestor with >= MIN_ACC accessions: neutral vote (taxon_absent_in_db), never a thin ancestor


def resolve_taxon(p: Params, taxon: str | None = None) -> tuple:
    """R4: (status, taxon_used). status: 'none' (no taxon), 'unknown' (no library FASTA: cannot tell), 'present', 'resolved' (taxon not in the
    library: climbed the NCBI lineage to the deepest ancestor present; taxon_used = that ancestor) or 'absent' (climb failed: neutral vote)."""
    taxon = taxon if taxon is not None else p.taxon
    if not taxon:
        return "none", taxon
    faa = db_dir(p) / "metasm.faa"
    if not faa.is_file():
        return "unknown", taxon
    return _resolve(taxon, str(faa))


def taxon_warnings(p: Params) -> list:
    """Status warnings of the taxon resolution: taxon_resolved_to:<ancestor> or taxon_absent_in_db."""
    st, used = resolve_taxon(p)
    return [f"taxon_resolved_to:{used}"] if st == "resolved" else ["taxon_absent_in_db"] if st == "absent" else []


def absent_in_db(p: Params) -> bool:
    """A3 (T16a) / R4: True when p.taxon is in no lineage of the metasm library AND no ancestor of it is either (resolve_taxon): the vote is then
    neutral (unknown, never foreign). False when there is no taxon, no library FASTA (cannot tell), the taxon is present or was resolved to an ancestor."""
    return resolve_taxon(p)[0] == "absent"


def taxon_vote(fasta, taxon: str | None, p: Params, workdir=None) -> dict:
    if taxon and taxon == p.taxon:
        st, taxon = resolve_taxon(p)                       # R4: absent taxon -> deepest library ancestor votes
        absent = st == "absent"
    else:
        absent = False
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="mtasm_tax_"))
    wd.mkdir(parents=True, exist_ok=True)
    rows = run_diamond(fasta, db_dir(p) / "metasm.dmnd", ["qseqid", "sseqid", "bitscore", "qstart", "qend"],
                       p, wd / "tax.dmd", log=wd / "diamond_tax.log")
    tot = defaultdict(float)
    inn = defaultdict(float)
    groups = defaultdict(lambda: defaultdict(float))
    for q, s, bits, qs, qe in rows:
        span = abs(int(qe) - int(qs)) + 1
        lin = _lineage(s)
        tot[q] += span
        if taxon and taxon.lower() in (t.lower() for t in lin):
            inn[q] += span
        if len(lin) > p.taxon_depth_index:
            groups[q][lin[p.taxon_depth_index]] += span
    votes: dict = {}
    for q in tot:
        best = max(groups[q].items(), key=lambda kv: (kv[1], kv[0]))[0] if groups[q] else None
        if not taxon or absent:
            v = "neutral"
        else:
            v = "in" if inn[q] > p.taxon_in_frac * tot[q] else "out"
        votes[q] = TaxonVote(v, inn[q], tot[q] - inn[q], tot[q], best)
    return votes


def vote_of(votes: dict, node_id: str) -> TaxonVote:
    """Missing node = no hit = neutral."""
    return votes.get(node_id) or TaxonVote("neutral")
