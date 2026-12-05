"""Taxon vote: diamond blastx of nodes against the metasm protein library (lineage in the header).

Per node, each query region's best hit (range-culling -k 1) votes with its query span; the node is
'in' when hits whose lineage contains the requested taxon weigh > p.taxon_in_frac (0.5) of the total, 'out' when hits exist
but do not, 'neutral' when there is no hit at all (not foreign: lesson of R4 condition A) or no taxon given.
"""
from __future__ import annotations
import tempfile
from collections import defaultdict
from pathlib import Path

from .genes import db_dir, run_diamond
from ..model import TaxonVote
from ..config import Params


def _lineage(sseqid: str) -> list[str]:
    parts = sseqid.split("|")
    return parts[3].split(";") if len(parts) > 3 else []


def taxon_vote(fasta, taxon: str | None, p: Params, workdir=None) -> dict:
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
        if not taxon:
            v = "neutral"
        else:
            v = "in" if inn[q] > p.taxon_in_frac * tot[q] else "out"
        votes[q] = TaxonVote(v, inn[q], tot[q] - inn[q], tot[q], best)
    return votes


def vote_of(votes: dict, node_id: str) -> TaxonVote:
    """Missing node = no hit = neutral."""
    return votes.get(node_id) or TaxonVote("neutral")
