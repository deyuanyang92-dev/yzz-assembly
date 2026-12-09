"""S7 polishing of a circular mt sequence by read majority vote (DESIGN 5.7).
Reads are mapped (minimap2 map-hifi, --cs) to the circle extended by a pad copy; per position a base vote, a deletion vote and a
vote for the inserted sequence before the position. A change is made only with coverage >= polish_min_cov and fraction >= polish_min_frac
(>= polish_homopolymer_frac for an indel inside a homopolymer run, where HiFi/ONT errors concentrate). At most polish_rounds rounds;
stop early when a round makes 0 changes. Thresholds: config.Params.polish_*.
"""
from __future__ import annotations
from collections import Counter, defaultdict
from typing import NamedTuple
import numpy as np
from mtasm.config import Params
from mtasm.core import circ
from mtasm.io.paf import parse_cs


def _hp(seq: str, pos: int, p: Params) -> bool:
    """True when the base at pos lies in a run of >= polish_hp_min_run identical bases."""
    L = len(seq)
    b = seq[pos % L]
    n = 1
    i = pos - 1
    while n < L and seq[i % L] == b:
        n += 1; i -= 1
    i = pos + 1
    while n < L and seq[i % L] == b:
        n += 1; i += 1
    return n >= p.polish_hp_min_run


def coverage_from_ranges(L: int, ranges) -> np.ndarray:
    """cov[x % L] += 1 for every x in [t, t+n) over all (t, n) in ranges, as one difference-array pass (PERF 5a). A range longer than L
    wraps and counts positions repeatedly, exactly like the per-base loop it replaces (read longer than the circle, see DESIGN 1b)."""
    if L <= 0:
        return np.zeros(0, np.int64)
    r = np.asarray(ranges, dtype=np.int64).reshape(-1, 2)
    t, n = r[:, 0], r[:, 1]
    keep = n > 0
    t, n = t[keep], n[keep]
    base = int((n // L).sum())
    rem = n % L
    s = t % L
    e = s + rem
    diff = np.zeros(L + 1, np.int64)
    m = rem > 0
    np.add.at(diff, s[m], 1)
    wrap = m & (e > L)
    np.add.at(diff, np.where(wrap, L, e)[m], -1)          # up to the end (or the plain end when not wrapping)
    np.add.at(diff, np.zeros(int(wrap.sum()), np.int64), 1)  # wrapped part starts at 0 ...
    np.add.at(diff, (e - L)[wrap], -1)                    # ... and ends at e - L
    return base + np.cumsum(diff[:L])


class Edit(NamedTuple):
    """One consensus edit: pos (0-based, circle coordinate), kind sub | del | ins (ins = insert before pos), payload (alt base / inserted seq / None)."""
    pos: int
    kind: str
    payload: object


def vote_edits_cov(seq: str, pafs, p: Params) -> tuple:
    """Vote only (nothing is written back): (list[Edit], cov ndarray over seq). pafs: PAFs (with cs) of reads mapped to seq extended by a
    pad copy (circ.ext_seq). Same thresholds as polish (polish_min_cov / polish_min_frac / polish_homopolymer_frac)."""
    L = len(seq)
    spans: list = []                       # (start, length) of every covered stretch; counted in one numpy pass below
    sub: dict = defaultdict(Counter)       # pos -> alt base counts
    dele: Counter = Counter()              # pos -> reads with this base deleted
    ins: dict = defaultdict(Counter)       # pos (insert before) -> inserted sequence counts
    for a in pafs:
        if "cs" not in a.tags:
            continue
        t = a.tstart
        for op, arg in parse_cs(a.tags["cs"]):
            if op in "=:":
                n = len(arg) if op == "=" else arg
                spans.append((t, n))
                t += n
            elif op == "*":
                spans.append((t, 1))
                sub[t % L][arg[1]] += 1
                t += 1
            elif op == "-":
                spans.append((t, len(arg)))
                for x in range(t, t + len(arg)):
                    dele[x % L] += 1
                t += len(arg)
            elif op == "+":
                ins[t % L][arg] += 1
    cov = coverage_from_ranges(L, spans)
    edits: list = []
    for pos, c in sub.items():
        n_cov = int(cov[pos])
        alt, n = c.most_common(1)[0]
        if n_cov >= p.polish_min_cov and n >= p.polish_min_cov and n / n_cov >= p.polish_min_frac:
            edits.append(Edit(pos, "sub", alt))
    for pos, n in dele.items():
        n_cov = int(cov[pos])
        need = p.polish_homopolymer_frac if _hp(seq, pos, p) else p.polish_min_frac
        if n_cov >= p.polish_min_cov and n >= p.polish_min_cov and n / n_cov >= need:
            edits.append(Edit(pos, "del", None))
    for pos, c in ins.items():
        n_cov = int(min(cov[pos], cov[(pos - 1) % L]))
        s, n = c.most_common(1)[0]
        n_all = sum(c.values())
        hp = len(set(s)) == 1 and _hp(seq, pos if seq[pos % L] == s[0] else pos - 1, p)
        need = p.polish_homopolymer_frac if hp else p.polish_min_frac
        if n_cov >= p.polish_min_cov and n >= p.polish_min_cov and n / max(n_cov, 1) >= need and n_all <= n_cov:
            edits.append(Edit(pos, "ins", s))
    return edits, cov


def vote_edits(seq: str, pafs, p: Params) -> list:
    """list[Edit] of the majority-vote edits polish would make on seq (not applied). See vote_edits_cov."""
    return vote_edits_cov(seq, pafs, p)[0]


def _round(seq: str, reads, p: Params, workdir=None, pafs=None) -> tuple:
    """One voting round. Returns (new_seq, stats dict). pafs: the alignments to vote with (polish_all passes the reads assigned to this
    replicon); None = map all reads to seq alone (single-replicon behaviour)."""
    L = len(seq)
    if pafs is None:
        rl = circ._reads_list(reads)
        pad = circ.pad_for(rl, p)
        pafs = circ.map_reads({"ref": circ.ext_seq(seq, pad)}, reads, p, workdir=workdir)["ref"]
    edits, cov = vote_edits_cov(seq, pafs, p)
    nsub = sum(e.kind == "sub" for e in edits)
    ndel = sum(e.kind == "del" for e in edits)
    nins = sum(e.kind == "ins" for e in edits)
    out = []
    byp: dict = defaultdict(list)
    for pos, k, v in edits:
        byp[pos].append((k, v))
    for i, b in enumerate(seq):
        for k, v in byp.get(i, ()):
            if k == "ins":
                out.append(v)
        ks = {k: v for k, v in byp.get(i, ())}
        if "del" in ks:
            continue
        out.append(ks["sub"] if "sub" in ks else b)
    st = {"sub": nsub, "del": ndel, "ins": nins, "changes": nsub + ndel + nins,
          "mean_depth": round(float(cov.mean()), 2) if L else 0.0}
    return "".join(out), st


def _divergence(a) -> float:
    """Per-base divergence of one alignment: minimap2 de tag (gap-compressed), else NM / alignment block length."""
    if "de" in a.tags:
        return float(a.tags["de"])
    if "NM" in a.tags and a.alen:
        return float(a.tags["NM"]) / a.alen
    return 1.0 - a.identity


def assign_reads(refs: dict, reads, p: Params, workdir=None) -> dict:
    """A1 (T16a): competitive read assignment. refs: id -> reference (callers pass circ.ext_seq). All reads are mapped to ALL references in one
    minimap2 run; each read goes to the one target holding most of its matched bases (primary alignments only; all its alignments on that
    target are kept) and is dropped when its divergence exceeds 1 - p.polish_min_ident. Returns {id: [Paf]}."""
    allp = circ.map_reads(refs, reads, p, workdir=workdir)
    best: dict = {}                                    # qname -> (matched bases, target)
    tot: dict = defaultdict(lambda: defaultdict(int))
    for tid, lst in allp.items():
        for a in lst:
            tot[a.qname][tid] += a.nmatch
    for q, d in tot.items():
        best[q] = max(d.items(), key=lambda kv: (kv[1], kv[0]))[0]
    maxdiv = 1.0 - p.polish_min_ident
    out: dict = {k: [] for k in refs}
    for tid, lst in allp.items():
        for a in lst:
            if best.get(a.qname) == tid and _divergence(a) <= maxdiv:
                out[tid].append(a)
    return out


def polish_all(seqs: dict, reads, p: Params | None = None, workdir=None) -> dict:
    """A1 (T16a): polish every replicon with the reads assigned to it by competitive mapping (assign_reads), so a read of a diverged
    homologous replicon (other haplotype, NUMT, DUI second genome) never votes its bases into this one. seqs: id -> sequence. Returns
    id -> (polished_seq, stats). Guard: when the edits of a replicon exceed polish_max_change_frac * length the polish is rejected, the
    original sequence is kept and stats["suspect"] is True. reads None -> no-op."""
    p = p or Params()
    cur = {k: v.upper() for k, v in seqs.items()}
    orig = dict(cur)
    stats = {k: {"rounds": 0, "changes": 0, "per_round": [], "mean_depth": 0.0} for k in cur}
    if reads is None or not cur or not p.polish_compete:
        return {k: polish(v, reads, p, workdir) if reads is not None and v else (v, stats[k]) for k, v in cur.items()}
    rl = circ._reads_list(reads)
    pad = circ.pad_for(rl, p)
    active = {k for k, v in cur.items() if v}
    for _ in range(p.polish_rounds):
        if not active:
            break
        pafs = assign_reads({k: circ.ext_seq(v, pad) for k, v in cur.items() if v}, reads, p, workdir)
        for k in sorted(active):
            new, st = _round(cur[k], reads, p, workdir, pafs=pafs[k])
            s = stats[k]
            s["rounds"] += 1
            s["per_round"].append(st)
            s["mean_depth"] = st["mean_depth"]
            s["changes"] += st["changes"]
            cur[k] = new
            if st["changes"] == 0:
                active.discard(k)
    for k in cur:
        if stats[k]["changes"] > p.polish_max_change_frac * max(1, len(orig[k])):
            stats[k]["suspect"] = True
            stats[k]["rejected_changes"] = stats[k]["changes"]
            stats[k]["changes"] = 0
            cur[k] = orig[k]
    return {k: (cur[k], stats[k]) for k in cur}


def polish(seq: str, reads, p: Params | None = None, workdir=None) -> tuple:
    """(polished_seq, stats). stats: rounds, changes (total), per-round list, mean_depth. reads: path | list[str] | None (no-op)."""
    p = p or Params()
    seq = seq.upper()
    stats = {"rounds": 0, "changes": 0, "per_round": [], "mean_depth": 0.0}
    if reads is None or not seq:
        return seq, stats
    for _ in range(p.polish_rounds):
        new, st = _round(seq, reads, p, workdir)
        stats["rounds"] += 1
        stats["per_round"].append(st)
        stats["mean_depth"] = st["mean_depth"]
        stats["changes"] += st["changes"]
        seq = new
        if st["changes"] == 0:
            break
    return seq, stats
