"""S7 polishing of a circular mt sequence by read majority vote (DESIGN 5.7).
Reads are mapped (minimap2 map-hifi, --cs) to the circle extended by a pad copy; per position a base vote, a deletion vote and a
vote for the inserted sequence before the position. A change is made only with coverage >= polish_min_cov and fraction >= polish_min_frac
(>= polish_homopolymer_frac for an indel inside a homopolymer run, where HiFi/ONT errors concentrate). At most polish_rounds rounds;
stop early when a round makes 0 changes. Each round is accepted only when the voting reads agree better with the new sequence (evidence
guard, T16a R2). Thresholds: config.Params.polish_*.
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


def _vote_round(seq: str, pafs, p: Params) -> tuple:
    """Apply the majority-vote edits of pafs (alignments to seq extended by a pad copy) to seq. Returns (new_seq, stats dict)."""
    L = len(seq)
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


def _round(seq: str, reads, p: Params, workdir=None, pafs=None) -> tuple:
    """One voting round. Returns (new_seq, stats dict). pafs: the alignments to vote with (polish_all passes the reads assigned to this
    replicon); None = map all reads to seq alone (single-replicon behaviour)."""
    if pafs is None:
        rl = circ._reads_list(reads)
        pad = circ.pad_for(rl, p)
        pafs = circ.map_reads({"ref": circ.ext_seq(seq, pad)}, reads, p, workdir=workdir)["ref"]
    return _vote_round(seq, pafs, p)


def _divergence(a) -> float:
    """Per-base divergence of one alignment: NM / alignment block length; else minimap2 de tag, else 1 - identity."""
    if "NM" in a.tags and a.alen:
        return float(a.tags["NM"]) / a.alen
    if "de" in a.tags:
        return float(a.tags["de"])
    return 1.0 - a.identity


def _agreement(pafs) -> float:
    """Weighted mean read-to-sequence agreement: 1 - sum(NM) / sum(block length) over the alignments (1.0 when empty)."""
    n = sum(a.alen for a in pafs)
    if n <= 0:
        return 1.0
    return 1.0 - sum(a.tags["NM"] if "NM" in a.tags else a.alen - a.nmatch for a in pafs) / n


def _outlier_filter(pafs: list, p: Params) -> list:
    """R1: drop the alignments whose divergence exceeds median + max(polish_outlier_floor, polish_outlier_mad * MAD) of the divergences
    of the reads assigned to one replicon (NUMT / foreign / other-haplotype reads sit far above the bulk). Adaptive: no fixed identity."""
    if len(pafs) < 3:
        return list(pafs)
    d = np.array([_divergence(a) for a in pafs])
    m = float(np.median(d))
    mad = float(np.median(np.abs(d - m)))
    cut = m + max(p.polish_outlier_floor, p.polish_outlier_mad * mad)
    return [a for a, x in zip(pafs, d) if x <= cut]


def _guard_ok(old_seq: str, new_seq: str, old_pafs: list, reads_l: list, pad: int, p: Params, workdir=None) -> bool:
    """R2 evidence guard (same basis both sides): the reads used this round (qnames of old_pafs) are mapped separately to the old and the new
    sequence, both alignment sets get the same outlier filter, and the round is kept only when the weighted agreement of the new is >= the
    old one. Rejected too when the new sequence has no alignment, or its total aligned length is < 0.95 x that of the old sequence."""
    names = {a.qname for a in old_pafs}
    sub = [(n, s) for n, s in reads_l if n in names]
    if not sub:
        return True
    old = _outlier_filter(circ.map_reads({"ref": circ.ext_seq(old_seq, pad)}, sub, p, workdir=workdir)["ref"], p)
    new = _outlier_filter(circ.map_reads({"ref": circ.ext_seq(new_seq, pad)}, sub, p, workdir=workdir)["ref"], p)
    if not new:
        return False
    if sum(a.alen for a in new) < 0.95 * sum(a.alen for a in old):
        return False
    return _agreement(new) >= _agreement(old)


PRIO_CIRCLE, PRIO_LINEAR, PRIO_PARTIAL, PRIO_FOREIGN = 0, 1, 2, 3
TIE_FRAC = 0.01


def assign_reads(refs: dict, reads, p: Params, workdir=None, prio: dict | None = None) -> dict:
    """A1 / R1 (T16a): competitive read assignment. refs: id -> reference (callers pass circ.ext_seq; every competitor: circles, linear, partial,
    foreign / excluded). All reads are mapped to ALL references in one minimap2 run; each read goes to the reference holding most of its
    matched bases (primary alignments; all its alignments there are kept). When several references are within TIE_FRAC (1 %) of the best
    nmatch the read goes to the highest priority class (prio: id -> PRIO_*; default all equal, then the larger nmatch). Alignments are not
    filtered here (see _outlier_filter). Returns {id: [Paf]} for every id."""
    allp = circ.map_reads(refs, reads, p, workdir=workdir, secondary=True)
    prio = prio or {}
    prim: dict = defaultdict(lambda: defaultdict(int))        # qname -> tid -> sum nmatch of its primary alignments
    sec: dict = defaultdict(lambda: defaultdict(int))         # qname -> tid -> best secondary nmatch (a reference that lost the primary)
    for tid, lst in allp.items():
        for a in lst:
            if a.tags.get("tp", "P") == "P":
                prim[a.qname][tid] += a.nmatch
            else:
                sec[a.qname][tid] = max(sec[a.qname][tid], a.nmatch)
    tot: dict = {}
    for q in set(prim) | set(sec):
        d = dict(sec.get(q, {}))
        d.update(prim.get(q, {}))
        tot[q] = d
    best: dict = {}
    for q, d in tot.items():
        top = max(d.values())
        cand = [(prio.get(t, PRIO_CIRCLE), -v, t) for t, v in d.items() if v >= top * (1.0 - TIE_FRAC)]
        best[q] = min(cand)[2]
    out: dict = {k: [] for k in refs}
    sbest: dict = {}                                          # (qname, tid) -> best secondary alignment, used when tid holds no primary of the read
    for tid, lst in allp.items():
        for a in lst:
            if best.get(a.qname) != tid:
                continue
            if a.tags.get("tp", "P") == "P":
                out[tid].append(a)
            elif (a.qname, tid) not in sbest or a.nmatch > sbest[(a.qname, tid)].nmatch:
                sbest[(a.qname, tid)] = a
    for (q, tid), a in sbest.items():
        if q not in prim or tid not in prim[q]:
            out[tid].append(a)
    return out


def _no_reads(pafs: list, L: int, p: Params) -> bool:
    return not pafs or sum(a.tend - a.tstart for a in pafs) / max(1, L) < p.polish_min_cov


def polish_all(seqs: dict, reads, p: Params | None = None, workdir=None, extra: dict | None = None, prio: dict | None = None) -> dict:
    """A1 / R1-R2 (T16a): polish every replicon with the reads assigned to it by competitive mapping (assign_reads) against ALL replicons
    (seqs) plus the competitor-only sequences in extra (id -> seq: mt_partial / foreign / excluded rings; reads assigned to an id in
    extra are discarded, never used to polish). A read of a diverged homologous replicon (other haplotype, NUMT, DUI second genome)
    therefore never votes its bases into this one. prio: id -> PRIO_* tie-break class (default: seqs ids PRIO_CIRCLE, extra ids
    PRIO_FOREIGN). Assigned alignments are outlier-filtered (_outlier_filter). Evidence guard: a round is accepted only when the assigned
    reads agree with the new sequence at least as well as with the old (_guard_ok); otherwise that round is rejected (earlier accepted rounds
    stay): stats["suspect"], stats["suspect_rounds"]. No reads or depth < polish_min_cov: stats["no_reads"], sequence kept. seqs: id -> seq.
    Returns id -> (polished_seq, stats). reads None -> no-op."""
    p = p or Params()
    cur = {k: v.upper() for k, v in seqs.items()}
    stats = {k: {"rounds": 0, "changes": 0, "per_round": [], "mean_depth": 0.0} for k in cur}
    if reads is None or not cur:
        return {k: (v, stats[k]) for k, v in cur.items()}
    if not p.polish_compete:
        return {k: polish(v, reads, p, workdir) if v else (v, stats[k]) for k, v in cur.items()}
    rl = circ._reads_list(reads)
    pad = circ.pad_for(rl, p)
    extra = {k: v.upper() for k, v in (extra or {}).items() if v and k not in cur}
    pr = {k: PRIO_CIRCLE for k in cur}
    pr.update({k: PRIO_FOREIGN for k in extra})
    pr.update(prio or {})
    active = {k for k, v in cur.items() if v}
    for rnd in range(1, p.polish_rounds + 1):
        if not active:
            break
        refs = {k: circ.ext_seq(v, pad) for k, v in cur.items() if v}
        refs.update({k: circ.ext_seq(v, pad) for k, v in extra.items()})
        allp = assign_reads(refs, rl, p, workdir, pr)
        for k in sorted(active):
            pafs = _outlier_filter(allp[k], p)
            s = stats[k]
            if _no_reads(pafs, len(cur[k]), p):
                s["no_reads"] = True
                active.discard(k)
                continue
            new, st = _vote_round(cur[k], pafs, p)
            if st["changes"] == 0:
                s["rounds"] += 1
                s["per_round"].append(st)
                s["mean_depth"] = st["mean_depth"]
                active.discard(k)
                continue
            if not _guard_ok(cur[k], new, pafs, rl, pad, p, workdir):
                s["suspect"] = True
                s.setdefault("suspect_rounds", []).append(rnd)
                s["rejected_changes"] = s.get("rejected_changes", 0) + st["changes"]
                active.discard(k)
                continue
            s["rounds"] += 1
            s["per_round"].append(st)
            s["mean_depth"] = st["mean_depth"]
            s["changes"] += st["changes"]
            cur[k] = new
    return {k: (cur[k], stats[k]) for k in cur}


def polish(seq: str, reads, p: Params | None = None, workdir=None) -> tuple:
    """(polished_seq, stats). stats: rounds, changes (total), per-round list, mean_depth. reads: path | list[str] | None (no-op).
    Single replicon, every read votes (polish_compete=False path); same evidence guard as polish_all (a rejected round: stats suspect /
    suspect_rounds, polishing stops); no reads / depth < polish_min_cov: stats no_reads."""
    p = p or Params()
    seq = seq.upper()
    stats = {"rounds": 0, "changes": 0, "per_round": [], "mean_depth": 0.0}
    if reads is None or not seq:
        return seq, stats
    rl = circ._reads_list(reads)
    pad = circ.pad_for(rl, p)
    for rnd in range(1, p.polish_rounds + 1):
        pafs = circ.map_reads({"ref": circ.ext_seq(seq, pad)}, rl, p, workdir=workdir)["ref"]
        if _no_reads(pafs, len(seq), p):
            stats["no_reads"] = True
            break
        new, st = _vote_round(seq, pafs, p)
        if st["changes"] and not _guard_ok(seq, new, pafs, rl, pad, p, workdir):
            stats["suspect"] = True
            stats.setdefault("suspect_rounds", []).append(rnd)
            break
        stats["rounds"] += 1
        stats["per_round"].append(st)
        stats["mean_depth"] = st["mean_depth"]
        stats["changes"] += st["changes"]
        seq = new
        if st["changes"] == 0:
            break
    return seq, stats
