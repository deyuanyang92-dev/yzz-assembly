"""S7 polishing of a circular mt sequence by read majority vote (DESIGN 5.7).
Reads are mapped (minimap2 map-hifi, --cs) to the circle extended by a pad copy; per position a base vote, a deletion vote and a
vote for the inserted sequence before the position. A change is made only with coverage >= polish_min_cov and fraction >= polish_min_frac
(>= polish_homopolymer_frac for an indel inside a homopolymer run, where HiFi/ONT errors concentrate). At most polish_rounds rounds;
stop early when a round makes 0 changes. Thresholds: config.Params.polish_*.
"""
from __future__ import annotations
from collections import Counter, defaultdict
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


def _round(seq: str, reads, p: Params, workdir=None) -> tuple:
    """One voting round. Returns (new_seq, stats dict)."""
    L = len(seq)
    rl = circ._reads_list(reads)
    pad = circ.pad_for(rl, p)
    pafs = circ.map_reads({"ref": circ.ext_seq(seq, pad)}, reads, p, workdir=workdir)["ref"]
    cov = np.zeros(L, np.int64)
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
                for x in range(t, t + n):
                    cov[x % L] += 1
                t += n
            elif op == "*":
                cov[t % L] += 1
                sub[t % L][arg[1]] += 1
                t += 1
            elif op == "-":
                for x in range(t, t + len(arg)):
                    cov[x % L] += 1
                    dele[x % L] += 1
                t += len(arg)
            elif op == "+":
                ins[t % L][arg] += 1
    edits = []                              # (pos, kind, payload)
    nsub = ndel = nins = 0
    for pos, c in sub.items():
        n_cov = int(cov[pos])
        alt, n = c.most_common(1)[0]
        if n_cov >= p.polish_min_cov and n >= p.polish_min_cov and n / n_cov >= p.polish_min_frac:
            edits.append((pos, "sub", alt)); nsub += 1
    for pos, n in dele.items():
        n_cov = int(cov[pos])
        need = p.polish_homopolymer_frac if _hp(seq, pos, p) else p.polish_min_frac
        if n_cov >= p.polish_min_cov and n >= p.polish_min_cov and n / n_cov >= need:
            edits.append((pos, "del", None)); ndel += 1
    for pos, c in ins.items():
        n_cov = int(min(cov[pos], cov[(pos - 1) % L]))
        s, n = c.most_common(1)[0]
        n_all = sum(c.values())
        hp = len(set(s)) == 1 and _hp(seq, pos if seq[pos % L] == s[0] else pos - 1, p)
        need = p.polish_homopolymer_frac if hp else p.polish_min_frac
        if n_cov >= p.polish_min_cov and n >= p.polish_min_cov and n / max(n_cov, 1) >= need and n_all <= n_cov:
            edits.append((pos, "ins", s)); nins += 1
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
