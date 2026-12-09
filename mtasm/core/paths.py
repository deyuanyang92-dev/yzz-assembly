"""S6 replicons (DESIGN 5.5): candidates -> independent mt molecules (one ring or one linear candidate each).

Candidates come from the sDBG (rings, threaded rings, branch-free linear unitigs: candidates_from_sdbg) or from assembled contigs
(tandem / terminal-overlap cut, candidates_from_contigs). replicons() decides which are mt (gene hits), assigns gene-less rings
(minicircle rule), measures depth / rel_copy from the reads, collects circularity evidence (circ.py), repcheck and variants.
Gene count is never a gate. Final verdicts belong to decide.py (S7); Replicon.verdict here is the preliminary one.
"""
from __future__ import annotations
import tempfile
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
import numpy as np
from mtasm.config import Params
from mtasm.core import circ
from mtasm.core.genes import locate_genes, summarize
from mtasm.model import BRIDGE_REASONS, PathCand, Replicon
from mtasm.core.repcheck import repeat_check
from mtasm.io.fastx import revcomp, write_fasta
from mtasm.io.paf import parse_cs


@dataclass
class RepliconSet:
    replicons: list = field(default_factory=list)      # mt rings (role mt | minicircle), ordered by depth
    linears: list = field(default_factory=list)        # mt linear candidates (partial: linear_molecule | broken | linear_or_broken)
    unassigned: list = field(default_factory=list)     # gene-less rings not tied to an mt replicon
    unresolved: list = field(default_factory=list)     # sDBG components the threading could not close (reported; their unitigs also become unresolved_part candidates)
    redundant: list = field(default_factory=list)      # linear candidates contained in an mt ring (role redundant; listed in candidates.tsv only)
    depth_max: float = 0.0


# ------------------------------------------------------------------------------------------------ candidates
def _ends(g, ou):
    P = g.uts[ou >> 1].path
    return (P[0], P[-1]) if ou % 2 == 0 else (P[-1] ^ 1, P[0] ^ 1)


def path_repeats(g, path, visits) -> list:
    """[(start, end)] of every visit of a unitig that is visited >= 2 times, on the sequence path_sequence() spells.
    The start is pulled back by the overlap with the previous unitig (the overlap belongs to both)."""
    from mtasm.sdbg.spell import spell_unitig
    pos, out = 0, []
    for i, ou in enumerate(path):
        n = len(spell_unitig(g, ou >> 1) or "")
        ov = max(0, g.ov.get((_ends(g, path[i - 1])[1], _ends(g, ou)[0]), 0)) if i > 0 else 0
        s, e = pos - ov, pos + n - ov
        if visits.get(ou >> 1, 0) >= 2:
            out.append((max(0, s), e))
        pos = e
    return out


def flip_segs(segs: list) -> list:
    """Segments of a fragment taken reverse-complemented: reverse the order and flip every strand."""
    return [(k, "-" if s == "+" else "+") for k, s in reversed(segs)]


def _circ_or_linear(cid, seq, depth, p: Params, source, steps=None, min_len=None, segs=None):
    """Tandem multimer -> monomer, terminal overlap -> trimmed (both circular candidates, E1 = tandem / overlap); otherwise a linear
    candidate if long enough. Shared by the contig and the sDBG paths (S9 review D)."""
    cut, method, _ = circ.circularize(seq, p)
    if method:
        return PathCand(id=cid, seq=cut, length=len(cut), steps=steps or [], kind=method, depth=depth, source=source,
                        segs=list(segs or []))
    if len(seq) >= (p.cand_min_len if min_len is None else min_len):
        return PathCand(id=cid, seq=seq, length=len(seq), steps=steps or [], kind="linear", depth=depth, source=source,
                        segs=list(segs or []))
    return None


def candidates_from_sdbg(results, p: Params, reads=None, workdir=None):
    """results: thread_assembly() output. Returns (cands, unresolved). ring / resolved -> circular candidates; every branch-free
    linear unitig >= cand_min_len -> circular (terminal overlap / tandem) or linear candidate (S9 D); unitigs of unresolved components
    -> linear candidates kind unresolved_part with the thread failure reason (partial3 A, p.unres_reason_passthrough; repeat_conflict when
    the switch is off) (S9 B: never a silent not_found). With reads, linear
    fragments are joined by terminal overlap (join_linear, S9 E)."""
    from mtasm.sdbg.spell import spell_unitig
    from mtasm.sdbg.bridge import bridge_reason
    cands, unres = [], []
    for r in results:
        c = r.comp
        rf = getattr(r, "repeat_fill", None) or getattr(r, "repeat_diag", None) or []   # sdbg/bridge.py records
        rf_uids = getattr(r, "repeat_diag_uids", None)  # unitigs that carry the dead end (None: all)
        if r.status in ("ring", "resolved") and getattr(r, "repeat_unspanned", False):
            seq = r.fill_seq                          # repfill: the desert has < span_min_reads spanning reads -> cut out, partial
            unres.append({"ell": r.ell, "reason": "repeat_unspanned", "n_unresolved": 1, "length": len(seq)})
            if len(seq) >= p.cand_min_len:
                cands.append(PathCand(id=f"c{len(cands)}", seq=seq, length=len(seq), steps=[(c.uids[0], 0)], kind="unresolved_part",
                                      depth=c.sdbg.uts[c.uids[0]].depth, source="sdbg", reason="repeat_unspanned",
                                      segs=[(f"{c.sdbg.tag}.{c.uids[0]}", "+")], repeat_fill=rf))
        elif r.status == "ring":
            seq = getattr(r, "fill_seq", None) or spell_unitig(c.sdbg, c.uids[0])
            if seq:
                cands.append(PathCand(id=f"c{len(cands)}", seq=seq, length=len(seq), steps=[(c.uids[0], 0)],
                                      circular_graph=True, kind="ring", depth=c.sdbg.uts[c.uids[0]].depth, source="sdbg",
                                      segs=[(f"{c.sdbg.tag}.{c.uids[0]}", "+")], repeat_fill=rf))
        elif r.status == "resolved" and r.seq:
            g = c.sdbg
            rseq = getattr(r, "fill_seq", None) or r.seq
            cands.append(PathCand(id=f"c{len(cands)}", seq=rseq, length=len(rseq), steps=[(o >> 1, o & 1) for o in r.path],
                                  circular_graph=True, kind="resolved", repeats=path_repeats(g, r.path, r.visits),
                                  depth=r.base_depth, source="sdbg",
                                  segs=[(f"{g.tag}.{o >> 1}", "+" if o & 1 == 0 else "-") for o in r.path], repeat_fill=rf))
        elif r.status == "linear" and r.seq:            # P2: open path with an ITR (sdbg/linear.py); linear_class judges the ends
            g = c.sdbg
            cands.append(PathCand(id=f"c{len(cands)}", seq=r.seq, length=len(r.seq), steps=[(o >> 1, o & 1) for o in r.path],
                                  circular_graph=False, kind="linear", depth=r.base_depth, source="sdbg",
                                  segs=[(f"{g.tag}.{o >> 1}", "+" if o & 1 == 0 else "-") for o in r.path], repeat_fill=rf))
        elif r.status == "simple":
            for u in sorted(c.uids, key=lambda x: -len(c.sdbg.uts[x].path)):
                seq = spell_unitig(c.sdbg, u)
                x = _circ_or_linear(f"c{len(cands)}", seq, c.sdbg.uts[u].depth, p, "sdbg", [(u, 0)],
                                   segs=[(f"{c.sdbg.tag}.{u}", "+")]) if seq else None
                if x is not None:
                    if rf and x.kind in _LINEAR_KINDS and (rf_uids is None or u in rf_uids):   # bridge: dead end into a desert
                        x.reason, x.repeat_fill = bridge_reason(rf), rf
                    cands.append(x)
        elif r.status == "unresolved":
            why = (r.reason or "repeat_conflict") if p.unres_reason_passthrough else "repeat_conflict"
            if rf:
                why = bridge_reason(rf)
            unres.append({"ell": r.ell, "reason": why if rf else r.reason, "n_unresolved": len(r.unresolved), "length": c.total_len if c else 0})
            if c is not None:
                for u in c.uids:
                    seq = spell_unitig(c.sdbg, u)
                    if seq and len(seq) >= p.cand_min_len:
                        cands.append(PathCand(id=f"c{len(cands)}", seq=seq, length=len(seq), steps=[(u, 0)], kind="unresolved_part",
                                              depth=c.sdbg.uts[u].depth, source="sdbg", reason=why,
                                              segs=[(f"{c.sdbg.tag}.{u}", "+")], repeat_fill=rf))
    if reads is not None:
        cands = join_linear(cands, reads, p, workdir)
    return cands, unres


# ------------------------------------------------------------------------------------------------ linear joining (S9 E)
_LINEAR_KINDS = ("linear", "unresolved_part")


def _rc(s: str) -> str:
    return revcomp(s)


def dovetail(a: str, b: str, p: Params):
    """Suffix of a == prefix of b: (overlap length, identity) of the best dovetail, or None. k-mer diagonal vote, then identity."""
    W, k = p.join_overlap_max, p.join_k
    if len(a) < W // 4 or len(b) < p.overlap_min:
        return None
    bw = b[:min(len(b), W)]
    idx: dict = {}
    for j in range(0, len(bw) - k + 1):
        idx.setdefault(bw[j:j + k], []).append(j)
    votes: dict = {}
    base = max(0, len(a) - W)
    for i in range(base, len(a) - k + 1):
        for j in idx.get(a[i:i + k], ()):
            d = i - j
            if d > 0:
                votes[d] = votes.get(d, 0) + 1
    best = None
    for d, v in sorted(votes.items(), key=lambda kv: (-kv[1], kv[0])):
        # an indel shifts the diagonal by a few bp: pool neighbours
        tot = sum(votes.get(d + e, 0) for e in range(-p.ident_slack, p.ident_slack + 1))
        ov = len(a) - d
        if tot < p.join_min_votes or ov < p.overlap_min or ov >= len(b) or ov > W:
            continue
        ident = circ.overlap_identity(a[d:], b[:ov], p)
        if ident >= p.overlap_identity and (best is None or ov > best[0]):
            best = (ov, ident)
        break           # best-voted diagonal only
    return best


def join_linear(cands: list, reads, p: Params, workdir=None) -> list:
    """Join linear fragments (>= join_min_len) by terminal overlap (both strands): a mutual-best, unambiguous dovetail of >= overlap_min bp
    at >= overlap_identity, each seam spanned by >= span_min_reads reads anchored span_anchor bp on both sides. Chains that close
    become circular candidates (kind joined, E1 = overlap; E2 is re-checked by replicons); open chains become one longer linear candidate.
    Fragments with a valid but read-unsupported overlap stay separate and carry reason circ_unverified. reads None -> no joining."""
    lin = [c for c in cands if c.kind in _LINEAR_KINDS and c.length >= p.join_min_len]
    if len(lin) < 1 or reads is None:
        return cands
    seqs = {(i, s): (c.seq if s == 0 else _rc(c.seq)) for i, c in enumerate(lin) for s in (0, 1)}
    out: dict = {x: [] for x in seqs}          # oriented fragment -> [(ov, ident, y)]
    for x, sa in seqs.items():
        for y, sb in seqs.items():
            if x[0] == y[0]:
                continue
            r = dovetail(sa, sb, p)
            if r:
                out[x].append((r[0], r[1], y))
    link: dict = {}
    for x, lst in out.items():
        if not lst:
            continue
        lst.sort(key=lambda t: (-t[0], -t[1], t[2]))
        if len(lst) > 1 and lst[1][0] >= p.conflict_frac * lst[0][0]:
            continue                           # ambiguous partner
        link[x] = lst[0]
    # mutual best: x -> y needs y^1 -> x^1 as its (unique) best
    good: dict = {}
    for x, (ov, ident, y) in link.items():
        t = link.get((y[0], 1 - y[1]))
        if t is not None and t[2] == (x[0], 1 - x[1]):
            good[x] = (ov, ident, y)
    # verify every seam with reads (local reference around the seam)
    verified: dict = {}
    if good:
        refs, meta = {}, {}
        for x, (ov, ident, y) in good.items():
            a, b = seqs[x], seqs[y]
            tail = b[ov:ov + p.span_anchor + 100]
            local = a[max(0, len(a) - ov - p.span_anchor - 100):] + tail
            mid = len(local) - len(tail) - ov // 2
            name = f"s{len(refs)}"
            refs[name], meta[name] = local, (x, mid)
        pf = circ.map_reads(refs, reads, p, workdir=workdir)
        for name, (x, mid) in meta.items():
            reads_ok = {a_.qname for a_ in pf[name] if a_.tstart <= mid - p.span_anchor and a_.tend >= mid + p.span_anchor}
            if len(reads_ok) >= p.span_min_reads:
                verified[x] = good[x]
    unv = {x[0] for x in good if x not in verified}
    for x in unv:
        if lin[x].reason == "":
            lin[x].reason = "circ_unverified"
    # symmetric closure: x->y verified iff y^1->x^1 verified (both were checked independently)
    nxt = {x: v[2] for x, v in verified.items() if (v[2][0], 1 - v[2][1]) in verified}
    used, joined, consumed, k = set(), [], set(), 0
    starts = [x for x in nxt if (x[0], 1 - x[1]) not in nxt]       # no predecessor
    chains = []
    for x in sorted(starts):
        if x[0] in used:
            continue
        ch, cur = [x], x
        used.add(x[0])
        while cur in nxt and nxt[cur][0] not in used:
            cur = nxt[cur]
            ch.append(cur)
            used.add(cur[0])
        chains.append((ch, False))
    for x in sorted(nxt):                                              # closed cycles
        if x[0] in used:
            continue
        ch, cur = [x], x
        used.add(x[0])
        while nxt.get(cur) is not None and nxt[cur][0] not in used:
            cur = nxt[cur]
            ch.append(cur)
            used.add(cur[0])
        chains.append((ch, nxt.get(cur) == x))
    for ch, closed in chains:
        if len(ch) < 2 and not closed:
            continue
        seq = seqs[ch[0]]
        for u, v in zip(ch[:-1], ch[1:]):
            ov = verified[u][0]
            seq += seqs[v][ov:]
        if closed:
            ov = verified[ch[-1]][0]
            seq = seq[:len(seq) - ov]
        ids = [lin[x[0]].id for x in ch]
        dep = sum(lin[x[0]].depth * lin[x[0]].length for x in ch) / max(1, sum(lin[x[0]].length for x in ch))
        kind = "joined" if closed else "linear"
        sg_: list = []
        for x in ch:                                   # x[1] == 1: the fragment takes part reverse-complemented (seqs[(i, 1)] is _rc)
            part = lin[x[0]].segs
            sg_ += part if x[1] == 0 else flip_segs(part)
        joined.append(PathCand(id=f"j{k}", seq=seq, length=len(seq), steps=[(i, x[1]) for i, x in zip(ids, ch)], kind=kind,
                               depth=dep, source="sdbg", segs=sg_))
        k += 1
        consumed.update(lin[x[0]].id for x in ch)
    if not joined:
        return cands
    return [c for c in cands if c.id not in consumed] + joined


def candidates_from_contigs(contigs, p: Params) -> list:
    """contigs: [(id, seq[, depth])]. Tandem multimers are cut to one monomer, terminal overlaps are trimmed; both become
    circular candidates (circularisation by graph-free evidence, E1). Everything else is a linear candidate."""
    out = []
    for t in contigs:
        x = _circ_or_linear(t[0], t[1], t[2] if len(t) > 2 else 0.0, p, "contig")
        if x is not None:
            out.append(x)
    return out


def e1_of(c: PathCand) -> str | None:
    if c.kind in ("ring", "resolved"):
        return "graph"
    if c.kind == "joined":
        return "overlap"
    return c.kind if c.kind in ("tandem", "overlap") else None


def select_best(cands: list) -> PathCand | None:
    """DESIGN 5.5 tie-break between alternative closed paths of one replicon (never decides completeness):
    every connection read-supported (>=2), fewer duplicated genes, more distinct genes, closer to the copy-implied length."""
    if not cands:
        return None
    def key(c):
        return (c.walk_support >= 2, -c.dup_genes, c.uniq_genes, -abs(c.expected_len - c.length) if c.expected_len else 0)
    return max(cands, key=key)


# ------------------------------------------------------------------------------------------------ genes
def annotate_cands(cands: list, p: Params, genes=None, workdir=None) -> None:
    """Fill cand.genes / uniq_genes / dup_genes. genes: optional {cand.id: [GeneHit]} (skips diamond / nhmmer)."""
    if genes is None:
        todo = [c for c in cands if c.length >= p.gene_min_node_len]
        genes = {}
        if todo:
            with tempfile.TemporaryDirectory(prefix="mtasm_rg_", dir=workdir) as td:
                fa = Path(td) / "c.fa"
                write_fasta(fa, [(c.id, c.seq) for c in todo], width=0)
                for h in locate_genes(fa, p, td):
                    genes.setdefault(h.node, []).append(h)
    for c in cands:
        hs = genes.get(c.id, [])
        c.genes = hs
        cnt = Counter(h.gene for h in hs)
        c.uniq_genes, c.dup_genes = len(cnt), sum(1 for n in cnt.values() if n > 1)


# ------------------------------------------------------------------------------------------------ variants
def _add_span(diff, a, b, L):
    n = b - a
    full, a = divmod(a, L)
    full = n // L
    rem = n - full * L
    diff[0] += full
    diff[L] -= full
    if rem:
        s = a % L
        e = s + rem
        if e <= L:
            diff[s] += 1
            diff[e] -= 1
        else:
            diff[s] += 1
            diff[L] -= 1
            diff[0] += 1
            diff[e - L] -= 1


def call_variants(seq: str, pafs: list, p: Params):
    """Minor alleles of one circular replicon from the primary alignments (cs strings). Returns (variants, seq2, isoforms):
    seq2 = seq with SNV positions set to the majority allele (an assembled minority base is corrected, then reported as minor);
    variants: {pos, ref, alt, freq, reads, type} (SNV | DEL | INS | indel | ref_error); isoforms: [{type, pos, len, freq, reads, seq}]
    for structural variants >= sv_min_len with freq >= sv_isoform_freq. Needs >= het_min_reads reads and freq >= het_min."""
    L = len(seq)
    diff = np.zeros(L + 1, np.int64)
    snv: Counter = Counter()
    ind: Counter = Counter()
    for a in pafs:
        _add_span(diff, a.tstart, a.tend, L)
        if "cs" not in a.tags:
            continue
        t = a.tstart
        for op, arg in parse_cs(a.tags["cs"]):
            if op in ("=", ":"):
                t += len(arg) if op == "=" else arg
            elif op == "*":
                snv[(t % L, arg[1])] += 1
                t += 1
            elif op == "-":
                ind[(t % L, "-", len(arg), arg)] += 1
                t += len(arg)
            elif op == "+":
                ind[(t % L, "+", len(arg), arg)] += 1
    cov = np.cumsum(diff[:L])
    seq2 = list(seq)
    alleles: dict = {}
    for (pos, alt), n in snv.items():
        alleles.setdefault(pos, Counter())[alt] += n
    variants = []
    for pos, al in sorted(alleles.items()):
        c = int(cov[pos])
        if c <= 0:
            continue
        al = Counter(al)
        al[seq[pos]] += max(0, c - sum(al.values()))
        cons = al.most_common(1)[0][0]
        seq2[pos] = cons
        for b, n in al.items():
            if b != cons and n >= p.het_min_reads and n / c >= p.het_min:
                variants.append({"pos": pos, "ref": cons, "alt": b, "freq": round(n / c, 3), "reads": n, "type": "SNV"})
    # indels / SVs: merge breakpoints within het_window and similar length
    groups: list = []
    for (pos, kind, ln, s), n in sorted(ind.items()):
        for g_ in groups:
            if g_["kind"] == kind and abs(g_["pos"] - pos) <= p.het_window and abs(g_["len"] - ln) <= max(p.het_window, p.het_sv_len_tol * g_["len"]):
                g_["n"] += n
                break
        else:
            groups.append({"pos": pos, "kind": kind, "len": ln, "n": n, "s": s})
    isoforms = []
    for g_ in groups:
        c = int(cov[g_["pos"]]) or 1
        freq = g_["n"] / c
        if g_["n"] < p.het_min_reads or freq < p.het_min:
            continue
        big = g_["len"] >= p.sv_min_len
        if freq > 0.5 and not big:
            typ = "ref_error"
        else:
            typ = ("DEL" if g_["kind"] == "-" else "INS") if big else "indel"
        variants.append({"pos": g_["pos"], "ref": "", "alt": "", "freq": round(freq, 3), "reads": g_["n"], "type": typ, "len": g_["len"]})
        if big and freq >= p.sv_isoform_freq and freq <= 0.5:
            rot = "".join(seq2[g_["pos"]:] + seq2[:g_["pos"]])
            iso = rot[g_["len"]:] if g_["kind"] == "-" else g_["s"] + rot
            isoforms.append({"type": typ, "pos": g_["pos"], "len": g_["len"], "freq": round(freq, 3), "reads": g_["n"], "seq": iso})
    variants.sort(key=lambda v: (v["pos"], v["type"]))
    return variants, "".join(seq2), isoforms


# ------------------------------------------------------------------------------------------------ replicons
def unique_depth(pafs: list, L: int, circular: bool, p: Params) -> float:
    """Mean read depth over positions that are not shared with another candidate. A position is shared when most of its aligned
    reads have mapq < depth_min_mapq (identical copies, e.g. a control region on several rings: minimap2 splits them arbitrarily).
    Falls back to all positions when everything is shared."""
    if not pafs:
        return 0.0
    tot, amb = np.zeros(L + 1, np.int64), np.zeros(L + 1, np.int64)
    for a in pafs:
        if circular:
            _add_span(tot, a.tstart, a.tend, L)
            if a.mapq < p.depth_min_mapq:
                _add_span(amb, a.tstart, a.tend, L)
        else:
            tot[a.tstart] += 1
            tot[min(a.tend, L)] -= 1
            if a.mapq < p.depth_min_mapq:
                amb[a.tstart] += 1
                amb[min(a.tend, L)] -= 1
    t, m = np.cumsum(tot[:L]), np.cumsum(amb[:L])
    keep = (t > 0) & (m * 2 < t)
    if keep.sum() >= 0.1 * L:
        return float(t[keep].mean())
    return float(t.mean())


def _verdict(r: Replicon) -> None:
    ev = r.circ
    if ev.circular == "yes" and r.repcheck in ("ok", "none", "unchecked") and not ev.conflict:
        r.verdict, r.reason = "circle", ""
    elif r.repcheck in ("conflict", "unresolved"):
        r.verdict, r.reason = "partial", "repeat_conflict"
    elif ev.circular in ("unverified", "annotated"):
        r.verdict, r.reason = "partial", "circ_unverified" if ev.circular == "unverified" else "annotated_only"
    else:
        r.verdict, r.reason = "partial", "circ_hint" if ev.circular == "hint" else "circ_unverified"


def _shared_ring(gl: list, mt: list, p: Params, workdir=None):
    """Gene-less ring -> the mt ring it shares >= minicircle_shared_len bp at >= minicircle_shared_identity with (or None)."""
    if not gl or not mt:
        return {}
    pf = circ.map_reads({r.id: r.best.seq for r in mt}, [c.seq for c in gl], p, preset="asm5", workdir=workdir)
    best: dict = {}
    for rid, lst in pf.items():
        for a in lst:
            if a.alen >= p.minicircle_shared_len and a.identity >= p.minicircle_shared_identity:
                i = int(a.qname[1:])
                if i not in best or a.alen > best[i][1]:
                    best[i] = (rid, a.alen)
    return {gl[i].id: rid for i, (rid, _) in best.items()}


def _hits(lin: list, refs: dict, p: Params, workdir=None) -> dict:
    """{(index in lin, ref id, strand): [Paf]} of alignments at >= redundant_identity (asm5, primary alignments only)."""
    pf = circ.map_reads(refs, [c.seq for c in lin], p, preset="asm5", workdir=workdir)
    hits: dict = {}
    for rid, lst in pf.items():
        for a in lst:
            if a.identity >= p.redundant_identity:
                hits.setdefault((int(a.qname[1:]), rid, a.strand), []).append(a)
    return hits


def _union_bp(iv) -> int:
    """Length of the union of half-open intervals."""
    tot, end = 0, -1
    for s0, e0 in sorted(iv):
        s0 = max(s0, end)
        if e0 > s0:
            tot += e0 - s0
            end = e0
    return tot


def _containment(lin: list, refs: dict, p: Params, workdir=None) -> dict:
    """{(index in lin, ref id, strand): query bp aligned at >= redundant_identity} (asm5, primary alignments only)."""
    return {key: _union_bp([(a.qstart, a.qend) for a in al]) for key, al in _hits(lin, refs, p, workdir).items()}


def _end_credit(al: list, p: Params) -> list:
    """Query intervals of one (query, linear host, strand): the alignments plus each query flank of <= overlap_max bp that runs
    off a host end (its outermost alignment ends <= redundant_end_slack bp from that end). REVIEW_partial3_impl MED-2: a branch
    unitig shares the host's terminal bases and then continues a few hundred bp (Haliclystus ERR6897437 c2: 1,992 bp on the
    host start + 248 bp beyond)."""
    iv = [(a.qstart, a.qend) for a in al]
    first, last = min(al, key=lambda a: a.qstart), max(al, key=lambda a: a.qend)
    d0 = first.tstart if first.strand == "+" else first.tlen - first.tend        # host end next to the query start
    d1 = last.tlen - last.tend if last.strand == "+" else last.tstart            # host end next to the query end
    if 0 < first.qstart <= p.overlap_max and d0 <= p.redundant_end_slack:
        iv.append((0, first.qstart))
    if 0 < last.qlen - last.qend <= p.overlap_max and d1 <= p.redundant_end_slack:
        iv.append((last.qend, last.qlen))
    return iv


def _foldback(plus: list, minus: list, p: Params) -> bool:
    """The + and - alignments to one host cover the query head to tail (a hairpin / fold-back branch, Haliclystus ERR6897438
    c0 / c2): their query spans are not nested and meet or overlap (gap <= redundant_end_slack)."""
    a = (min(x.qstart for x in plus), max(x.qend for x in plus))
    b = (min(x.qstart for x in minus), max(x.qend for x in minus))
    a, b = sorted((a, b))
    return a[0] < b[0] and a[1] < b[1] and b[0] - a[1] <= p.redundant_end_slack


def _redundant(lin: list, rings: list, p: Params, workdir=None) -> set:
    """Ids of linear candidates contained in an mt ring: aligned (asm5, doubled ring) fraction >= redundant_cov at >= redundant_identity.
    Phase 1 #2 (REVIEW_arch_codex HIGH 2): the fraction is counted per (ring, strand), never summed across rings: a linear piece
    whose halves match two different rings is contained in neither and is kept."""
    if not lin or not rings:
        return set()
    cov = _containment(lin, {r.id: r.best.seq * 2 for r in rings}, p, workdir)
    return {lin[i].id for (i, _, _), tot in cov.items() if tot >= p.redundant_cov * lin[i].length}


def _redundant_linear(lin: list, p: Params, workdir=None) -> dict:
    """partial3 A (ROOTCAUSE_partial3_opus.md 2, fix 2): {id: host id} of linear candidates contained in a kept linear one.
    Longest first (ties: deeper first); a candidate is redundant when >= redundant_cov of it aligns at >= redundant_identity
    to one kept host on one strand (not doubled: the host is linear) and its depth is below the host's; otherwise it is
    kept and may host shorter ones. REVIEW_partial3_impl MED-2: a flank of <= overlap_max bp running off a host end counts as
    covered (_end_credit), and the two strands are summed only for a head-to-tail fold-back (_foldback). Each host is mapped alone (map_reads keeps primary alignments only, so a candidate never
    competes with itself). Rings are not touched (_redundant handles containment in mt rings)."""
    out: dict = {}
    if len(lin) < 2:
        return out
    order = sorted(lin, key=lambda c: (-c.length, -c.depth, c.id))
    for k, h in enumerate(order):
        if h.id in out:
            continue
        q = [c for c in order[k + 1:] if c.id not in out and c.depth < h.depth]
        if not q:
            continue
        hits = _hits(q, {h.id: h.seq}, p, workdir)
        for i, c in enumerate(q):
            plus, minus = hits.get((i, h.id, "+")), hits.get((i, h.id, "-"))
            ext = {s: _end_credit(al, p) for s, al in (("+", plus), ("-", minus)) if al}
            tots = [_union_bp(iv) for iv in ext.values()]
            if plus and minus and _foldback(plus, minus, p):
                tots.append(_union_bp(ext["+"] + ext["-"]))
            if tots and max(tots) >= p.redundant_cov * c.length:
                out.setdefault(c.id, h.id)
    return out


def itr_check_on(p: Params) -> bool:
    """ITR span count (DESIGN_repeat_span 7); repeat_mask=off is the pre-repeat-span behaviour, so it is off there too."""
    return bool(p.itr_span_check) and p.repeat_mask != "off"


def linear_reason(lin: str, cand: str | None) -> str:
    """Replicon reason of a linear mt candidate: the candidate's own reason (unresolved_part: repeat_conflict; unjoined
    fragment: circ_unverified; bridge: repeat_unspanned | repeat_masked_broken) over linear_class, except that a bridge
    diagnosis never replaces linear_molecule (repeat-span review MED-3)."""
    if not cand or (lin == "linear_molecule" and cand in BRIDGE_REASONS):
        return lin
    return cand


def replicons(cands: list, reads, p: Params | None = None, genes=None, workdir=None, unresolved=None) -> RepliconSet:
    """cands -> RepliconSet. reads: path | list[str] | None (function B without --reads: depth from cand.depth, E2 / repcheck
    unchecked, linear classes become linear_or_broken)."""
    p = p or Params()
    annotate_cands(cands, p, genes, workdir)
    rs = RepliconSet(unresolved=list(unresolved or []))
    mt = [c for c in cands if c.genes]
    gl = [c for c in cands if not c.genes and e1_of(c)]        # gene-less rings: minicircle / unassigned
    use = mt + gl
    rl = circ._reads_list(reads) if reads is not None else None
    pad = circ.pad_for(rl, p) if rl else 0
    refs = {}
    for c in use:
        refs[c.id] = circ.ext_seq(c.seq, pad) if e1_of(c) else c.seq
    pafs = circ.map_reads(refs, reads, p, workdir=workdir) if rl else None
    # depth
    for c in use:
        if pafs is not None:
            c.depth = unique_depth(pafs[c.id], c.length, bool(e1_of(c)), p)
    dmax = max([c.depth for c in mt] or [0.0])
    rs.depth_max = dmax

    def build(c: PathCand, role="mt") -> Replicon:
        r = Replicon(id=c.id, best=c, role=role, depth=c.depth, rel_copy=(c.depth / dmax if dmax else 0.0))
        c.rel_copy = r.rel_copy
        r.gene_completeness = summarize(c.genes, p) if c.genes else {}
        pf = pafs[c.id] if pafs is not None else None
        if e1_of(c):
            r.circ = circ.circ_evidence(c.seq, pf, p, e1=e1_of(c), ext_len=len(refs[c.id]))
            rc = repeat_check(c.length, c.repeats, pf, p)
            r.repcheck = rc.status
            if pf:
                v, seq2, iso = call_variants(c.seq, pf, p)
                r.variants = v
                c.seq = seq2
                for k, x in enumerate(iso):
                    r.isoforms.append(PathCand(id=f"{c.id}.iso{k + 1}", seq=x["seq"], length=len(x["seq"]), kind="isoform",
                                               depth=c.depth * x["freq"], source=c.source))
            _verdict(r)
        else:
            extension = None
            if pf is not None and rl:
                total = {"left": 0, "right": 0}
                stale = False
                for _ in range(max(1, p.terminal_ext_rounds)):          # T16e S3: extend -> re-map until unchanged
                    extended, extension = circ.extend_terminals(c.seq, pf, rl, p)
                    for k in total:
                        total[k] += extension[k]["length"]
                        extension[k]["total_length"] = total[k]
                    stale = extended != c.seq
                    if not stale:
                        break
                    c.seq, c.length = extended, len(extended)
                    # Re-map to the extended linear target: end classification,
                    # local depth and diagnostics must use its new coordinates.
                    pf = circ.map_reads({c.id: c.seq}, rl, p, workdir=workdir)[c.id]
                    c.depth = unique_depth(pf, c.length, False, p)
                    r.depth = c.depth
                if stale:
                    # Round limit hit: the last stats describe the pre-extension end.  F4 must judge the
                    # final sequence, so re-collect end evidence on it (diagnosis only, not applied).
                    _, extension = circ.extend_terminals(c.seq, pf, rl, p)
                    for k in total:
                        extension[k]["total_length"] = total[k]
            r.circ = circ.circ_evidence(c.seq, None, p)
            r.reason, r.end_pileup = circ.linear_class(c.length, pf, r.circ, p, seq=c.seq)
            if itr_check_on(p) and r.circ.inverted_terminal and rl:   # DESIGN_repeat_span 7: diagnosis only
                from mtasm.sdbg.bridge import itr_end_span
                r.circ.itr_span = itr_end_span(c.seq, r.circ.inverted_terminal, rl, p)
            r.reason = linear_reason(r.reason, c.reason)
            # F4 is diagnostic after linear_class.  In particular it can
            # never re-label a genuine linear_molecule (F5).
            # T16e S4: both ends at the read limit (no spanning / beyond read, pile below the linear_molecule
            # threshold) -> terminal_lowcx (reads stop in a repeat: repeat_unspanned) or terminal_dropout
            # (read molecules end there: reason stays broken, recorded in repeat_fill -> variants.tsv).
            if r.reason in ("broken", "linear_or_broken"):
                piles = dict(zip(("left", "right"), r.end_pileup or (0, 0)))
                thr = circ.end_pile_threshold(c.length, pf or [], p)
                low = circ.terminal_end_evidence(c.seq, pf or [], p, extension, piles, thr)
                if low is not None:
                    if low["kind"] == "terminal_lowcx":
                        r.reason = "repeat_unspanned"
                    c.repeat_fill.append(low)
            r.verdict = "partial"
        return r

    for c in mt:
        if e1_of(c):
            rs.replicons.append(build(c))
    ring_mt = [r for r in rs.replicons]
    lin_c = [c for c in mt if not e1_of(c)]
    red = _redundant(lin_c, [r for r in ring_mt if r.verdict == "circle"], p, workdir)     # S9 F
    if p.redundant_linear:                                                                  # partial3 A
        red |= set(_redundant_linear([c for c in lin_c if c.id not in red], p, workdir))
    for c in lin_c:
        if c.id in red:
            r = build(c, "redundant")
            r.verdict, r.reason = "excluded", "redundant"
            rs.redundant.append(r)
        else:
            rs.linears.append(build(c))
    link = _shared_ring(gl, ring_mt, p, workdir)
    dep = {r.id: r.depth for r in ring_mt}
    lo, hi = p.minicircle_depth_range
    for c in gl:
        host = link.get(c.id)
        ok = host is not None and (not dep[host] or not c.depth or lo <= c.depth / dep[host] <= hi)
        if ok:
            r = build(c, "minicircle")
            r.shared_with = host
            rs.replicons.append(r)
        else:
            r = build(c, "unassigned_circle")
            r.verdict, r.reason = "excluded", "unassigned_circle"
            rs.unassigned.append(r)
    rs.replicons.sort(key=lambda r: -r.depth)
    return rs
