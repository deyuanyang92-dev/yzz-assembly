"""S6 circularity evidence (DESIGN 5.6): self-overlap / tandem period (E1), read spans over the junction (E2),
read mapping helpers shared with paths.py / repcheck.py, and the end pile-up used to tell linear molecules from broken ones.

E1: graph ring, terminal overlap 50-999 bp (identity >= 0.99, not low complexity), tandem period (copies >= 1.3, identity >= 0.99).
E2: reads mapped to seq + (pad copy of seq); a read counts when it is anchored >= span_anchor bp on both sides of a junction.
The junction is wherever the candidate happens to start, so the count is computed on any rotation (rotation invariant up to
coverage noise). Every threshold lives in config.Params.
"""
from __future__ import annotations
import tempfile
from collections import Counter, OrderedDict
from dataclasses import dataclass, replace as dc_replace
from pathlib import Path
import numpy as np
from mtasm import tools
from mtasm.config import Params
from mtasm.model import CircEvidence
from mtasm.io.fastx import read_fastx, revcomp, write_fasta
from mtasm.io.paf import Paf, read_paf
# moved to the layer-neutral mtasm.seqov (same objects, re-exported so old imports keep working)
from mtasm.seqov import itr_extent, SelfOv, _overlap_aln, _overlap_aln_window, distinct4_frac, inverted_terminal, is_low_complexity, overlap_identity  # noqa: F401


# ------------------------------------------------------------------------------------------------ self overlap
def _shift_candidates(seq: str, p: Params) -> list:
    L, k = len(seq), p.anchor_k
    if L < 2 * k + p.overlap_min:
        return []
    idx: dict = {}
    for i in range(L - k + 1):
        idx.setdefault(seq[i:i + k], []).append(i)
    votes: Counter = Counter()
    for o in range(0, min(p.anchor_span, L - k), p.anchor_step):
        occ = idx.get(seq[o:o + k], ())
        if len(occ) > 50:
            continue
        for q in occ:
            if q > o:
                votes[q - o] += 1
    out, cur = [], []
    for sh in sorted(votes):
        if cur and sh - cur[-1] > p.self_shift_merge:
            out.append(cur)
            cur = []
        cur.append(sh)
    if cur:
        out.append(cur)
    res = []
    for grp in out:
        tot = sum(votes[x] for x in grp)
        if tot >= p.anchor_min_votes:
            res.append(max(grp, key=lambda x: votes[x]))
    return res


_SO_CACHE: "OrderedDict" = OrderedDict()   # (seq, all Params values) -> list[SelfOv]; pure function, so safe to reuse
_SO_CACHE_MAX = 4                                # a 500 kb sequence is ~0.5 MB as a key; keep only the latest few


def self_overlaps(seq: str, p: Params) -> list:
    """All shifts (ascending) with enough k-mer votes, each with identity of the implied overlap. Cached by (seq, Params values):
    circ_evidence, tandem_cut, terminal_overlap, weak_overlap and decide.is_dimer all ask for the same sequence (PERF 5b)."""
    try:
        key = (seq, tuple(vars(p).values()))
        hash(key)
    except TypeError:
        return _self_overlaps(seq, p)
    hit = _SO_CACHE.get(key)
    if hit is None:
        hit = _self_overlaps(seq, p)
        _SO_CACHE[key] = hit
        while len(_SO_CACHE) > _SO_CACHE_MAX:
            _SO_CACHE.popitem(last=False)
    else:
        _SO_CACHE.move_to_end(key)
    return [dc_replace(o) for o in hit]


def _self_overlaps(seq: str, p: Params) -> list:
    L = len(seq)
    out = []
    min_shift = max(2 * p.ident_slack + 1, 100)
    for sh in _shift_candidates(seq, p):
        # BUG B: periodic low-complexity sequence used to produce 1--2 bp
        # pseudo-rings: these tiny shifts are alignment-slack artefacts, not
        # biological monomers.  It is also unsafe to correct the voted
        # diagonal by more than the shift below, hence the ident_slack bound.
        if sh < min_shift:
            continue
        ov = L - sh
        if ov < p.hint_min_overlap:
            continue
        ident, d0 = _overlap_aln(seq[sh:], seq[:ov], p)
        if d0 and min_shift <= sh - d0 < L and getattr(p, "ident_indel_penalty", True):
            # R7 H4: the most-voted diagonal can sit past an indel inside the anchor span; the cut is where the second copy
            # of seq[0] starts (first window's offset), not the voted diagonal
            sh2 = sh - d0
            i2 = overlap_identity(seq[sh2:], seq[:L - sh2], p)
            if i2 >= ident:
                sh, ov, ident = sh2, L - sh2, i2
        out.append(SelfOv(sh, ov, ident, L / sh, is_low_complexity(seq[:min(ov, 2000)], p)))
    return out


def terminal_overlap(seq: str, p: Params) -> SelfOv | None:
    """Direct repeat between the two ends: overlap >= overlap_min, fewer than tandem_min_copies copies (L/shift; at or above
    that it is tandem_cut's), identity >= overlap_identity, not low complexity. R6: no upper bp bound any more (overlap_max
    999 missed the 1-5 kb end overlaps of hifiasm / oatk unitigs); overlap_max now only bounds the H4 inverted_terminal scan."""
    for o in self_overlaps(seq, p):
        if p.overlap_min <= o.ov and o.copies < p.tandem_min_copies and o.identity >= p.overlap_identity \
                and not o.low_complexity and not _junction_tandem(seq, o.ov, p):
            return o
    return None


def _junction_tandem(seq: str, ov: int, p: Params) -> bool:
    """R6 self-review: the end overlap is one unit of a tandem array that straddles the start/end (the unit is repeated
    right next to itself inside the sequence: seq[ov:2ov] ~ seq[:ov] or seq[L-2ov:L-ov] ~ seq[L-ov:]). Cutting it would
    drop a real repeat copy, so such an overlap is not trusted (a 2-copy array split across the junction stays undetectable)."""
    L = len(seq)
    if 3 * ov > L:
        return False
    return overlap_identity(seq[ov:2 * ov], seq[:ov], p) >= p.overlap_identity or \
        overlap_identity(seq[L - 2 * ov:L - ov], seq[L - ov:], p) >= p.overlap_identity


@dataclass
class Tandem:
    period: int
    copies: float
    identity: float
    seq: str            # one monomer (seq[:period])


def tandem_cut(seq: str, p: Params) -> Tandem | None:
    """Smallest period P with L/P >= tandem_min_copies and overlap identity >= tandem_identity; the monomer is seq[:P]."""
    for o in self_overlaps(seq, p):
        if o.copies >= p.tandem_min_copies and o.identity >= p.tandem_identity and not o.low_complexity:
            return Tandem(o.shift, o.copies, o.identity, seq[:o.shift])
    return None


def weak_overlap(seq: str, p: Params) -> SelfOv | None:
    """Best overlap that fails the strict tests (<50 bp, <99%, 1.0-1.3 copies...) but still hints at a circle."""
    c = [o for o in self_overlaps(seq, p) if o.identity >= p.hint_min_identity and not o.low_complexity]
    return max(c, key=lambda o: o.ov) if c else None


def circularize(seq: str, p: Params):
    """(cut_seq, method, SelfOv|Tandem|None): tandem monomer, or the sequence without its terminal overlap, or unchanged."""
    td = tandem_cut(seq, p)
    if td is not None:
        return td.seq, "tandem", td
    to = terminal_overlap(seq, p)
    if to is not None:
        return seq[:to.shift], "overlap", to
    return seq, "", None


# ------------------------------------------------------------------------------------------------ mapping
def _reads_list(reads) -> list:
    if isinstance(reads, (str, Path)):
        return [(r.name, r.seq) for r in read_fastx(reads)]
    out = []
    for i, r in enumerate(reads):
        out.append((f"r{i}", r) if isinstance(r, str) else (r.name, r.seq) if hasattr(r, "name") else tuple(r))
    return out


def ext_seq(seq: str, pad: int) -> str:
    n = len(seq)
    return (seq * (pad // n + 2))[:n + pad]


def pad_for(reads_l: list, p: Params) -> int:
    return max(p.rotate_pad, max((len(s) for _, s in reads_l), default=0))


def map_reads(refs: dict, reads, p: Params, preset: str | None = None, workdir=None, secondary: bool = False) -> dict:
    """minimap2 (cs=short, primary only). refs: name -> sequence mapped as given (callers pass ext_seq for circles).
    reads: path | list[str] | list[Rec]. secondary=True also returns the secondary alignments (tag tp:A:S; polish.assign_reads uses them to
    see a read's score on every reference). Returns {ref_name: [Paf]}."""
    rl = _reads_list(reads)
    out: dict = {k: [] for k in refs}
    if not rl or not refs:
        return out
    with tempfile.TemporaryDirectory(prefix="mtasm_map_", dir=workdir) as td:
        td = Path(td)
        write_fasta(td / "ref.fa", list(refs.items()), width=0)
        write_fasta(td / "reads.fa", rl, width=0)
        with open(td / "o.paf", "wb") as fh:
            tools.run(["minimap2", "-x", preset or p.map_preset, "-c", "--cs", "--secondary=yes" if secondary else "--secondary=no", "-t", p.threads,
                       td / "ref.fa", td / "reads.fa"], log=td / "log", stdout=fh)
        for a in read_paf(td / "o.paf"):
            if secondary or a.tags.get("tp", "P") == "P":
                out[a.tname].append(a)
    return out


def left_overhang(a: Paf) -> int:
    return a.qstart if a.strand == "+" else a.qlen - a.qend


def right_overhang(a: Paf) -> int:
    return a.qlen - a.qend if a.strand == "+" else a.qstart


def aligned_depth(pafs: list, length: int) -> float:
    return sum(a.qend - a.qstart for a in pafs) / max(1, length)


# ------------------------------------------------------------------------------------------------ E2
def junction_stats(pafs: list, L: int, ext_len: int, p: Params) -> dict:
    """Reads anchored on both sides of a junction (k*L, k >= 1), reads clipped at a junction (overhang >= clip_min)."""
    span, cl, cr = set(), set(), set()
    w = p.clip_window
    for a in pafs:
        j = L
        while j < ext_len:
            if a.tstart + p.span_anchor <= j <= a.tend - p.span_anchor:
                span.add(a.qname)
            else:
                if abs(a.tend - j) <= w and right_overhang(a) >= p.clip_min and a.tend < ext_len - w:
                    cr.add(a.qname)
                if abs(a.tstart - j) <= w and left_overhang(a) >= p.clip_min:
                    cl.add(a.qname)
            j += L
    clipped = (cl | cr) - span
    return {"span": len(span), "clipped": len(clipped), "clip_left": len(cl - span), "clip_right": len(cr - span)}


def circ_evidence(seq: str, pafs: list | None, p: Params, e1: str | None = None, declared: bool = False,
                  ext_len: int | None = None) -> CircEvidence:
    """Evidence and DESIGN 5.6 verdict for one replicon. e1: "graph" | "overlap" | "tandem" when the caller already knows
    (and has cut the sequence accordingly); None = detect on seq. pafs: primary alignments to ext_seq(seq, pad), None = no reads."""
    ev = CircEvidence()
    weak = None
    if e1 is None:
        td = tandem_cut(seq, p)
        to = None if td else terminal_overlap(seq, p)
        if td:
            e1, ev.period, ev.copies, ev.identity, ev.overlap = "tandem", td.period, td.copies, td.identity, len(seq) - td.period
        elif to:
            e1, ev.overlap, ev.identity = "overlap", to.ov, to.identity
        else:
            weak = weak_overlap(seq, p)
            if weak:
                ev.overlap, ev.identity, ev.copies = weak.ov, weak.identity, weak.copies
    ev.graph = e1 in ("graph", "overlap", "tandem")
    ev.method = e1 or ""
    hint = weak is not None
    if pafs is not None:
        st = junction_stats(pafs, len(seq), ext_len or len(seq) + p.rotate_pad, p)
        ev.span_reads, ev.clipped = st["span"], st["clipped"]
        ev.conflict = st["clipped"] >= p.span_min_reads and st["clipped"] / max(1, st["clipped"] + st["span"]) >= p.clip_conflict_frac
        hint = hint or ev.span_reads >= p.span_min_reads or (st["clip_left"] >= 1 and st["clip_right"] >= 1)
        if ev.graph:
            ev.circular = "yes" if ev.span_reads >= p.span_min_reads and not ev.conflict else "unverified"
        else:
            ev.circular = "hint" if hint else "no"
    else:
        if ev.graph:
            ev.circular = "yes"
        elif declared:
            ev.circular, ev.method = "annotated", "annotated"
        else:
            ev.circular = "hint" if hint else "no"
    return ev


# ------------------------------------------------------------------------------------------------ linear ends
def _best_cluster(vals: list, win: int):
    vals = sorted(vals)
    best, bi, j = 0, None, 0
    for i, v in enumerate(vals):
        while vals[j] < v - win:
            j += 1
        if i - j + 1 > best:
            best, bi = i - j + 1, (v - win, v)
    return best, bi


def end_pileup(L: int, pafs: list, p: Params) -> dict:
    """Read ends piling up at the two ends of a linear candidate. A read's implied end = alignment end +/- its overhang;
    pile-up = most implied ends within +-end_pileup_window; cross = reads running >= clip_min past the end outside the pile-up."""
    left, right = [], []
    for a in pafs:
        if a.tstart <= p.end_zone:
            left.append((a.tstart - left_overhang(a), left_overhang(a)))
        if a.tend >= L - p.end_zone:
            right.append((a.tend + right_overhang(a), right_overhang(a)))
    res = {}
    for name, lst in (("left", left), ("right", right)):
        n, rng = _best_cluster([x for x, _ in lst], 2 * p.end_pileup_window)
        cross = sum(1 for x, ov in lst if ov >= p.clip_min and not (rng and rng[0] <= x <= rng[1]))
        res[name] = {"pile": n, "cross": cross}
    return res


def _lowcx_kmer(s: str, p: Params) -> bool:
    """The same distinct-3-mer rule used by the masked sDBG, without making
    the layer-neutral circularity module depend on sdbg internals."""
    k = p.sync_k
    if len(s) < k or k < 3:
        return False
    x = s[-k:].upper()
    return len({x[i:i + 3] for i in range(len(x) - 2)}) <= p.lowcx_max_3mers


def _consensus_extension(tails: list[str], p: Params) -> tuple[str, dict]:
    """Column vote over endpoint-outward read tails (F3)."""
    out, low_run, low_start, min_agree = [], 0, None, 1.0
    for col in range(max((len(x) for x in tails), default=0)):
        bases = [x[col].upper() for x in tails if col < len(x) and x[col].upper() in "ACGT"]
        if len(bases) < 2:
            break
        base, n = Counter(bases).most_common(1)[0]
        agree = n / len(bases)
        if agree < 0.6:
            break
        out.append(base)
        min_agree = min(min_agree, agree)
        if _lowcx_kmer("".join(out), p):
            if not low_run:
                low_start = len(out) - p.sync_k
            low_run = max(p.sync_k, low_run + 1) if low_run else p.sync_k
        else:
            low_run = 0
            low_start = None
        if low_run >= p.terminal_lowcx_run:
            break
    seq = "".join(out)
    return seq, {"reads": len(tails), "agreement": round(min_agree if seq else 0.0, 3),
                 "low_complexity": low_run >= p.terminal_lowcx_run,
                 "stopped_lowcx": low_run >= p.terminal_lowcx_run, "length": len(seq),
                 "lowcx_start": low_start, "spanning_reads": 0}


TERMINAL_REANCHOR_LEN = 300     # F4 S2: sequence after a tail's lowcx run that must re-anchor ...
TERMINAL_OPPOSITE_LEN = 2000    # ... on this terminal interval of the opposite contig end


def _reanchors(seg: str, target: str, p: Params) -> bool:
    """seg (forward orientation) shares >= anchor_min_votes anchor_k-mers (either strand) with target."""
    k = p.anchor_k
    if len(seg) < k or len(target) < k:
        return False
    km = {target[i:i + k].upper() for i in range(len(target) - k + 1)}
    km |= {revcomp(x) for x in list(km)}
    s = seg.upper()
    return sum(1 for i in range(len(s) - k + 1) if s[i:i + k] in km) >= p.anchor_min_votes


def _tail_spans_lowcx(tail: str, p: Params, opposite: str = "", left: bool = False) -> bool:
    """F4 S2: a tail spans a terminal repeat only when, after a lowcx run >= terminal_lowcx_run, its next
    TERMINAL_REANCHOR_LEN bp re-anchor on ``opposite`` (the opposite terminal 2 kb of the contig: a ring continues
    there).  A chimera / NUMT tail that leaves the repeat into foreign sequence does not span.  Left tails are
    endpoint-outward (reversed), so they are un-reversed before the anchor test."""
    run = 0
    for end in range(p.sync_k, len(tail) + 1):
        if _lowcx_kmer(tail[:end], p):
            run = max(p.sync_k, run + 1) if run else p.sync_k
        else:
            if run >= p.terminal_lowcx_run:
                seg = tail[end - p.sync_k:end - p.sync_k + TERMINAL_REANCHOR_LEN]
                return _reanchors(seg[::-1] if left else seg, opposite, p)
            run = 0
    return False


def extend_terminals(seq: str, pafs: list, reads, p: Params) -> tuple[str, dict]:
    """Extend both dead ends of a linear sequence from aligned read overhangs (F3, T16e S1).

    Only alignments reaching within ``clip_window`` of an end vote; their tail is registered to the end by removing the
    alignment offset (left: tstart, right: L - tend), and any overhang >= ``terminal_min_overhang`` is used.  Alignments
    ending deeper (<= terminal_align_window) with an overhang >= clip_min are counted as ``clipped_reads``, never voted
    (chimeras / NUMT junctions).  Tails are endpoint-outward so one column voter handles both ends.
    Per-end stats add: clipped_reads, beyond (tails >= clip_min past the consensus; beyond_short: 21 bp .. clip_min),
    enter_lowcx (tails whose first sync_k window
    past the consensus end is low complexity) and spanning_reads (S2: lowcx run then re-anchor on the opposite end).
    """
    rl = dict(_reads_list(reads))
    L = len(seq)
    tails = {"left": [], "right": []}
    clipped = {"left": 0, "right": 0}
    for a in pafs or []:
        raw = rl.get(a.qname)
        if raw is None:
            continue
        q = raw if a.strand == "+" else revcomp(raw)
        qs, qe = (a.qstart, a.qend) if a.strand == "+" else (a.qlen - a.qend, a.qlen - a.qstart)
        if a.tstart <= p.terminal_align_window and qs > 0:
            if a.tstart <= p.clip_window:
                t = q[:qs][::-1][a.tstart:]
                if len(t) >= p.terminal_min_overhang:
                    tails["left"].append(t)
            elif qs >= p.clip_min:
                clipped["left"] += 1
        if a.tend >= L - p.terminal_align_window and len(q) - qe > 0:
            if a.tend >= L - p.clip_window:
                t = q[qe:][L - a.tend:]
                if len(t) >= p.terminal_min_overhang:
                    tails["right"].append(t)
            elif len(q) - qe >= p.clip_min:
                clipped["right"] += 1
    left, ls = _consensus_extension(tails["left"], p)
    right, rs = _consensus_extension(tails["right"], p)
    opp = {"left": seq[-TERMINAL_OPPOSITE_LEN:], "right": seq[:TERMINAL_OPPOSITE_LEN]}
    for k, st, ext in (("left", ls, left), ("right", rs, right)):
        st["spanning_reads"] = sum(_tail_spans_lowcx(t, p, opp[k], k == "left") for t in tails[k])
        st["clipped_reads"] = clipped[k]
        # beyond: tails running >= clip_min past the consensus (a real continuation, the overhang notion of
        # linear_class); shorter disagreeing leftovers (untrimmed PCR primer / adapter, ragged molecule ends:
        # ERR13725951 21-43 bp, docs/ISSUES_t16e.md T16e-1) are only counted as beyond_short.
        st["beyond"] = sum(1 for t in tails[k] if len(t) - len(ext) >= p.clip_min)
        st["beyond_short"] = sum(1 for t in tails[k] if 20 < len(t) - len(ext) < p.clip_min)
        st["enter_lowcx"] = sum(1 for t in tails[k]
                                if len(t) >= len(ext) + p.sync_k and _lowcx_kmer(t[:len(ext) + p.sync_k], p))
    return left[::-1] + seq + right, {"left": ls, "right": rs}


def _motif(s: str) -> str:
    s = s.upper()
    for n in range(1, min(12, len(s)) + 1):
        m = s[:n]
        if sum(c == m[i % n] for i, c in enumerate(s)) / max(1, len(s)) >= 0.8:
            return m
    return ""


def _terminal_histogram(L: int, pafs: list, p: Params) -> dict:
    hist = {"left": Counter(), "right": Counter()}
    for a in pafs or []:
        if a.tstart <= p.terminal_align_window:
            hist["left"][a.tstart - left_overhang(a)] += 1
        if a.tend >= L - p.terminal_align_window:
            hist["right"][a.tend + right_overhang(a)] += 1
    return {k: {str(x): n for x, n in sorted(v.items())} for k, v in hist.items()}


def _trailing_lowcx_run(s: str, p: Params) -> int:
    """Length (bp) of the low-complexity run at the 3' end of s (0 when the last sync_k window is not lowcx)."""
    n = 0
    for end in range(len(s), p.sync_k - 1, -1):
        if not _lowcx_kmer(s[:end], p):
            break
        n += 1
    return n + p.sync_k - 1 if n else 0


def end_pile_threshold(L: int, pafs: list, p: Params) -> float:
    """The linear_molecule end pile-up threshold of linear_class (global, without the lowcx-tip raise)."""
    return max(p.end_pileup_min, p.end_pileup_frac * aligned_depth(pafs or [], L))


def terminal_end_evidence(seq: str, pafs: list, p: Params, extension: dict | None, piles: dict, thr: float) -> dict | None:
    """F4 (T16e S4): both ends extended to the read limit and no read past either end -- per end spanning == 0
    (S2 re-anchor definition), < 2 tails beyond the consensus and an end pile below the linear_molecule threshold.
    kind terminal_lowcx when an end's tip has a trailing lowcx run >= 2 * sync_k or >= 2 tails enter lowcx just past
    the end (reads stop inside a repeat); otherwise terminal_dropout (read molecules simply end there, e.g. a PCR
    dropout).  None when any end has read support past it or a pile-up (a linear_molecule is never re-labelled)."""
    ext = extension or {}
    ends = {}
    for k in ("left", "right"):
        st = ext.get(k, {})
        tip = seq[:p.terminal_lowcx_run] if k == "left" else seq[-p.terminal_lowcx_run:]
        ends[k] = {"ext": st.get("total_length", st.get("length", 0)), "pile": (piles or {}).get(k, 0),
                   "beyond": st.get("beyond", 0), "beyond_short": st.get("beyond_short", 0),
                   "spanning": st.get("spanning_reads", 0),
                   "clipped": st.get("clipped_reads", 0), "enter_lowcx": st.get("enter_lowcx", 0),
                   "tip_lowcx_run": _trailing_lowcx_run(tip[::-1] if k == "left" else tip, p)}
    if any(e["spanning"] or e["beyond"] >= 2 or e["pile"] >= thr for e in ends.values()):
        return None
    low = [k for k, e in ends.items() if e["tip_lowcx_run"] >= 2 * p.sync_k or e["enter_lowcx"] >= 2]
    if not low and extension is None:       # no reads were examined: a dropout claim needs read evidence
        return None
    run = max(1, p.terminal_lowcx_run)
    coords = {"left": [0, min(run, len(seq))], "right": [max(0, len(seq) - run), len(seq)]}
    rec = {"kind": "terminal_lowcx" if low else "terminal_dropout", "ends": low or ["left", "right"],
           "per_end": ends, "coordinates": coords, "spanning_reads": 0, "distance": 0, "filled": False,
           "pile_threshold": round(thr, 2), "terminal_histogram": _terminal_histogram(len(seq), pafs, p)}
    if low:
        k = low[0]
        rec["motif"] = _motif(seq[:run] if k == "left" else seq[-run:])
    return rec


def terminal_lowcx_evidence(seq: str, pafs: list, p: Params, extension: dict | None = None) -> dict | None:
    """F4 evidence for a terminal low-complexity repeat."""
    run = max(1, p.terminal_lowcx_run)
    ends = {"left": seq[:run], "right": seq[-run:]}
    low = {k: _lowcx_kmer(v, p) and is_low_complexity(v, p) for k, v in ends.items()}
    if extension:
        for k in low:
            low[k] = low[k] or bool(extension.get(k, {}).get("low_complexity"))
    if not any(low.values()):
        return None
    coords = {"left": [0, min(run, len(seq))], "right": [max(0, len(seq) - run), len(seq)]}
    sample = next(ends[k] for k in ("left", "right") if low[k])
    affected = [k for k in ("left", "right") if low[k]]
    spanning = sum((extension or {}).get(k, {}).get("spanning_reads", 0) for k in affected)
    distances = [(extension or {}).get(k, {}).get("lowcx_start") for k in affected]
    distances = [x for x in distances if x is not None]
    return {"kind": "terminal_lowcx", "coordinates": coords, "motif": _motif(sample),
            "terminal_histogram": _terminal_histogram(len(seq), pafs, p), "spanning_reads": spanning,
            "distance": max(distances, default=0), "ends": affected, "filled": False}


def _local_end_depth(L: int, pafs: list, side: str, extent: int = 200) -> float:
    lo, hi = (0, min(extent, L)) if side == "left" else (max(0, L - extent), L)
    return sum(max(0, min(hi, a.tend) - max(lo, a.tstart)) for a in pafs) / max(1, hi - lo)


def _only_terminal_lowcx(seq: str, side: str, p: Params) -> bool:
    n = min(p.terminal_lowcx_run, len(seq) // 2)
    if n < p.sync_k:
        return False
    tip = seq[:n] if side == "left" else seq[-n:]
    inner = seq[n:2 * n] if side == "left" else seq[-2 * n:-n]
    return _lowcx_kmer(tip, p) and is_low_complexity(tip, p) and not _lowcx_kmer(inner, p)


def linear_class(L: int, pafs: list | None, ev: CircEvidence, p: Params, seq: str | None = None) -> tuple:
    """(reason, (pile_left, pile_right)). linear_molecule: both ends pile up, nothing runs past an end, no E1.
    broken: reads at the ends are scattered / run on. linear_or_broken: no reads.
    seq given: an inverted terminal repeat (H4) is recorded in ev.inverted_terminal (bp) for diagnosis only; the reason and
    the sequence are unchanged (decide.py / writer key on the reason, an ITR must not demote a linear_molecule)."""
    if seq is not None:
        ev.inverted_terminal = itr_extent(seq)[0]       # unified ITR definition (PLAN_beat_himt 8.3), len5
    if pafs is None:
        return "linear_or_broken", None
    thr = end_pile_threshold(L, pafs, p)
    e = end_pileup(L, pafs, p)
    pl, pr = e["left"]["pile"], e["right"]["pile"]
    tl = max(thr, 0.5 * _local_end_depth(L, pafs, "left")) if seq and _only_terminal_lowcx(seq, "left", p) else thr
    tr = max(thr, 0.5 * _local_end_depth(L, pafs, "right")) if seq and _only_terminal_lowcx(seq, "right", p) else thr
    ok = (pl >= tl and pr >= tr and not ev.graph and
          e["left"]["cross"] <= p.end_cross_frac * pl and e["right"]["cross"] <= p.end_cross_frac * pr)
    return ("linear_molecule" if ok else "broken"), (pl, pr)
