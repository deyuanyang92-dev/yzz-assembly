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


# ------------------------------------------------------------------------------------------------ self overlap
def distinct4_frac(s: str) -> float:
    n = len(s) - 3
    if n <= 0:
        return 0.0
    return len({s[i:i + 4] for i in range(n)}) / min(256, n)


def is_low_complexity(s: str, p: Params) -> bool:
    return distinct4_frac(s) < p.lowc_min_distinct4


def overlap_identity(a: str, b: str, p: Params) -> float:
    """Identity of two equal-length overlaps; windows of ident_window bp, each may shift by +-ident_slack (cumulative)
    so that a few indels do not zero the identity. R7 H4: a shift of k bp between windows costs k edits
    (ident_indel_penalty), so drifting offsets over a long (1.5-5 kb) overlap no longer score as identical."""
    return _overlap_aln(a, b, p)[0]


def _overlap_aln(a: str, b: str, p: Params) -> tuple:
    """(identity, d0): d0 = offset of the first window (a[0] ~ b[d0]); see overlap_identity."""
    n = min(len(a), len(b))
    if n == 0:
        return 0.0, 0
    A = np.frombuffer(a[:n].encode(), np.uint8)
    B = np.frombuffer(b.encode(), np.uint8)
    w, s, d, mism = p.ident_window, p.ident_slack, 0, 0
    pen = getattr(p, "ident_indel_penalty", True)
    d0 = None
    for i in range(0, n, w):
        seg = A[i:i + w]
        m = len(seg)
        best = None
        for dd in sorted(range(d - s, d + s + 1), key=lambda x: abs(x - d)):
            j = i + dd
            if j < 0 or j + m > len(B):
                continue
            mm = int((seg != B[j:j + m]).sum())
            if best is None or mm < best[0]:
                best = (mm, dd)
            if mm == 0:
                break
        if best is None:
            best = (m, d)
        mism += best[0] + (abs(best[1] - d) if pen and d0 is not None else 0)
        if d0 is None:
            d0 = best[1]
        d = best[1]
    return max(0.0, 1.0 - mism / n), (d0 or 0)


@dataclass
class SelfOv:
    shift: int          # seq[shift:] ~ seq[:L-shift]
    ov: int
    identity: float
    copies: float
    low_complexity: bool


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
    for sh in _shift_candidates(seq, p):
        ov = L - sh
        if ov < p.hint_min_overlap:
            continue
        ident, d0 = _overlap_aln(seq[sh:], seq[:ov], p)
        if d0 and 0 < sh - d0 < L and getattr(p, "ident_indel_penalty", True):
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


def inverted_terminal(seq: str, p: Params) -> SelfOv | None:
    """H4 (DESIGN_GFA_AND_GRAPH.md §7.2.2; §7.5 ruling 5: diagnosis only). Inverted terminal repeat: the end of seq is the
    reverse complement of its start (seq[L-ov:] ~ revcomp(seq[:ov])), overlap_min <= ov <= overlap_max, identity >=
    overlap_identity, not low complexity. Never used to cut or circularise: telomeric ITRs of linear mt (Chlamydomonas, some
    cnidarians, yeasts) are real sequence. SelfOv.shift is L - ov (where the repeat starts at the end), copies 0."""
    L = len(seq)
    W = min(p.overlap_max + p.ident_window, L // 2)
    if W < p.overlap_min:
        return None
    t = revcomp(seq[L - W:])            # ITR of length ov  <=>  t[:ov] ~ seq[:ov]
    A = np.frombuffer(seq[:W].encode(), np.uint8)
    B = np.frombuffer(t.encode(), np.uint8)
    w, ov, mism = p.ident_window, 0, 0
    for i in range(0, W, w):
        mm = int((A[i:i + w] != B[i:i + w]).sum())
        m = min(w, W - i)
        if (mism + mm) / (i + m) > 1 - p.overlap_identity or mm > (1 - p.overlap_identity) * w + 1:
            # refine inside the failing window: extend base by base while matching
            j = i
            while j < W and A[j] == B[j]:
                j += 1
            ov = j
            break
        mism += mm
        ov = i + m
    if ov < p.overlap_min or ov > p.overlap_max:
        return None
    ident = overlap_identity(t[:ov], seq[:ov], p)
    if ident < p.overlap_identity or is_low_complexity(seq[:ov], p):
        return None
    return SelfOv(L - ov, ov, ident, 0.0, False)


# ------------------------------------------------------------------------------------------------ mapping
def _reads_list(reads) -> list:
    if isinstance(reads, (str, Path)):
        return [(r.name, r.seq) for r in read_fastx(reads)]
    out = []
    for i, r in enumerate(reads):
        out.append((f"r{i}", r) if isinstance(r, str) else (r.name, r.seq))
    return out


def ext_seq(seq: str, pad: int) -> str:
    n = len(seq)
    return (seq * (pad // n + 2))[:n + pad]


def pad_for(reads_l: list, p: Params) -> int:
    return max(p.rotate_pad, max((len(s) for _, s in reads_l), default=0))


def map_reads(refs: dict, reads, p: Params, preset: str | None = None, workdir=None) -> dict:
    """minimap2 (cs=short, primary only). refs: name -> sequence mapped as given (callers pass ext_seq for circles).
    reads: path | list[str] | list[Rec]. Returns {ref_name: [Paf]}."""
    rl = _reads_list(reads)
    out: dict = {k: [] for k in refs}
    if not rl or not refs:
        return out
    with tempfile.TemporaryDirectory(prefix="mtasm_map_", dir=workdir) as td:
        td = Path(td)
        write_fasta(td / "ref.fa", list(refs.items()), width=0)
        write_fasta(td / "reads.fa", rl, width=0)
        with open(td / "o.paf", "wb") as fh:
            tools.run(["minimap2", "-x", preset or p.map_preset, "-c", "--cs", "--secondary=no", "-t", p.threads,
                       td / "ref.fa", td / "reads.fa"], log=td / "log", stdout=fh)
        for a in read_paf(td / "o.paf"):
            if a.tags.get("tp", "P") == "P":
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


def linear_class(L: int, pafs: list | None, ev: CircEvidence, p: Params, seq: str | None = None) -> tuple:
    """(reason, (pile_left, pile_right)). linear_molecule: both ends pile up, nothing runs past an end, no E1.
    broken: reads at the ends are scattered / run on. linear_or_broken: no reads.
    seq given: an inverted terminal repeat (H4) is recorded in ev.inverted_terminal (bp) for diagnosis only; the reason and
    the sequence are unchanged (decide.py / writer key on the reason, an ITR must not demote a linear_molecule)."""
    if seq is not None:
        it = inverted_terminal(seq, p)
        ev.inverted_terminal = it.ov if it else 0
    if pafs is None:
        return "linear_or_broken", None
    depth = aligned_depth(pafs, L)
    thr = max(p.end_pileup_min, p.end_pileup_frac * depth)
    e = end_pileup(L, pafs, p)
    pl, pr = e["left"]["pile"], e["right"]["pile"]
    ok = (pl >= thr and pr >= thr and not ev.graph and
          e["left"]["cross"] <= p.end_cross_frac * pl and e["right"]["cross"] <= p.end_cross_frac * pr)
    return ("linear_molecule" if ok else "broken"), (pl, pr)
