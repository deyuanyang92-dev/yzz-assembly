"""Repeat span (DESIGN_repeat_span_opus.md): close rings across low-complexity tandem repeats that tangle the sDBG.

lowcx masking (3.1): a syncmer whose k-mer has <= lowcx_max_3mers distinct 3-mers is dropped from every sketch (a pure sequence
rule, strand-symmetric, so a hash is masked in every read alike). A read that crosses the repeat then links its left-flank
syncmer to its right-flank syncmer directly; a read that only enters it links nothing.
auto (3.2): rerun assemble + thread on the masked sketches only when the baseline left a component >= cand_min_len without a
ring; adopt the masked result only when it has strictly more ring bases and keeps every baseline ring (the baseline ring
objects themselves are kept, so their sequences do not change).
repfill (3.4): the repeat of a ring built on masked sketches is replaced by the anchor-to-anchor sequence of the spanning
read with the median length (ties: smallest read id); n_span < span_min_reads -> the ring becomes a repeat_unspanned part.
A dead end of the masked graph that runs into a desert (3.5) is reported as repeat_unspanned when fewer than span_min_reads reads
cross the desert from it, else as repeat_masked_broken (reads span the repeat; the masked graph lost it, more reads will not help).
A baseline (not adopted) non-ring result takes such a record only when it contains the dead end's terminal repfill_flank bp.
"""
from __future__ import annotations
import numpy as np
from mtasm.config import Params
from mtasm.model import BRIDGE_REASONS  # noqa: F401  (re-exported)
from mtasm.sdbg.syncmer import sketch_many

RING = ("ring", "resolved")
_COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
_C5 = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate("ACGT"):
    _C5[ord(_ch)] = _i
    _C5[ord(_ch.lower())] = _i


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


# ------------------------------------------------------------------------------------------------ lowcx criterion
def n_distinct_3mers(kmer: str) -> int:
    """Reference implementation of the lowcx criterion (number of distinct 3-mers of a k-mer)."""
    s = kmer.upper()
    return len({s[i:i + 3] for i in range(len(s) - 2)})


def _distinct3(mat: np.ndarray) -> np.ndarray:
    if mat.shape[0] == 0:
        return np.zeros(0, dtype=np.int64)
    m = mat.astype(np.int16)
    tri = m[:, :-2] * 25 + m[:, 1:-1] * 5 + m[:, 2:]
    tri.sort(axis=1)
    return 1 + (np.diff(tri, axis=1) != 0).sum(axis=1)


def lowcx_flags(seq: str, pos, k: int, max3: int) -> np.ndarray:
    """Boolean per k-mer start in pos: the k-mer seq[pos:pos+k] is low complexity."""
    pos = np.asarray(pos, dtype=np.int64)
    if len(pos) == 0:
        return np.zeros(0, dtype=bool)
    arr = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)
    mat = _C5[arr[pos[:, None] + np.arange(k)]]
    return _distinct3(mat) <= max3


def lowcx_hashes(seqs, sk, p: Params) -> set:
    """Syncmer hashes whose k-mer is low complexity (judged once per hash, on its first occurrence)."""
    lens = [len(a) for a in sk]
    if not sum(lens):
        return set()
    allh = np.concatenate([a["hash"] for a in sk])
    allp = np.concatenate([a["pos"] for a in sk]).astype(np.int64)
    rid = np.repeat(np.arange(len(sk)), lens)
    uniq, first = np.unique(allh, return_index=True)
    r0, p0 = rid[first], allp[first]
    out = set()
    for r in np.unique(r0):
        sel = r0 == r
        fl = lowcx_flags(seqs[int(r)], p0[sel], p.sync_k, p.lowcx_max_3mers)
        out.update(int(h) for h in uniq[sel][fl])
    return out


def mask_tandem(seqs, sk, p: Params) -> set:
    """Second tier (3.3, off by default): a hash repeated >= repeat_tandem_min_copies times within one read at gaps
    <= repeat_tandem_unit_max, in >= repeat_tandem_min_reads reads."""
    cnt: dict = {}
    for a in sk:
        if len(a) < 2:
            continue
        pos, h = a["pos"].astype(np.int64), a["hash"]
        o = np.lexsort((pos, h))
        hs, ps = h[o], pos[o]
        seen = set()
        i, n = 0, len(hs)
        while i < n:
            j = i
            while j + 1 < n and hs[j + 1] == hs[i]:
                j += 1
            run = 1
            for t in range(i + 1, j + 1):
                run = run + 1 if ps[t] - ps[t - 1] <= p.repeat_tandem_unit_max else 1
                if run >= p.repeat_tandem_min_copies:
                    seen.add(int(hs[i]))
                    break
            i = j + 1
        for x in seen:
            cnt[x] = cnt.get(x, 0) + 1
    return {x for x, n in cnt.items() if n >= p.repeat_tandem_min_reads}


def mask_lowcx(seqs, sk, p: Params, low: set | None = None):
    """(masked sketches, stats). low: precomputed lowcx_hashes (None -> computed). repeat_tandem adds mask_tandem."""
    low = lowcx_hashes(seqs, sk, p) if low is None else low
    bad = set(low)
    tan = mask_tandem(seqs, sk, p) if p.repeat_tandem else set()
    bad |= tan
    before = sum(len(a) for a in sk)
    if bad:
        arr = np.fromiter(bad, dtype=np.uint64, count=len(bad))
        sk2 = [a[~np.isin(a["hash"], arr)] for a in sk]
    else:
        sk2 = list(sk)
    after = sum(len(a) for a in sk2)
    return sk2, {"lowcx_hashes": len(low), "tandem_hashes": len(tan - low), "masked_hashes": len(bad),
                 "masked_frac": round(1 - after / max(1, before), 4)}


# ------------------------------------------------------------------------------------------------ deserts / spanning reads
def find_deserts(seq: str, p: Params, circular: bool = True) -> list:
    """Runs of consecutive lowcx syncmers of seq bounded by ordinary syncmers on both sides, extent (first masked k-mer start
    to last masked k-mer end) >= repfill_min_len. Returns [(lo, hi)], lo in [0, len(seq)); on a ring hi may exceed len(seq)."""
    L, k = len(seq), p.sync_k
    if L < k:
        return []
    s2 = seq + seq if circular else seq
    a = sketch_many([s2], k, p.sync_s, p.sync_delta)[0]
    if len(a) == 0:
        return []
    pos = np.sort(a["pos"].astype(np.int64))
    low = lowcx_flags(s2, pos, k, p.lowcx_max_3mers)
    out, i, n = [], 0, len(pos)
    while i < n:
        if not low[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and low[j + 1]:
            j += 1
        lo, hi = int(pos[i]), int(pos[j]) + k
        if i > 0 and j < n - 1 and hi - lo >= p.repfill_min_len and lo < L and hi - lo < L:
            out.append((lo, hi))
        i = j + 1
    return out


def _kmer_mult(seq: str, k: int, circular: bool) -> dict:
    s = seq + seq[:k - 1] if circular else seq
    m: dict = {}
    for i in range(len(s) - k + 1):
        x = s[i:i + k]
        c = min(x, _rc(x))
        m[c] = m.get(c, 0) + 1
    return m


def _anchors(seq: str, a: int, b: int, mult: dict, k: int) -> list:
    """Unique (multiplicity 1, ACGT only) k-mers wholly inside seq[a:b]: [(pos, kmer)]."""
    out = []
    for i in range(max(0, a), min(len(seq), b) - k + 1):
        x = seq[i:i + k]
        if mult.get(min(x, _rc(x)), 0) == 1 and set(x) <= set("ACGT"):
            out.append((i, x))
    return out


def _prefilter(seqs, ids, sk, hashes: set) -> list:
    """Read ids whose sketch shares a syncmer with hashes (sk None -> every id)."""
    if sk is None or not hashes:
        return list(ids)
    arr = np.fromiter(hashes, dtype=np.uint64, count=len(hashes))
    return [i for i in ids if len(sk[i]) and np.isin(sk[i]["hash"], arr).any()]


def _window_hashes(seq: str, a: int, b: int, p: Params) -> set:
    w = seq[max(0, a):min(len(seq), b)]
    if len(w) < p.sync_k:
        return set()
    return {int(h) for h in sketch_many([w], p.sync_k, p.sync_s, p.sync_delta)[0]["hash"]}


def span_reads(seq: str, lo: int, hi: int, reads, p: Params, ids=None, sk=None, mult=None) -> dict:
    """Reads carrying a unique left anchor (within repfill_flank before lo) and a unique right anchor (within repfill_flank
    after hi) on the same strand, right of the left one. seq is linear here (lo - flank >= 0, hi + flank <= len(seq)).
    Per read the innermost anchors are used. Returns {spans: [{rid, strand, jl, jr, al, ar, delta, rep_len}], n_one_sided}.
    delta = read anchor gap - seq anchor gap; rep_len = (hi - lo) + delta."""
    k, F = p.sync_k, p.repfill_flank
    mult = mult if mult is not None else _kmer_mult(seq, k, False)
    la = sorted(_anchors(seq, lo - F, lo, mult, k), reverse=True)      # innermost (closest to the repeat) first
    ra = sorted(_anchors(seq, hi, hi + F, mult, k))
    ids = list(range(len(reads))) if ids is None else sorted(ids)
    if not la or not ra:
        return {"spans": [], "n_one_sided": 0, "anchors": (len(la), len(ra))}
    cand = _prefilter(reads, ids, sk, _window_hashes(seq, lo - F, lo, p) | _window_hashes(seq, hi, hi + F, p))
    spans, one = [], 0
    for rid in cand:
        r = reads[rid]
        r = r if isinstance(r, str) else r.seq
        best, touched = None, False
        for strand, t in (("+", r), ("-", _rc(r))):
            hl = next(((j, pa) for pa, x in la for j in (t.find(x),) if j >= 0), None)
            hr = next(((j, pa) for pa, x in ra for j in (t.find(x),) if j >= 0), None)
            if hl or hr:
                touched = True
            if hl and hr and hr[0] >= hl[0] + k:
                (jl, al), (jr, ar) = hl, hr
                d = (jr - jl) - (ar - al)
                best = {"rid": int(rid), "strand": strand, "jl": jl, "jr": jr, "al": al, "ar": ar, "delta": int(d),
                        "rep_len": int(hi - lo + d)}
                break
        if best:
            spans.append(best)
        elif touched:
            one += 1
    return {"spans": spans, "n_one_sided": one, "anchors": (len(la), len(ra))}


def median_span(spans: list) -> dict | None:
    """The spanning read with the median anchor gap (lower median; ties -> smallest read id)."""
    if not spans:
        return None
    s = sorted(spans, key=lambda x: (x["delta"], x["rid"]))
    med = s[(len(s) - 1) // 2]["delta"]
    return min((x for x in s if x["delta"] == med), key=lambda x: x["rid"])


def _stats(spans: list, p: Params) -> dict:
    ls = sorted(x["rep_len"] for x in spans)
    if not ls:
        return {"len_min": None, "len_median": None, "len_max": None, "heterogeneous": False}
    med = ls[(len(ls) - 1) // 2]
    het = (ls[-1] - ls[0]) > max(p.repeat_het_min_bp, p.repeat_het_frac * med)
    return {"len_min": ls[0], "len_median": med, "len_max": ls[-1], "heterogeneous": bool(het)}


def _rotation(L: int, wins: list) -> int:
    """Origin for a ring so that no window [a, b) (a may be < 0, b may be > L) crosses it: middle of the largest free gap."""
    iv = sorted(((a % L), (a % L) + (b - a)) for a, b in wins)
    best, rot = -1, 0
    for i, (a, b) in enumerate(iv):
        na = iv[(i + 1) % len(iv)][0] + (L if i == len(iv) - 1 else 0)
        gap = na - b
        if gap > best:
            best, rot = gap, (b + gap // 2) % L
    return rot if best > 0 else -1


def fill_repeats(seq: str, reads, p: Params, ids=None, sk=None, circular: bool = True):
    """repfill on one ring. Returns (new_seq, records, cut) where records = [{start, end, desert, filled, n_span, n_one_sided,
    len_min, len_median, len_max, heterogeneous, read}] in new_seq coordinates and cut = (lo, hi) of the largest unfilled
    desert in new_seq (None when every desert was filled). new_seq is seq, rotated only when a desert window crossed the
    origin."""
    L, F = len(seq), p.repfill_flank
    des = find_deserts(seq, p, circular)
    if not des:
        return seq, [], None
    wins = [(lo - F, hi + F) for lo, hi in des]
    if circular and any(a < 0 or b > L for a, b in wins):
        if sum(b - a for a, b in wins) >= L:
            return seq, [], None
        rot = _rotation(L, wins)
        if rot < 0:
            return seq, [], None
        seq = seq[rot:] + seq[:rot]
        des = sorted(((lo - rot) % L, (lo - rot) % L + (hi - lo)) for lo, hi in des)
    mult = _kmer_mult(seq, p.sync_k, circular)
    recs = []
    for lo, hi in sorted(des, reverse=True):          # right to left: coordinates left of the current desert stay valid
        sp = span_reads(seq, lo, hi, reads, p, ids, sk, mult)
        st = _stats(sp["spans"], p)
        rec = {"desert": [lo, hi], "n_span": len(sp["spans"]), "n_one_sided": sp["n_one_sided"], **st, "filled": False,
               "read": None, "start": lo, "end": hi}
        m = median_span(sp["spans"]) if len(sp["spans"]) >= p.span_min_reads else None
        if m is not None:
            r = reads[m["rid"]]
            r = r if isinstance(r, str) else r.seq
            t = r if m["strand"] == "+" else _rc(r)
            seq = seq[:m["al"]] + t[m["jl"]:m["jr"]] + seq[m["ar"]:]
            rec.update(filled=True, read=m["rid"], end=hi + m["delta"], delta=m["delta"])
            for q in recs:                              # records to the right shift by this fill's length change
                q["start"] += m["delta"]
                q["end"] += m["delta"]
                q["desert"] = [q["desert"][0] + m["delta"], q["desert"][1] + m["delta"]]
        recs.append(rec)
    recs.sort(key=lambda q: q["start"])
    un = [q for q in recs if not q["filled"]]
    cut = None
    if un:
        q = max(un, key=lambda q: q["end"] - q["start"])
        cut = (q["start"], q["end"])
    return seq, recs, cut


# ------------------------------------------------------------------------------------------------ dead ends into a desert
def end_probe(useq: str, reads, p: Params, ids=None, sk=None) -> list:
    """For both ends of a linear unitig: reads anchored (unique k-mer within repfill_flank of the end) that run past it.
    The read part past the end is sketched; the end 'enters a desert' when its first syncmer is lowcx. Per end:
    {end, n_enter, n_span (reach an ordinary syncmer after a lowcx run >= repfill_min_len), n_one_sided (end inside it), run_max}."""
    k, F = p.sync_k, p.repfill_flank
    out = []
    for end, s in (("right", useq), ("left", _rc(useq))):
        L = len(s)
        if L < 2 * k:
            continue
        mult = _kmer_mult(s, k, False)
        an = sorted(_anchors(s, L - F, L, mult, k), reverse=True)
        if not an:
            continue
        idl = list(range(len(reads))) if ids is None else sorted(ids)
        cand = _prefilter(reads, idl, sk, _window_hashes(s, L - F, L, p))
        exts = []
        for rid in cand:
            r = reads[rid]
            r = r if isinstance(r, str) else r.seq
            for t in (r, _rc(r)):
                h = next(((j, pa) for pa, x in an for j in (t.find(x),) if j >= 0), None)
                if h:
                    e = h[0] + (L - h[1])
                    if len(t) - e >= k:
                        exts.append(t[e:])
                    break
        n_enter = n_span = n_one = run_max = 0
        if exts:
            for x, a in zip(exts, sketch_many(exts, k, p.sync_s, p.sync_delta)):
                pos = np.sort(a["pos"].astype(np.int64))
                if not len(pos):
                    continue
                low = lowcx_flags(x, pos, k, p.lowcx_max_3mers)
                if not low[0]:
                    continue
                n_enter += 1
                j = 0
                while j + 1 < len(pos) and low[j + 1]:
                    j += 1
                run = int(pos[j]) + k - int(pos[0])
                run_max = max(run_max, run)
                if j < len(pos) - 1 and run >= p.repfill_min_len:
                    n_span += 1
                elif j == len(pos) - 1:
                    n_one += 1
        out.append({"end": end, "n_enter": n_enter, "n_span": n_span, "n_one_sided": n_one, "run_max": run_max})
    return out


def end_kind(e: dict, p: Params) -> str:
    """Reason of a dead end entering a desert: repeat_unspanned (< span_min_reads reads cross it) | repeat_masked_broken."""
    return "repeat_unspanned" if e.get("n_span", 0) < p.span_min_reads else "repeat_masked_broken"


def bridge_reason(recs: list) -> str:
    """Reason of a result carrying dead-end records: repeat_unspanned when any end lacks spanning reads."""
    return "repeat_unspanned" if any(q.get("kind", "repeat_unspanned") == "repeat_unspanned" for q in recs) \
        else "repeat_masked_broken"


def _unspanned_ends(r, reads, p: Params, sk) -> list:
    """Dead ends of a masked non-ring result that run into a desert (the masked graph has no edge across it).
    [(uid, record, flank)]: flank = the unitig's terminal repfill_flank bp at that end."""
    from mtasm.sdbg.spell import spell_unitig
    c = r.comp
    recs = []
    for u in c.uids:
        if c.sdbg.uts[u].cyclic:
            continue
        s = spell_unitig(c.sdbg, u)
        if not s or len(s) < p.cand_min_len:
            continue
        for e in end_probe(s, reads, p, sorted(c.reads), sk):
            if e["n_enter"] and e["run_max"] >= p.repfill_min_len:
                fl = s[-p.repfill_flank:] if e["end"] == "right" else s[:p.repfill_flank]
                recs.append((u, {"unitig": f"{c.sdbg.tag}.{u}", **e, "kind": end_kind(e, p), "filled": False}, fl))
    return recs


def _kset(s: str, k: int) -> set:
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def flank_hit(flank: str, seq: str, p: Params, frac: float = 0.9) -> bool:
    """seq contains the dead-end flank (either strand): >= frac of the flank's k-mers occur in seq."""
    k = p.sync_k
    f = _kset(flank.upper(), k)
    if not f or len(seq) < len(flank):
        return False
    s = seq.upper()
    ks = _kset(s, k) | _kset(_rc(s), k)
    return len(f & ks) >= frac * len(f)


def relabel_baseline(results, diag: list, p: Params, spell) -> int:
    """MED-3: a baseline non-ring result takes a masked dead-end record only when one of its unitigs contains the dead end's
    terminal repfill_flank bp (spell(r) -> {uid: seq}). Sets r.repeat_diag and r.repeat_diag_uids; returns #results relabelled."""
    n = 0
    for r in results:
        if r.status in RING + ("covered",) or r.comp is None:
            continue
        useqs = spell(r)
        recs, uids = [], set()
        for rec, fl in diag:
            hit = [u for u, s in useqs.items() if s and flank_hit(fl, s, p)]
            if hit:
                recs.append(rec)
                uids.update(hit)
        if recs:
            r.repeat_diag, r.repeat_diag_uids = recs, uids
            n += 1
    return n


def itr_end_span(seq: str, ov: int, reads, p: Params) -> dict:
    """DESIGN 7: ITR of a linear replicon (diagnosis only). Per end, reads carrying a unique anchor within repfill_flank inside
    the ITR (span_reads' anchors) and their implied end: through = read runs over the whole ITR to within end_pileup_window of
    the end; past = it runs >= clip_min beyond the end; short = it stops inside the ITR."""
    k, F, L = p.sync_k, p.repfill_flank, len(seq)
    reads = [r if isinstance(r, str) else (r[1] if isinstance(r, tuple) else r.seq) for r in reads]
    if ov <= 0 or L < 2 * ov + k or not reads:
        return {}
    sk = sketch_many(reads, k, p.sync_s, p.sync_delta)
    out = {"len": int(ov)}
    for end, s in (("right", seq), ("left", _rc(seq))):
        mult = _kmer_mult(s, k, False)
        an = sorted(_anchors(s, L - ov - F, L - ov, mult, k), reverse=True)
        thr = tpast = short = 0
        if an:
            for rid in _prefilter(reads, range(len(reads)), sk, _window_hashes(s, L - ov - F, L - ov, p)):
                for t in (reads[rid], _rc(reads[rid])):
                    h = next(((j, pa) for pa, x in an for j in (t.find(x),) if j >= 0), None)
                    if h:
                        rest = len(t) - (h[0] + (L - h[1]))     # read bases beyond the replicon end (negative: stops before)
                        if rest >= p.clip_min:
                            tpast += 1
                        elif rest >= -p.end_pileup_window:
                            thr += 1
                        else:
                            short += 1
                        break
        out[end] = {"through": thr, "past": tpast, "short": short}
    return out


# ------------------------------------------------------------------------------------------------ driver
def _ring_info(r, low: set):
    from mtasm.sdbg.graph import _synset
    from mtasm.sdbg.spell import spell_unitig
    c = r.comp
    if r.status == "ring":
        s = spell_unitig(c.sdbg, c.uids[0]) or ""
    else:
        s = r.seq or ""
    return len(s), _synset(c) - low


def _match(a, b, p: Params) -> bool:
    (la, sa), (lb, sb) = a, b
    return abs(la - lb) <= p.sdbg_dup_len_tol * max(la, lb, 1) and len(sa & sb) / max(1, len(sa | sb)) >= p.sdbg_dup_jaccard


def accept_match(rb: list, rm: list, p: Params):
    """auto acceptance: every baseline ring >= cand_min_len (MED-1: a few-bp self-loop 'ring' cannot block adoption) needs its
    own masked match. rb / rm: [(len, synset)]. Returns the matched rm indices, or None."""
    matched = set()
    for ib in rb:
        if ib[0] < p.cand_min_len:
            continue
        hit = [j for j, im in enumerate(rm) if j not in matched and _match(ib, im, p)]
        if not hit:
            return None
        matched.add(hit[0])
    return matched


def needs_rerun(results, p: Params) -> bool:
    """auto trigger (3.2): a component >= cand_min_len that did not close a ring."""
    return any(r.status not in RING + ("covered",) and r.comp is not None and r.comp.total_len >= p.cand_min_len
               for r in results)


def rescue(results, reads, p: Params, depth=None):
    """results: baseline thread_assembly() output; reads: read sequences (list) or a callable returning them (loaded only when
    the masked rerun is needed). Returns (results, info). repeat_mask off -> (results, {}) untouched."""
    info: dict = {}
    if p.repeat_mask == "off" or (p.repeat_mask == "auto" and not needs_rerun(results, p)):
        return results, info
    from mtasm.sdbg import graph as sg
    from mtasm.sdbg import thread as th
    seqs = reads() if callable(reads) else reads
    seqs = [r if isinstance(r, str) else r.seq for r in seqs]
    sk = sketch_many(seqs, p.sync_k, p.sync_s, p.sync_delta)
    low = lowcx_hashes(seqs, sk, p)
    sk2, st = mask_lowcx(seqs, sk, p, low)
    info = {"mode": p.repeat_mask, **st, "used": "baseline"}
    if not st["masked_hashes"]:
        return results, info
    res_m = th.thread_assembly(sg.assemble(seqs, p, depth, sketches=sk2), p)
    bad = low | (mask_tandem(seqs, sk, p) if p.repeat_tandem else set())
    rb = [(r, _ring_info(r, bad)) for r in results if r.status in RING and r.comp is not None]
    rm = [(r, _ring_info(r, bad)) for r in res_m if r.status in RING and r.comp is not None]
    nb, nm = sum(x[1][0] for x in rb), sum(x[1][0] for x in rm)
    info.update(ring_bp_baseline=nb, ring_bp_masked=nm)
    if p.repeat_mask == "always":
        out, new_rings, used = res_m, [r for r, _ in rm], "masked"
    else:
        matched = accept_match([x[1] for x in rb], [x[1] for x in rm], p)
        if matched is not None and nm > nb:
            mids = {id(rm[j][0]) for j in matched}
            new_rings = [r for j, (r, _) in enumerate(rm) if j not in matched]
            out = [r for r, _ in rb] + [r for r in res_m if id(r) not in mids]
            used = "masked"
        else:
            out, new_rings, used = results, [], "baseline"
    info["used"] = used
    nfill = 0
    for r in new_rings:                                 # repfill only on rings built on masked sketches
        if not p.repfill:
            continue
        from mtasm.sdbg.spell import spell_unitig
        s = spell_unitig(r.comp.sdbg, r.comp.uids[0]) if r.status == "ring" else r.seq
        if not s:
            continue
        s2, recs, cut = fill_repeats(s, seqs, p, sorted(r.comp.reads), sk)
        if not recs:
            continue
        r.repeat_fill = recs
        nfill += sum(q["filled"] for q in recs)
        if cut is None:
            r.fill_seq = s2
        else:
            lo, hi = cut
            r.fill_seq = s2[hi:] + s2[:lo]                 # linear part with the unspanned repeat cut out
            r.repeat_unspanned = True
    info["filled"] = nfill
    # dead ends of the masked graph that run into a desert (3.5): on the adopted masked parts directly; on baseline results
    # only when they contain the dead end's terminal flank (MED-3)
    diag = []
    for r in res_m:
        if r.status in RING + ("covered",) or r.comp is None:
            continue
        ends = _unspanned_ends(r, seqs, p, sk)
        if ends:
            diag.extend((rec, fl) for _, rec, fl in ends)
            if used == "masked" and any(x is r for x in out):
                r.repeat_diag, r.repeat_diag_uids = [rec for _, rec, _ in ends], {u for u, _, _ in ends}
    if diag and used == "baseline":
        from mtasm.sdbg.spell import spell_unitig
        info["relabelled"] = relabel_baseline(out, diag, p, lambda r: {u: spell_unitig(r.comp.sdbg, u) for u in r.comp.uids})
    info["unspanned_ends"] = len(diag)
    return out, info
