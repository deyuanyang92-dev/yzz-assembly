"""S8 recruit (DESIGN 5.2): minimap2 -x p.map_preset -w 50 bait vs reads (PAF), strict filter, depth normalisation, up to
p.recruit_rounds rounds; the caller's check() decides early stop (closed ring) and supplies the next bait."""
from __future__ import annotations
import gzip
import hashlib
import statistics
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from mtasm import profile as prof, tools
from mtasm.config import Params
from mtasm.io.fastx import read_fastx, write_fasta
from mtasm.io.paf import read_paf
from mtasm.reads.sample import keep, u_of


def passes(a, seed_len: int, p: Params) -> bool:
    """Strict filter of one PAF record (REVIEW_impl_v2_opus2 finding 5: short-seed rule).

    LC1 (t16d): the aligned block is the shorter of the query / target spans, not PAF column 11.  Without -c, column 11 is
    a chaining estimate: a (TA)n read chained over a ~200 bp bait-end repeat reported alen ~1080 with tend - tstart = 240
    (lowcov REPORT A.2: 5 nuclear background reads in spike_v2 3x)."""
    lim = min(p.recruit_min_block, p.recruit_short_frac * seed_len)
    dv = a.tags.get("dv")                 # without -c, column 10 is only a chaining estimate: identity = 1 - dv when available
    ident = 1.0 - float(dv) if dv is not None else a.identity
    block = min(a.qend - a.qstart, a.tend - a.tstart)
    if block < lim or ident < p.recruit_min_identity:
        return False
    return a.qcov >= p.recruit_cover_frac or a.tstart < p.recruit_end_slack or a.tlen - a.tend < p.recruit_end_slack


def recruit_ids(bait_fa, reads, p: Params, wd) -> tuple[dict, dict]:
    """Return passing read lengths and this round's passing bait alignments.

    ``hits`` is ``{qname: [(tname, tstart, tend, tlen), ...]}``.  Keeping it
    round-local is important: a read recruited by an earlier bait must not
    acquire made-up local depth on the current bait.
    """
    wd = Path(wd)
    paf = wd / "recruit.paf"
    with open(paf, "wb") as fh:
        tools.run(["minimap2", "-x", p.map_preset, "-w", p.recruit_w, "-t", p.threads, bait_fa, reads],
                  log=wd / "minimap2.log", stdout=fh, timeout=p.tool_timeout)
    out: dict = {}
    hits: dict = {}
    for a in read_paf(paf):
        if passes(a, a.tlen, p):
            out.setdefault(a.qname, a.qlen)
            hits.setdefault(a.qname, []).append((a.tname, a.tstart, a.tend, a.tlen))
    return out, hits


def _window_depth(hits: dict, window: int) -> tuple[dict, dict]:
    """Per-target raw alignment count in fixed windows and target lengths."""
    cov: dict = {}
    lengths: dict = {}
    for alns in hits.values():
        for t, s, e, length in alns:
            lengths[t] = max(lengths.get(t, 0), length)
            c = cov.setdefault(t, {})
            if e > s:
                for w in range(s // window, (e - 1) // window + 1):
                    c[w] = c.get(w, 0) + 1
    return cov, lengths


def _end_depth(cov: dict, lengths: dict, window: int, extent: int) -> dict:
    vals = {"left": [], "right": []}
    for t, length in lengths.items():
        n = max(1, (length + window - 1) // window)
        k = max(1, (extent + window - 1) // window)
        vals["left"].extend(cov.get(t, {}).get(w, 0) for w in range(min(k, n)))
        vals["right"].extend(cov.get(t, {}).get(w, 0) for w in range(max(0, n - k), n))
    return {side: float(statistics.median(v)) if v else 0.0 for side, v in vals.items()}


def normalise(ids: dict, nonredundant: int, p: Params, hits=None, bait_linear: bool = True) -> tuple:
    """Return ``(kept, depth_before, subsampled, end_depth_raw)``.

    ``hits is None`` and ``norm_mode=global`` deliberately use the exact
    legacy global hash selection.  Local mode caps linear bait ends and
    thins each other read by the least-covered 100-bp window it traverses.
    """
    tot = sum(ids.values())
    depth = tot / max(1, nonredundant)
    window = max(1, p.norm_window)
    cov, lengths = _window_depth(hits or {}, window)
    ends = _end_depth(cov, lengths, window, p.norm_end_depth_window)
    if depth <= p.max_depth:
        return ids, depth, False, ends
    frac = p.target_depth / depth
    if hits is None or p.norm_mode == "global":
        return {k: v for k, v in ids.items() if keep(k, p.seed, frac, salt="norm")}, depth, True, ends
    kept = {}
    for name, length in ids.items():
        alns = hits.get(name)
        if not alns:
            if keep(name, p.seed, frac, salt="norm"):
                kept[name] = length
            continue
        end_depths = []
        if bait_linear:
            for _t, s, e, tlen in alns:
                if s < p.norm_end_keep:
                    end_depths.append(ends["left"])
                if tlen - e < p.norm_end_keep:
                    end_depths.append(ends["right"])
        if end_depths:
            cap = p.norm_end_cap_mult * p.target_depth
            end_frac = min(1.0, cap / max(1.0, max(end_depths)))
            if keep(name, p.seed, end_frac, salt="norm"):
                kept[name] = length
            continue
        minima = []
        for t, s, e, _ in alns:
            if e > s:
                minima.append(min(cov.get(t, {}).get(w, 0) for w in range(s // window, (e - 1) // window + 1)))
        local = max(minima, default=0)
        local_frac = min(1.0, p.target_depth / max(1, local))
        if keep(name, p.seed, local_frac, salt="norm"):
            kept[name] = length
    return kept, depth, True, ends


@dataclass
class RecruitResult:
    rec_fq: str = ""
    n_reads: int = 0
    bases: int = 0
    depth: float = 0.0
    rounds: int = 0
    low_depth: bool = False
    subsampled: bool = False
    closed: bool = False
    round_log: list = field(default_factory=list)
    end_depth_raw: dict = field(default_factory=lambda: {"left": 0.0, "right": 0.0})
    cov_depth: float = 0.0      # LC2: median raw read count per window over the seed bait (round 1): a local depth (depth = bases / bait is inflated for a short bait)
    walk_rounds: int = 0        # LC2: rounds whose bait was seed bait + recruited reads


def _fastq_blocks(reads, bufsize: int = 1 << 24):
    """Yield raw byte blocks of the (possibly gzipped) file. A .gz is decompressed by a pigz / gzip subprocess when one exists: decoding is
    ~90% of the cost of _write_reads, and the child runs concurrently with the Python scan that follows (PERF 5c)."""
    if str(reads).endswith(".gz"):
        exe = shutil.which("pigz") or shutil.which("gzip")
        if exe:
            pr = subprocess.Popen([exe, "-dc", str(reads)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=0)
            try:
                while True:
                    blk = pr.stdout.read(bufsize)
                    if not blk:
                        break
                    yield blk
            finally:
                pr.stdout.close()
                err = pr.stderr.read().decode(errors="replace")
                pr.stderr.close()
                rc = pr.wait()
            if rc != 0:
                raise RuntimeError(f"{exe} -dc {reads} failed (exit {rc}): {err.strip()[:200]}")
            return
        with gzip.open(reads, "rb") as fi:
            while True:
                blk = fi.read(bufsize)
                if not blk:
                    return
                yield blk
    with open(reads, "rb") as fi:
        while True:
            blk = fi.read(bufsize)
            if not blk:
                return
            yield blk


def _write_reads(reads, ids: set, out) -> tuple:
    """Copy the FASTQ records whose id is in ids; output is byte-identical to _write_reads_ref. Block scan: whole blocks are split into
    lines once and every 4th line is tested, instead of four readline calls per record. FASTA input falls back to read_fastx."""
    n = b = 0
    tmp = Path(str(out) + ".tmp")
    op = gzip.open if str(reads).endswith(".gz") else open
    with op(reads, "rb") as fi:
        fastq = fi.read(1) == b"@"
    if not fastq:
        return _write_reads_ref(reads, ids, out)
    want = {i.encode() for i in ids}
    rest = b""
    with open(tmp, "wb") as fo:
        for blk in _fastq_blocks(reads):
            lines = (rest + blk).split(b"\n")
            m = (len(lines) - 1) // 4 * 4          # complete records; the tail (partial lines included) waits for the next block
            rest = b"\n".join(lines[m:])
            hs = lines[0:m:4]
            for k, h in enumerate(hs):
                i = h[1:].split(None, 1)
                if i and i[0] in want:
                    s = lines[4 * k + 1]
                    n += 1
                    b += len(s.strip())
                    fo.write(b"@" + i[0] + b"\n" + s + b"\n" + lines[4 * k + 2] + b"\n" + lines[4 * k + 3] + b"\n")
        if rest.strip(b"\n"):                       # last record without trailing newline(s)
            lines = rest.split(b"\n")
            if len(lines) >= 4:
                i = lines[0][1:].split(None, 1)
                if i and i[0] in want:
                    n += 1
                    b += len(lines[1].strip())
                    fo.write(b"@" + i[0] + b"\n" + lines[1] + b"\n" + lines[2] + b"\n" + lines[3] + b"\n")
    tmp.replace(out)
    return n, b


def write_new_reads(reads, out, seed: int, lo: float) -> tuple:
    """P1 escalation: copy the records of a level-k hash sample (u_of(name, seed) < frac_k) that were NOT in the level-(k-1) sample,
    i.e. those with u >= lo (lo = frac_(k-1)). Same hash and read-id token as reads.sample, so the result is exactly the new part of
    the superset. Returns (n, bases). Headers are written as '@id' only (like _write_reads)."""
    n = b = 0
    tmp = Path(str(out) + ".tmp")
    op = gzip.open if str(reads).endswith(".gz") else open
    with op(reads, "rb") as fi:
        fastq = fi.read(1) == b"@"
    pre = f"{seed}:".encode()

    def new(name: bytes) -> bool:
        return int.from_bytes(hashlib.blake2b(pre + name, digest_size=8).digest(), "big") / 2.0 ** 64 >= lo
    if not fastq:
        with open(tmp, "w") as fo:
            for r in read_fastx(reads):
                if u_of(r.name, seed) >= lo:
                    n += 1
                    b += len(r.seq)
                    fo.write(f"@{r.name}\n{r.seq}\n+\n{'I' * len(r.seq)}\n")
        tmp.replace(out)
        return n, b
    rest = b""
    with open(tmp, "wb") as fo:
        for blk in _fastq_blocks(reads):
            lines = (rest + blk).split(b"\n")
            m = (len(lines) - 1) // 4 * 4
            rest = b"\n".join(lines[m:])
            for k in range(0, m, 4):
                i = lines[k][1:].split(None, 1)
                if i and new(i[0]):
                    s = lines[k + 1]
                    n += 1
                    b += len(s.strip())
                    fo.write(b"@" + i[0] + b"\n" + s + b"\n" + lines[k + 2] + b"\n" + lines[k + 3] + b"\n")
        if rest.strip(b"\n"):
            lines = rest.split(b"\n")
            if len(lines) >= 4:
                i = lines[0][1:].split(None, 1)
                if i and new(i[0]):
                    n += 1
                    b += len(lines[1].strip())
                    fo.write(b"@" + i[0] + b"\n" + lines[1] + b"\n" + lines[2] + b"\n" + lines[3] + b"\n")
    tmp.replace(out)
    return n, b


def _write_reads_ref(reads, ids: set, out) -> tuple:
    """Reference implementation (binary line scan, no per-base decoding), kept for the equality test and for FASTA input."""
    n = b = 0
    tmp = Path(str(out) + ".tmp")
    want = {i.encode() for i in ids}
    op = gzip.open if str(reads).endswith(".gz") else open
    with op(reads, "rb") as fi:
        first = fi.readline()
        fastq = first.startswith(b"@")
    if not fastq:
        with open(tmp, "w") as fo:
            for r in read_fastx(reads):
                if r.name in ids:
                    n += 1
                    b += len(r.seq)
                    fo.write(f"@{r.name}\n{r.seq}\n+\n{'I' * len(r.seq)}\n")
        tmp.replace(out)
        return n, b
    with op(reads, "rb") as fi, open(tmp, "wb") as fo:
        while True:
            h = fi.readline()
            if not h:
                break
            s, plus, q = fi.readline(), fi.readline(), fi.readline()
            if h[1:].split(None, 1)[0] in want:
                n += 1
                b += len(s.strip())
                fo.write(b"@" + h[1:].split(None, 1)[0] + b"\n" + s + plus + q)
    tmp.replace(out)
    return n, b


def seed_nonredundant(bait_fa) -> int:
    return sum(len(r.seq) for r in read_fastx(bait_fa))


def cov_depth_of(hits: dict, window: int) -> float:
    """Median raw alignment count per window over every bait target in hits (zero windows included)."""
    cov, lengths = _window_depth(hits, max(1, window))
    vals = []
    for t, length in lengths.items():
        c = cov.get(t, {})
        vals.extend(c.get(w, 0) for w in range(max(1, (length + window - 1) // window)))
    return float(statistics.median(vals)) if vals else 0.0


def _walk_bait(seed_bait, rec_fq, out) -> str:
    """LC2: next bait = the seed bait + every currently recruited read (read-walking)."""
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    recs = [(r.name, r.seq) for r in read_fastx(seed_bait)]
    names = {n for n, _ in recs}
    recs += [(r.name, r.seq) for r in read_fastx(rec_fq) if r.name not in names]
    write_fasta(out, recs, width=0)
    return str(out)


def _want_walk(nxt, nr: int, depth: float, cov_depth: float, p: Params, best: int = 0) -> bool:
    """LC2 trigger.  recruit_walk_trigger="short" (default, integ_r1): walk when
      (a) the sDBG gives NO next bait (no gene-bearing candidate) AND the recruit depth (min of bases / bait and the local
          seed-window depth) is < recruit_walk_depth, or
      (b) the next bait does not grow (<= recruit_walk_ratio x the current bait) AND the largest bait so far (best, else nr)
          is < recruit_walk_short_bp, i.e. the sDBG is stuck on a fragment far shorter than any metazoan mt (spike/q22 3x:
          1.3-2 kb baits; t16d walked them to a full circle).
    "nobait" = (a) only.  "spec" = the original t16d rule: next bait <= recruit_walk_ratio x the current bait (no bait = 0)
    OR depth < recruit_walk_depth; it walked away into nuclear repeats from near-full-length baits on ERR13725951_4g
    (13 kb bait, depth 76, 156 -> 52870 reads) and ERR14209174 (13.5 kb bait, 10306 reads) in integ_r1."""
    if p.recruit_walk_rounds <= 0:
        return False
    nb = seed_nonredundant(nxt) if nxt else 0
    d = min(depth, cov_depth) if cov_depth > 0 else depth
    if p.recruit_walk_trigger == "spec":
        return nb <= p.recruit_walk_ratio * nr or d < p.recruit_walk_depth
    if nb == 0 and d < p.recruit_walk_depth:
        return True
    return (p.recruit_walk_trigger == "short" and nb > 0 and nb <= p.recruit_walk_ratio * nr
            and max(best, nr) < p.recruit_walk_short_bp)


def recruit(reads, bait_fa, p: Params, wd, check=None) -> RecruitResult:
    """check(rec_fq) -> (closed: bool, next_bait_fa | None); None = single round.

    LC2 (t16d): when _want_walk() the recruit switches (for good) to read-walking: each next bait is the seed bait + the
    recruited reads, until a round adds no read or recruit_walk_rounds rounds in total.  check() still runs on every
    written rec.fq (early stop on a closed ring; the caller caches its sDBG), its next bait is ignored while walking.
    While walking the depth is bases / max(last sDBG bait, bases / seed-window depth) and normalisation is global (the
    per-window hits are against reads, not a reference)."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    res = RecruitResult(rec_fq=str(wd / "rec.fq"))
    seed_bait = bait_fa
    got: dict = {}
    walking = False
    limit = max(1, p.recruit_rounds)
    nr = 0
    best_nr = 0
    rnd = 0
    while rnd < limit:
        with prof.seg("recruit.minimap2_filter"):
            new, hits = recruit_ids(bait_fa, reads, p, wd)
        before = len(got)
        prev = dict(got) if walking else None
        got.update(new)
        if rnd == 0:
            res.cov_depth = cov_depth_of(hits, p.norm_window)
        if walking and len(got) == before:
            break                                  # rec.fq (and the caller's cached sDBG) stay those of the previous round
        if walking:
            tot = sum(got.values())
            nr_w = max(nr, int(tot / res.cov_depth) if res.cov_depth > 0 else nr)
            if p.recruit_walk_max_bp > 0 and nr_w > p.recruit_walk_max_bp:
                # runaway guard: the walk left the mt (repeat-rich nuclear reads); keep the previous round's reads and rec.fq
                got = prev
                res.round_log.append({"round": rnd + 1, "bait_bp": nr_w, "recruited": len(prev) + sum(1 for k in new if k not in prev),
                                      "walk": True, "walk_stop": "runaway"})
                break
            kept, depth, sub, _ = normalise(got, nr_w, p, hits=None)
            res.walk_rounds += 1
            bait_bp = nr_w
        else:
            nr = seed_nonredundant(bait_fa)
            best_nr = max(best_nr, nr)
            kept, depth, sub, end_depth = normalise(got, nr, p, hits=hits)
            res.end_depth_raw = end_depth
            bait_bp = nr
        res.rounds = rnd + 1
        res.depth, res.subsampled = depth, sub
        res.round_log.append({"round": rnd + 1, "bait_bp": bait_bp, "recruited": len(got), "new": len(got) - before,
                              "depth": round(depth, 2), **({"walk": True} if walking else {})})
        with prof.seg("recruit.write_reads"):
            res.n_reads, res.bases = _write_reads(reads, set(kept), res.rec_fq)
        rnd += 1
        if check is None:
            break
        closed, nxt = check(res.rec_fq)
        if closed:
            res.closed = True
            break
        if not walking and _want_walk(nxt, nr, depth, res.cov_depth, p, best=best_nr):
            walking = True
            limit = max(limit, p.recruit_walk_rounds)
        if walking:
            if rnd >= limit:
                break
            bait_fa = _walk_bait(seed_bait, res.rec_fq, wd / f"walk{rnd}" / "bait.fa")
            continue
        if not nxt or rnd >= p.recruit_rounds or len(got) == before and rnd > 1:
            break
        bait_fa = nxt
    res.low_depth = res.depth < p.min_depth
    return res


def recruit_more(new_reads, baits: list, old_rec_fq, nonredundant: int, p: Params, wd) -> RecruitResult:
    """P1 escalation: recruit from NEW reads only (reads of the larger hash sample that were not in the previous one) with every bait in
    baits (single pass, no early-stop rounds) and merge with the reads already recruited (old_rec_fq). Depth = total recruited length /
    nonredundant (the bait length of the last round of the first recruit, so the number is comparable); the usual normalise()
    applies. Writes wd/rec.fq = old reads kept + new reads kept."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    res = RecruitResult(rec_fq=str(wd / "rec.fq"))
    got = {r.name: len(r.seq) for r in read_fastx(old_rec_fq)}
    n_old = len(got)
    fresh: dict = {}
    hits: dict = {}
    for i, b in enumerate(baits):
        d = wd / f"bait{i}"
        d.mkdir(parents=True, exist_ok=True)
        with prof.seg("recruit.minimap2_filter"):
            new_dir, old_dir = d / "new", d / "old"
            new_dir.mkdir(parents=True, exist_ok=True)
            old_dir.mkdir(parents=True, exist_ok=True)
            new, bhits = recruit_ids(b, new_reads, p, new_dir)
            _old, old_hits = recruit_ids(b, old_rec_fq, p, old_dir)
            for k, v in new.items():
                if k not in got:
                    fresh[k] = v
            for k, v in old_hits.items():
                if k in got:
                    hits.setdefault(k, []).extend(v)
            for k, v in bhits.items():
                hits.setdefault(k, []).extend(v)
    got.update(fresh)
    kept, depth, sub, end_depth = normalise(got, nonredundant, p, hits=hits)
    res.rounds, res.depth, res.subsampled = 1, depth, sub
    res.end_depth_raw = end_depth
    res.round_log.append({"round": 1, "bait_bp": nonredundant, "recruited": len(got), "new": len(fresh), "depth": round(depth, 2),
                          "baits": len(baits), "old": n_old})
    with prof.seg("recruit.write_reads"):
        n1, b1 = _write_reads(old_rec_fq, {k for k in kept if k not in fresh}, wd / "old.fq")
        n2, b2 = _write_reads(new_reads, {k for k in kept if k in fresh}, wd / "new_rec.fq")
        with open(res.rec_fq + ".tmp", "wb") as fo:
            for part in (wd / "old.fq", wd / "new_rec.fq"):
                with open(part, "rb") as fi:
                    shutil.copyfileobj(fi, fo)
        Path(res.rec_fq + ".tmp").replace(res.rec_fq)
        (wd / "old.fq").unlink()
        (wd / "new_rec.fq").unlink()
    res.n_reads, res.bases = n1 + n2, b1 + b2
    res.low_depth = res.depth < p.min_depth
    return res
