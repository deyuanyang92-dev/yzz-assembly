"""S8 recruit (DESIGN 5.2): minimap2 -x p.map_preset -w 50 bait vs reads (PAF), strict filter, depth normalisation, up to
p.recruit_rounds rounds; the caller's check() decides early stop (closed ring) and supplies the next bait."""
from __future__ import annotations
import gzip
import hashlib
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from mtasm import profile as prof, tools
from mtasm.config import Params
from mtasm.io.fastx import read_fastx
from mtasm.io.paf import read_paf
from mtasm.reads.sample import keep, u_of


def passes(a, seed_len: int, p: Params) -> bool:
    """Strict filter of one PAF record (REVIEW_impl_v2_opus2 finding 5: short-seed rule)."""
    lim = min(p.recruit_min_block, p.recruit_short_frac * seed_len)
    dv = a.tags.get("dv")                 # without -c, column 10 is only a chaining estimate: identity = 1 - dv when available
    ident = 1.0 - float(dv) if dv is not None else a.identity
    if a.alen < lim or ident < p.recruit_min_identity:
        return False
    return a.qcov >= p.recruit_cover_frac or a.tstart < p.recruit_end_slack or a.tlen - a.tend < p.recruit_end_slack


def recruit_ids(bait_fa, reads, p: Params, wd) -> dict:
    """{read id: qlen} of reads passing the strict filter against bait_fa."""
    wd = Path(wd)
    paf = wd / "recruit.paf"
    with open(paf, "wb") as fh:
        tools.run(["minimap2", "-x", p.map_preset, "-w", p.recruit_w, "-t", p.threads, bait_fa, reads],
                  log=wd / "minimap2.log", stdout=fh, timeout=p.tool_timeout)
    out: dict = {}
    for a in read_paf(paf):
        if a.qname not in out and passes(a, a.tlen, p):
            out[a.qname] = a.qlen
    return out


def normalise(ids: dict, nonredundant: int, p: Params) -> tuple:
    """(kept ids, depth_before, subsampled). depth = sum read length / seed non-redundant length; above p.max_depth the
    reads are subsampled (fixed seed, id hash, salt "norm": the reads may already be a level-1 sample) to p.target_depth."""
    tot = sum(ids.values())
    depth = tot / max(1, nonredundant)
    if depth > p.max_depth:
        frac = p.target_depth / depth
        return {k: v for k, v in ids.items() if keep(k, p.seed, frac, salt="norm")}, depth, True
    return ids, depth, False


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


def recruit(reads, bait_fa, p: Params, wd, check=None) -> RecruitResult:
    """check(rec_fq) -> (closed: bool, next_bait_fa | None); None = single round."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    res = RecruitResult(rec_fq=str(wd / "rec.fq"))
    got: dict = {}
    for rnd in range(max(1, p.recruit_rounds)):
        with prof.seg("recruit.minimap2_filter"):
            new = recruit_ids(bait_fa, reads, p, wd)
        before = len(got)
        got.update(new)
        nr = seed_nonredundant(bait_fa)
        kept, depth, sub = normalise(got, nr, p)
        res.rounds = rnd + 1
        res.depth, res.subsampled = depth, sub
        res.round_log.append({"round": rnd + 1, "bait_bp": nr, "recruited": len(got), "new": len(got) - before, "depth": round(depth, 2)})
        with prof.seg("recruit.write_reads"):
            res.n_reads, res.bases = _write_reads(reads, set(kept), res.rec_fq)
        if check is None:
            break
        closed, nxt = check(res.rec_fq)
        if closed:
            res.closed = True
            break
        if not nxt or rnd + 1 >= p.recruit_rounds or len(got) == before and rnd > 0:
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
    for i, b in enumerate(baits):
        d = wd / f"bait{i}"
        d.mkdir(parents=True, exist_ok=True)
        with prof.seg("recruit.minimap2_filter"):
            for k, v in recruit_ids(b, new_reads, p, d).items():
                if k not in got:
                    fresh[k] = v
    got.update(fresh)
    kept, depth, sub = normalise(got, nonredundant, p)
    res.rounds, res.depth, res.subsampled = 1, depth, sub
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
