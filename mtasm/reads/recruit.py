"""S8 recruit (DESIGN 5.2): minimap2 -x p.map_preset -w 50 bait vs reads (PAF), strict filter, depth normalisation, up to
p.recruit_rounds rounds; the caller's check() decides early stop (closed ring) and supplies the next bait."""
from __future__ import annotations
import gzip
from dataclasses import dataclass, field
from pathlib import Path
from mtasm import profile as prof, tools
from mtasm.config import Params
from mtasm.io.fastx import read_fastx
from mtasm.io.paf import read_paf
from mtasm.reads.sample import keep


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


def _write_reads(reads, ids: set, out) -> tuple:
    """Copy the FASTQ records whose id is in ids (binary line scan, no per-base decoding); FASTA input falls back to read_fastx."""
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
