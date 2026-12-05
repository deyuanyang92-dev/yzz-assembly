"""S8 sample (DESIGN 5.2 / DESIGN_bigdata 2.1): fixed-seed random read sample, never a prefix.
Up to p.max_input_bases the input is used as is. Size is extrapolated from the first p.size_probe_bytes."""
from __future__ import annotations
import gzip
import hashlib
import os
from pathlib import Path
from mtasm.config import Params
from mtasm.io.fastx import read_fastx
from mtasm.stage import atomic_write


DEFAULT_SALT = "sample"


def hash_key(seed, salt: str = DEFAULT_SALT) -> str:
    """Hash prefix (without the trailing ':') for one sampling level. Domain separation: a nested / second-level
    subset of already-sampled reads must use its own salt, otherwise the same u(name) that already passed u < frac1
    passes u < frac2 again (frac2 > frac1 keeps everything). The default salt keeps the original "<seed>:<name>" key,
    so the level-1 sample is byte-identical to before; other salts hash "<salt>:<seed>:<name>"."""
    return str(seed) if salt == DEFAULT_SALT else f"{salt}:{seed}"


def u_of(name: str, seed: int, salt: str = DEFAULT_SALT) -> float:
    """Deterministic uniform [0,1) from (salt, seed, read id); independent of read order."""
    h = hashlib.blake2b(f"{hash_key(seed, salt)}:{name}".encode(), digest_size=8).digest()
    return int.from_bytes(h, "big") / 2.0 ** 64


def keep(name: str, seed: int, frac: float, salt: str = DEFAULT_SALT) -> bool:
    return u_of(name, seed, salt) < frac


def _count_bases(lines, fastq: bool) -> int:
    n = 0
    for i, l in enumerate(lines):
        if fastq:
            if i % 4 == 1:
                n += len(l.strip())
        elif not l.startswith(b">"):
            n += len(l.strip())
    return n


def estimate_bases(path, p: Params) -> tuple:
    """(estimated total bases, exact: bool). Reads at most p.size_probe_bytes uncompressed from the start."""
    path = str(path)
    size = os.path.getsize(path)
    gz = path.endswith(".gz")
    raw = open(path, "rb")
    f = gzip.GzipFile(fileobj=raw) if gz else raw
    try:
        lines, got, fastq = [], 0, None
        eof = True
        for l in f:
            if fastq is None:
                fastq = l.startswith(b"@")
            lines.append(l)
            got += len(l)
            if got >= p.size_probe_bytes:
                eof = False
                break
        consumed = raw.tell() if gz else got
    finally:
        raw.close()
    if fastq is None:
        return 0, True
    if fastq:
        lines = lines[: len(lines) - len(lines) % 4]
    b = _count_bases(lines, bool(fastq))
    if eof:
        return b, True
    return int(b * size / max(1, consumed)), False


def _filter_block(args) -> tuple:
    """Worker: blob of whole 4-line FASTQ records -> (kept text bytes, n, bases). Mirrors the serial writer exactly."""
    blob, seed, frac = args
    ls = blob.split(b"\n")
    if ls and ls[-1] == b"":
        ls.pop()
    if len(ls) % 4:
        raise ValueError("fastq block not a multiple of 4 lines")
    out, n, b = [], 0, 0
    pre = f"{seed}:".encode()
    for i in range(0, len(ls), 4):
        h, s, pl, q = ls[i], ls[i + 1].strip(), ls[i + 2], ls[i + 3].strip()
        if h[:1] != b"@" or pl[:1] != b"+" or len(s) != len(q):
            raise ValueError("irregular fastq")
        parts = h[1:].split(None, 1)
        name = parts[0] if parts else b""
        if frac < 1.0 and int.from_bytes(hashlib.blake2b(pre + name, digest_size=8).digest(), "big") / 2.0 ** 64 >= frac:
            continue
        desc = parts[1] if len(parts) > 1 else b""
        n += 1
        b += len(s)
        out.append(b"@" + name + (b" " + desc if desc else b"") + b"\n" + s + b"\n+\n" + q + b"\n")
    return b"".join(out), n, b


_SHM: dict = {}


def _filter_shm(args) -> tuple:
    """Worker: attach (cached) the shared-memory slot, filter its first nbytes."""
    from multiprocessing import shared_memory
    name, nbytes, seed, frac = args
    sm = _SHM.get(name)
    if sm is None:
        sm = _SHM[name] = shared_memory.SharedMemory(name=name)
    return _filter_block((bytes(sm.buf[:nbytes]), seed, frac))


def _open_gz(path: str):
    if path.endswith(".gz"):
        try:
            from isal import igzip      # ISA-L inflate ~3.7x faster than zlib on a single-stream gz (S10 measured 650 vs 175 MB/s); pigz -d is no faster
            return igzip.open(path, "rb")
        except ImportError:
            return gzip.open(path, "rb")
    return open(path, "rb")


def _sample_parallel(paths, tmp, frac: float, p: Params, workers: int, key: str | None = None):
    """Returns (n, bases) or None when the input is not plain 4-line FASTQ (caller falls back to the serial path).
    Main thread: inflate into a shared-memory ring slot (no pickling) and cut at 4-line record boundaries; workers filter."""
    import collections
    import multiprocessing as mp
    from multiprocessing import shared_memory
    for x in paths:
        with _open_gz(x) as f:
            if f.read(1) != b"@":
                return None
    key = str(p.seed) if key is None else key            # hash prefix, see hash_key
    blk, slack = 16 << 20, 8 << 20
    nslot = 2 * workers + 2
    slots = [shared_memory.SharedMemory(create=True, size=blk + slack) for _ in range(nslot)]
    n = b = 0
    ctx = mp.get_context("fork")
    q = collections.deque()
    ok = True
    try:
        with ctx.Pool(workers) as pool, open(tmp, "wb") as fo:
            def drain(limit):
                nonlocal n, b
                while len(q) > limit:
                    o, nn, bb = q.popleft().get()
                    fo.write(o)
                    n += nn
                    b += bb
            try:
                k = 0
                for x in paths:
                    carry = b""
                    with _open_gz(x) as src:
                        while True:
                            drain(nslot - 2)
                            sm = slots[k % nslot]
                            mv = sm.buf
                            if len(carry) > slack:
                                raise ValueError("record too long")
                            mv[:len(carry)] = carry
                            got = src.readinto(mv[len(carry):len(carry) + blk])
                            if not got:
                                break
                            total = len(carry) + got
                            tb = bytes(mv[:total])
                            r = tb.count(b"\n") % 4
                            pos = tb.rfind(b"\n")
                            for _ in range(r):
                                pos = tb.rfind(b"\n", 0, pos) if pos > 0 else -1
                            cut = pos + 1
                            carry = tb[cut:]
                            if cut > 0:
                                q.append(pool.apply_async(_filter_shm, ((sm.name, cut, key, frac),)))
                                k += 1
                        if carry.strip():
                            tail = carry if carry.endswith(b"\n") else carry + b"\n"
                            drain(0)
                            o, nn, bb = _filter_block((tail, key, frac))
                            fo.write(o)
                            n += nn
                            b += bb
                drain(0)
            except ValueError:
                pool.terminate()
                ok = False
    finally:
        for sm in slots:
            sm.close()
            sm.unlink()
    return (n, b) if ok else None


def sample(paths, outdir, p: Params, max_bases: int | None = None, force: bool = False,
           salt: str = DEFAULT_SALT) -> dict:
    """Returns info {path, sampled, est_bases, exact, frac, n_reads, bases}. Single input under the limit: path is the input itself.
    salt: hash domain (see hash_key); a subset of an already-sampled file must pass its own salt."""
    paths = [str(x) for x in paths]
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    limit = p.max_input_bases if max_bases is None else max_bases
    ests = [estimate_bases(x, p) for x in paths]
    est = sum(e[0] for e in ests)
    exact = all(e[1] for e in ests)
    info = {"est_bases": est, "exact": exact, "limit": limit, "seed": p.seed, "salt": salt}
    key = hash_key(p.seed, salt)
    if est <= limit and len(paths) == 1 and not force:
        info.update(path=paths[0], sampled=False, frac=1.0)
        return info
    frac = 1.0 if est <= limit else limit / est
    out = outdir / "reads.fq"
    n = b = 0
    tmp = out.with_name(out.name + ".tmp")
    if p.sample_backend == "c":
        from mtasm.reads import fastsample
        rr = fastsample.sample_c(paths, tmp, frac, p, key=key)
        if rr is not None:
            os.replace(tmp, out)
            info.update(path=str(out), sampled=frac < 1.0, frac=frac, n_reads=rr[0], bases=rr[1], backend="c")
            return info
    elif p.sample_backend != "python":
        raise ValueError(f"unknown sample_backend {p.sample_backend!r}")
    workers = p.sample_workers if p.sample_workers >= 0 else (min(p.threads, 24) if p.threads > 1 else 0)
    if workers > 1 and frac < 1.0:
        rr = _sample_parallel(paths, tmp, frac, p, workers, key=key)
        if rr is not None:
            os.replace(tmp, out)
            info.update(path=str(out), sampled=True, frac=frac, n_reads=rr[0], bases=rr[1])
            return info
    with open(tmp, "w") as fo:
        for x in paths:
            for r in read_fastx(x):
                if frac >= 1.0 or keep(r.name, p.seed, frac, salt):
                    n += 1
                    b += len(r.seq)
                    q = r.qual if r.qual is not None else "I" * len(r.seq)
                    fo.write(f"@{r.name}{' ' + r.desc if r.desc else ''}\n{r.seq}\n+\n{q}\n")
    os.replace(tmp, out)
    info.update(path=str(out), sampled=frac < 1.0, frac=frac, n_reads=n, bases=b)
    return info
