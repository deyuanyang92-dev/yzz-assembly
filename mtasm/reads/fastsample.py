"""S11 sampler backend (docs/SAMPLER_opus.md): <decompressor> | mtasm_sample (C) -> reads.fq.
Selection rule and output bytes are identical to the Python backend (sample._filter_block):
keep a record iff blake2b-64("<seed>:" + read name) / 2^64 < frac. The decision depends only on (seed, name), so the
sample is independent of file order (no bias when reads are clustered in the file), of thread count and of the
decompressor. The whole file is always read: no prefix / block sampling (clustered files, e.g. ERR14835533, make
both biased or very noisy; measured in SAMPLER_opus.md).
Returns None when the backend cannot run (no C compiler, input not plain 4-line FASTQ); the caller falls back."""
from __future__ import annotations
import hashlib
import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

_SRC = Path(__file__).with_name("mtasm_sample.c")
_RGZ_CLI = "import sys; from rapidgzip import cli; sys.exit(cli())"
_ISAL_CAT = "import sys, shutil; from isal import igzip; shutil.copyfileobj(igzip.open(sys.argv[1], 'rb'), sys.stdout.buffer, 8 << 20)"


def binary() -> str | None:
    """Path of the compiled sampler (cached by source hash under $MTASM_CACHE or ~/.cache/mtasm), None if no compiler."""
    src = _SRC.read_bytes()
    h = hashlib.sha1(src).hexdigest()[:12]
    cache = Path(os.environ.get("MTASM_CACHE") or Path.home() / ".cache" / "mtasm")
    exe = cache / f"mtasm_sample-{h}"
    if exe.is_file() and os.access(exe, os.X_OK):
        return str(exe)
    cc = shutil.which(os.environ.get("CC", "cc")) or shutil.which("gcc")
    if not cc:
        return None
    cache.mkdir(parents=True, exist_ok=True)
    tmp = cache / f".mtasm_sample-{h}.{os.getpid()}"
    r = subprocess.run([cc, "-O2", "-o", str(tmp), str(_SRC)], capture_output=True)
    if r.returncode != 0 or not tmp.is_file():
        tmp.unlink(missing_ok=True)
        return None
    os.replace(tmp, exe)
    return str(exe)


def decompressor(path: str, choice: str = "auto", threads: int = 1, rgz_threads: int = 16) -> list | None:
    """argv that writes the decompressed file to stdout; None = plain file (read directly).
    auto: rapidgzip (parallel inflate of one gzip stream) when installed and threads >= 4, else isal, pigz, gzip."""
    if not path.endswith(".gz"):
        return None
    have_rgz = importlib.util.find_spec("rapidgzip") is not None
    have_isal = importlib.util.find_spec("isal") is not None
    if choice == "auto":
        choice = "rapidgzip" if have_rgz and threads >= 4 else "isal" if have_isal else "pigz" if shutil.which("pigz") else "gzip"
    if choice == "rapidgzip":
        if not have_rgz:
            raise RuntimeError("--sample-decomp rapidgzip: python module rapidgzip not installed")
        # --verify: keep the gzip CRC check (isal/pigz/gzip always check it)
        return [sys.executable, "-c", _RGZ_CLI, "-P", str(max(1, min(threads, rgz_threads))), "--chunk-size", "1024",
                "--verify", "-dc", path]   # 1 MiB chunks: RSS 1.3 GB instead of 3.0 GB at -P 16 on ERR14835533 (8.6x ratio), same speed
    if choice == "isal":
        if not have_isal:
            raise RuntimeError("--sample-decomp isal: python module isal not installed")
        # 8 MB copies: about 25% faster into a pipe than "python -m isal.igzip -dc" (S11, ERR8575393: 77 vs 100 s)
        return [sys.executable, "-c", _ISAL_CAT, path]
    if choice in ("pigz", "gzip"):
        return [choice, "-dc", path]
    raise ValueError(f"unknown decompressor {choice!r}")


def sample_c(paths, tmp, frac: float, p, key: str | None = None) -> tuple | None:
    """(n_reads, bases) written to tmp, or None (backend unavailable / input not plain 4-line FASTQ).
    key: hash prefix (sample.hash_key; default str(p.seed)); the C sampler hashes "<key>:" + name."""
    key = str(p.seed) if key is None else key
    if len(key) > 60:                       # mtasm_sample.c prefix buffer is 64 bytes
        return None
    exe = binary()
    if exe is None:
        return None
    for x in paths:
        from mtasm.reads.sample import _open_gz
        with _open_gz(x) as f:
            if f.read(1) != b"@":
                return None
    n = b = 0
    stats = str(tmp) + ".stats"
    with open(tmp, "wb") as fo:
        for x in paths:
            dc = decompressor(x, p.sample_decomp, p.threads, p.sample_rgz_threads)
            src = open(x, "rb") if dc is None else None
            derr_f = open(str(tmp) + ".decomp.err", "w+b")      # a file, not a pipe: no deadlock on a chatty decompressor
            dp = None if dc is None else subprocess.Popen(dc, stdout=subprocess.PIPE, stderr=derr_f)
            fo.flush()
            sp = subprocess.Popen([exe, key, repr(float(frac)), stats], stdin=src or dp.stdout, stdout=fo,
                                  stderr=subprocess.PIPE)
            if dp is not None:
                dp.stdout.close()           # sampler owns the read end
            _, serr = sp.communicate()
            derr = b""
            if dp is not None:
                dp.wait()                   # a sampler that stopped early closed the pipe: dp ends with EPIPE / SIGPIPE
            derr_f.seek(0)
            derr = derr_f.read()
            derr_f.close()
            os.unlink(derr_f.name)
            if src is not None:
                src.close()
            if dp is not None and dp.returncode != 0:
                pipe = dp.returncode == -13 or b"roken pipe" in derr or b"BrokenPipe" in derr or b"Pipe to stdout was broken" in derr
                if not (pipe and sp.returncode != 0):
                    raise RuntimeError(f"decompression failed on {x} ({' '.join(dc[:3])[:80]}): "
                                       f"{derr.decode(errors='replace').strip()[-500:]}")
            if sp.returncode == 3:
                os.unlink(stats) if os.path.exists(stats) else None
                return None
            if sp.returncode != 0:
                raise RuntimeError(f"mtasm_sample failed on {x}: {serr.decode(errors='replace').strip()}")
            nn, bb = open(stats).read().split()
            n += int(nn)
            b += int(bb)
    os.unlink(stats)
    return n, b
