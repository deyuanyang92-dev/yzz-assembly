"""Closed-syncmer sketching with numpy (DESIGN 5.3).

A k-mer is a closed syncmer if its smallest s-mer (by splitmix64 hash of the canonical s-mer) sits at the first or
last offset. Canonical s-mers make the rule strand-symmetric. A universe filter (hash < delta * 2^64 on the canonical
k-mer) then thins the set. Everything is vectorised; many reads are sketched in one pass (joined by 'N').
"""
from __future__ import annotations
import numpy as np

DT = np.dtype([("pos", "<i4"), ("hash", "<u8"), ("strand", "i1")])
_C0 = np.uint64(0x9E3779B97F4A7C15)
_C1 = np.uint64(0xBF58476D1CE4E5B9)
_C2 = np.uint64(0x94D049BB133111EB)

_TABLE = np.full(256, 255, dtype=np.uint8)
for _i, _ch in enumerate("ACGT"):
    _TABLE[ord(_ch)] = _i
    _TABLE[ord(_ch.lower())] = _i


def splitmix64(x: np.ndarray) -> np.ndarray:
    with np.errstate(over="ignore"):
        z = x.astype(np.uint64) + _C0
        z = (z ^ (z >> np.uint64(30))) * _C1
        z = (z ^ (z >> np.uint64(27))) * _C2
        return z ^ (z >> np.uint64(31))


def encode(seq: str) -> np.ndarray:
    return _TABLE[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def _vals(c: np.ndarray, k: int):
    """Forward and reverse-complement 2-bit values of every k-mer (invalid bases count as A).
    Built by doubling (blocks of 1,2,4,8,16 bases) instead of k passes."""
    n = len(c) - k + 1
    cc = np.where(c > 3, 0, c).astype(np.uint64)
    fw = {1: cc}
    rv = {1: np.uint64(3) - cc}
    q = 1
    while 2 * q <= k:
        a, b = fw[q], rv[q]
        fw[2 * q] = (a[:-q] << np.uint64(2 * q)) | a[q:]
        rv[2 * q] = b[:-q] | (b[q:] << np.uint64(2 * q))
        q *= 2
    fwd = np.zeros(n, dtype=np.uint64)
    rc = np.zeros(n, dtype=np.uint64)
    off, rem = 0, k
    for q in sorted(fw, reverse=True):
        while rem >= q:
            fwd = (fwd << np.uint64(2 * q)) | fw[q][off:off + n]
            rc |= rv[q][off:off + n] << np.uint64(2 * off)
            off += q
            rem -= q
    return fwd, rc


def _slide_min(h: np.ndarray, w: int, N: int) -> np.ndarray:
    """min of h[i:i+w] for i in range(N) (h has length N + w - 1)."""
    q = 1
    m = h
    while 2 * q <= w:
        m = np.minimum(m[:-q], m[q:])
        q *= 2
    if q == w:
        return m[:N]
    return np.minimum(m[:N], m[w - q:w - q + N])


def _sketch_codes(c: np.ndarray, k: int, s: int, delta: float) -> np.ndarray:
    n = len(c)
    if n < k:
        return np.empty(0, dtype=DT)
    N = n - k + 1
    bad = np.concatenate([[0], np.cumsum(c > 3)])
    valid = (bad[k:k + N] - bad[:N]) == 0
    sf, sr = _vals(c, s)
    hs = splitmix64(np.minimum(sf, sr))
    w = k - s + 1
    m = _slide_min(hs, w, N)
    sel = valid & ((hs[:N] == m) | (hs[w - 1:w - 1 + N] == m))
    kf, kr = _vals(c, k)
    canon = np.minimum(kf, kr)
    h = splitmix64(canon)
    if delta < 1.0:
        thr = np.uint64(min(int(delta * 2.0 ** 64), 2 ** 64 - 1))
        sel &= h < thr
    idx = np.flatnonzero(sel)
    out = np.empty(len(idx), dtype=DT)
    out["pos"] = idx
    out["hash"] = h[idx]
    out["strand"] = (kr[idx] < kf[idx]).astype(np.int8)
    return out


def sketch(seq: str, k: int = 25, s: int = 11, delta: float = 0.25) -> np.ndarray:
    """Syncmers of one sequence: structured array (pos, hash, strand); strand 1 = reverse complement is canonical.
    delta=1.0 returns all closed syncmers."""
    return _sketch_codes(encode(seq), k, s, delta)


def sketch_many(seqs, k: int = 25, s: int = 11, delta: float = 0.25) -> list:
    """Sketch many sequences in one vectorised pass; returns one array per sequence (positions relative)."""
    seqs = list(seqs)
    if not seqs:
        return []
    big = "N".join(seqs)
    allv = _sketch_codes(encode(big), k, s, delta)
    lens = np.fromiter((len(x) for x in seqs), dtype=np.int64, count=len(seqs))
    starts = np.concatenate([[0], np.cumsum(lens + 1)])[:-1]
    cut = np.searchsorted(allv["pos"], np.concatenate([starts, [starts[-1] + lens[-1] + 1]]))
    out = []
    for i in range(len(seqs)):
        a = allv[cut[i]:cut[i + 1]].copy()
        a["pos"] -= starts[i]
        out.append(a)
    return out
