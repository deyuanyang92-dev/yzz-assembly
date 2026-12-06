"""PERF 5a/5b/5c (docs/IDEAS_FROM_ORGCYCLER.md): numpy coverage, cached self_overlaps, block-scan _write_reads. Results must equal the old code."""
import gzip
import random
import numpy as np
import pytest
from mtasm.config import Params
from mtasm.core import circ
from mtasm.core.polish import coverage_from_ranges
from mtasm.reads import recruit


def _loop_cov(L, ranges):
    cov = np.zeros(L, np.int64)
    for t, n in ranges:
        for x in range(t, t + n):
            cov[x % L] += 1
    return cov


@pytest.mark.parametrize("seed", range(5))
def test_polish_numpy_cov_matches_loop(seed):
    rnd = random.Random(seed)
    L = rnd.randint(1, 300)
    ranges = [(rnd.randint(0, 2 * L), rnd.choice([0, 1, 2, rnd.randint(1, L), rnd.randint(L, 3 * L + 5)])) for _ in range(60)]
    assert np.array_equal(coverage_from_ranges(L, ranges), _loop_cov(L, ranges))


def test_polish_numpy_cov_edge():
    assert coverage_from_ranges(5, []).tolist() == [0] * 5
    assert coverage_from_ranges(0, [(0, 3)]).size == 0
    assert coverage_from_ranges(4, [(3, 3)]).tolist() == [1, 1, 0, 1]      # wraps over the origin
    assert coverage_from_ranges(4, [(1, 4)]).tolist() == [1, 1, 1, 1]      # exactly L


def _repeat_seq(seed=3):
    rnd = random.Random(seed)
    core = "".join(rnd.choice("ACGT") for _ in range(3000))
    return core + core[:400]                                                  # terminal repeat -> a self-overlap candidate


def test_self_overlaps_cached_identical(monkeypatch):
    p = Params()
    seq = _repeat_seq()
    circ._SO_CACHE.clear()
    first = circ.self_overlaps(seq, p)
    assert first                                                              # the test is vacuous without a candidate
    calls = []
    real = circ._shift_candidates
    monkeypatch.setattr(circ, "_shift_candidates", lambda s, q: calls.append(1) or real(s, q))
    second = circ.self_overlaps(seq, p)
    assert not calls and second == first
    second[0].shift += 1                                                       # callers get copies: the cache is not corrupted
    assert circ.self_overlaps(seq, p) == first


def test_self_overlaps_cache_keyed_by_params():
    seq = _repeat_seq()
    circ._SO_CACHE.clear()
    a = circ.self_overlaps(seq, Params())
    b = circ.self_overlaps(seq, Params(hint_min_overlap=10 ** 6))
    assert a and not b


def _fq(path, n, seed=1, gz=False, tail_newline=True):
    rnd = random.Random(seed)
    recs = []
    for i in range(n):
        s = "".join(rnd.choice("ACGT") for _ in range(rnd.randint(20, 90)))
        desc = " desc=%d" % i if i % 3 == 0 else ""
        recs.append(f"@r{i}{desc}\n{s}\n+\n{'I' * len(s)}\n")
    txt = "".join(recs)
    if not tail_newline:
        txt = txt[:-1]
    (gzip.open if gz else open)(path, "wb").write(txt.encode())
    return n


@pytest.mark.parametrize("gz", [False, True])
@pytest.mark.parametrize("tail_newline", [True, False])
def test_write_reads_matches_reference(tmp_path, gz, tail_newline, monkeypatch):
    fq = tmp_path / ("a.fq.gz" if gz else "a.fq")
    n = _fq(fq, 2500, gz=gz, tail_newline=tail_newline)
    ids = {f"r{i}" for i in range(0, n, 7)} | {"r%d" % (n - 1), "r0", "nope"}
    small = recruit._fastq_blocks
    monkeypatch.setattr(recruit, "_fastq_blocks", lambda r, bufsize=1 << 24: small(r, 997))   # many odd block boundaries
    got = recruit._write_reads(fq, ids, tmp_path / "new.fq")
    ref = recruit._write_reads_ref(fq, ids, tmp_path / "ref.fq")
    assert got[0] == ref[0] > 0 and got[1] == ref[1]
    new, old = (tmp_path / "new.fq").read_bytes(), (tmp_path / "ref.fq").read_bytes()
    assert new == old if tail_newline else new.rstrip(b"\n") == old.rstrip(b"\n")


def test_write_reads_fasta_fallback(tmp_path):
    fa = tmp_path / "a.fa"
    fa.write_text(">x\nACGT\n>y\nGGGG\n")
    assert recruit._write_reads(fa, {"y"}, tmp_path / "o.fq") == (1, 4)


def test_write_reads_corrupt_gz_raises(tmp_path):
    bad = tmp_path / "bad.fq.gz"
    bad.write_bytes(b"\x1f\x8b" + b"garbage" * 50)
    with pytest.raises(Exception):
        recruit._write_reads(bad, {"r0"}, tmp_path / "o.fq")
