import random
import numpy as np
from mtasm.config import Params
from mtasm.sdbg.syncmer import sketch, sketch_many
from mtasm.io.fastx import revcomp


def _rand(n, seed=3):
    return "".join(random.Random(seed).choices("ACGT", k=n))


def test_canonical_strand_symmetric():
    p = Params()
    s = _rand(20000)
    a = sketch(s, p.sync_k, p.sync_s, p.sync_delta)
    b = sketch(revcomp(s), p.sync_k, p.sync_s, p.sync_delta)
    assert len(a) > 100
    assert sorted(a["hash"].tolist()) == sorted(b["hash"].tolist())
    # positions mirror: k-mer at pos i on s sits at n-k-i on revcomp(s), strand flips
    n, k = len(s), p.sync_k
    ma = {int(h): (int(q), int(t)) for h, q, t in zip(a["hash"], a["pos"], a["strand"])}
    for h, q, t in zip(b["hash"], b["pos"], b["strand"]):
        pa, ta = ma[int(h)]
        assert pa == n - k - int(q) and ta != int(t)


def test_density_within_20pct():
    p = Params()
    s = _rand(300000, seed=5)
    allv = sketch(s, p.sync_k, p.sync_s, 1.0)
    dens_closed = len(allv) / len(s)
    exp = 2 / (p.sync_k - p.sync_s + 1)
    assert abs(dens_closed - exp) / exp < 0.2
    kept = sketch(s, p.sync_k, p.sync_s, p.sync_delta)
    assert abs(len(kept) / len(allv) - p.sync_delta) / p.sync_delta < 0.2


def test_n_masks_kmers_and_sketch_many_matches():
    p = Params()
    s1, s2 = _rand(5000, 1), _rand(7000, 2)
    s1n = s1[:2000] + "N" * 30 + s1[2030:]
    a = sketch(s1n, p.sync_k, p.sync_s, 1.0)
    assert not any(2000 - p.sync_k < q < 2030 for q in a["pos"])
    many = sketch_many([s1, s2], p.sync_k, p.sync_s, p.sync_delta)
    for m, s in zip(many, (s1, s2)):
        assert np.array_equal(m, sketch(s, p.sync_k, p.sync_s, p.sync_delta))
