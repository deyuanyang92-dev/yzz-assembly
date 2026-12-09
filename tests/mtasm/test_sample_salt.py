"""Sampler hash domain separation (salt): nested hash subsets must not reuse the level-1 hash."""
import hashlib
import pytest
from mtasm.config import Params
from mtasm.reads import fastsample, sample as smp
from mtasm.reads import seed as sd

N = 200_000
NAMES = [f"m64011_190830_220126/{i}/ccs" for i in range(N)]


def _old_u(name, seed):
    h = hashlib.blake2b(f"{seed}:{name}".encode(), digest_size=8).digest()
    return int.from_bytes(h, "big") / 2.0 ** 64


def test_default_salt_equals_old_formula():
    for nm in NAMES[:2000] + ["", "a b", "x" * 300]:
        for seed in (1, 7):
            assert smp.u_of(nm, seed) == _old_u(nm, seed) == smp.u_of(nm, seed, "sample")
            assert smp.keep(nm, seed, 0.3) == (_old_u(nm, seed) < 0.3)


def test_cascade_with_new_salt_shrinks():
    lvl1 = [n for n in NAMES if smp.keep(n, 1, 0.05)]
    same = [n for n in lvl1 if smp.keep(n, 1, 0.20)]                    # the old flaw: everything passes again
    lvl2 = [n for n in lvl1 if smp.keep(n, 1, 0.20, salt="synsub")]
    assert len(same) == len(lvl1)
    assert 0 < len(lvl2) < len(lvl1)
    exp = N * 0.05 * 0.20                                               # 2000; sd ~ 44.6
    assert abs(len(lvl2) - exp) < 5 * (exp ** 0.5)
    assert abs(len(lvl2) / len(lvl1) - 0.20) < 0.03


def test_salt_determinism_and_independence():
    a1 = {n for n in NAMES if smp.keep(n, 1, 0.3, salt="synsub")}
    a2 = {n for n in NAMES if smp.keep(n, 1, 0.3, salt="synsub")}
    b = {n for n in NAMES if smp.keep(n, 1, 0.3, salt="norm")}
    d = {n for n in NAMES if smp.keep(n, 1, 0.3)}
    assert a1 == a2 and a1 != b
    exp = N * 0.3 * 0.3                                                 # 18000; sd ~ 119
    for x, y in ((a1, b), (a1, d), (b, d)):
        assert abs(len(x & y) - exp) < 5 * (exp * (1 - 0.09)) ** 0.5


def _fq(path, n=20_000, L=50):
    with open(path, "w") as f:
        for i in range(n):
            f.write(f"@r{i}/ccs d\n{('ACGT' * L)[:L]}\n+\n{'I' * L}\n")
    return path


def _p(backend, limit, **kw):
    p = Params()
    p.max_input_bases, p.sample_backend = limit, backend
    for k, v in kw.items():
        setattr(p, k, v)
    return p


def test_sample_file_cascade_python(tmp_path):
    fq = _fq(tmp_path / "a.fq")                                         # 1.0 Mb
    p1 = _p("python", 200_000, sample_workers=0)
    i1 = smp.sample([str(fq)], tmp_path / "s1", p1)
    # old behaviour: same salt on the level-1 output keeps every read
    i_same = smp.sample([i1["path"]], tmp_path / "same", p1, max_bases=i1["bases"] // 2, force=True)
    assert i_same["n_reads"] == i1["n_reads"]
    i2 = smp.sample([i1["path"]], tmp_path / "s2", p1, max_bases=i1["bases"] // 2, salt="synsub")
    assert i2["sampled"] and i2["salt"] == "synsub"
    assert 0.35 < i2["n_reads"] / i1["n_reads"] < 0.65


@pytest.mark.skipif(fastsample.binary() is None, reason="no C compiler")
@pytest.mark.parametrize("salt", ["sample", "synsub"])
def test_backends_agree_with_salt(tmp_path, salt):
    fq = _fq(tmp_path / "a.fq")
    outs = {}
    for name, p in {"py": _p("python", 300_000, sample_workers=0),
                    "py_par": _p("python", 300_000, sample_workers=3, threads=4),
                    "c": _p("c", 300_000, threads=1)}.items():
        info = smp.sample([str(fq)], tmp_path / name, p, salt=salt)
        outs[name] = open(info["path"], "rb").read()
    assert outs["py"] == outs["py_par"] == outs["c"]
    names = [l[1:].split()[0] for l in outs["py"].decode().splitlines()[::4]]
    assert names == [f"r{i}/ccs" for i in range(20_000) if smp.keep(f"r{i}/ccs", 1, 300_000 / 1_000_000, salt)]


def test_seed_syncasm_passes_synsub_salt(tmp_path, monkeypatch):
    seen = []
    real = smp.sample

    def spy(*a, **kw):
        seen.append(kw.get("salt"))
        return real(*a, **kw)
    monkeypatch.setattr(sd.smp, "sample", spy)

    def fake(reads, p, wd, retry=True):
        r = sd.SeedResult()
        r.status = "ok"
        return r
    monkeypatch.setattr(sd, "_seed_syncasm_on", fake)
    fq = _fq(tmp_path / "r.fq", 2000, 100)
    sd.seed_syncasm(str(fq), Params(syncasm_max_bases=50_000), tmp_path / "w")
    assert seen == ["synsub"]


def test_recruit_normalise_uses_own_salt():
    from mtasm.reads.recruit import normalise
    ids = {n: 10_000 for n in NAMES[:20_000] if smp.keep(n, 1, 0.5)}  # already a level-1 sample at 0.5
    p = Params()
    kept, depth, sub, _ = normalise(ids, 1000, p)
    assert sub
    frac = p.target_depth / depth
    assert set(kept) == {k for k in ids if smp.keep(k, p.seed, frac, salt="norm")}
