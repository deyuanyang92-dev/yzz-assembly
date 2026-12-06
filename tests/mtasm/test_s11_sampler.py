"""S11 sampler backend (docs/SAMPLER_opus.md): C backend == Python backend byte for byte; thread / decompressor invariance."""
import gzip
import random
import pytest
from mtasm.config import Params
from mtasm.reads import fastsample, sample as smp

pytestmark = pytest.mark.skipif(fastsample.binary() is None, reason="no C compiler")


def _fq(path, n=3000, seed=5):
    rng = random.Random(seed)
    with open(path, "w") as f:
        for i in range(n):
            nm = "m%d_%s/%d/ccs" % (i, "x" * rng.choice([0, 7, 130, 300]), i)
            d = rng.choice(["", " desc a", "\tdesc\tb", "  lead", "  "])
            L = rng.randint(1, 400)
            s = "".join(rng.choice("ACGT") for _ in range(L))
            f.write("@%s%s\n%s\n+%s\n%s\n" % (nm, d, s, rng.choice(["", "x"]), "I" * L))
    return path


def _p(backend, **kw):
    p = Params()
    p.max_input_bases, p.sample_backend = 150_000, backend
    for k, v in kw.items():
        setattr(p, k, v)
    return p


@pytest.mark.parametrize("gz", [False, True])
def test_c_equals_python(tmp_path, gz):
    fq = _fq(tmp_path / "a.fq")
    if gz:
        with open(fq, "rb") as a, gzip.open(str(fq) + ".gz", "wb") as b:
            b.write(a.read())
        fq = str(fq) + ".gz"
    outs = {}
    for name, p in {"py_serial": _p("python", sample_workers=0), "py_par": _p("python", sample_workers=3, threads=4),
                    "c": _p("c", threads=1), "c_t8": _p("c", threads=8)}.items():
        i = smp.sample([fq], tmp_path / name, p, force=True)
        assert i["sampled"] and 0 < i["frac"] < 1
        outs[name] = (open(i["path"], "rb").read(), i["n_reads"], i["bases"])
    assert outs["c"] == outs["c_t8"] == outs["py_par"]
    assert outs["c"][1] > 0


@pytest.mark.parametrize("dec", ["rapidgzip", "isal", "pigz", "gzip"])
def test_decompressor_invariant(tmp_path, dec):
    if dec == "isal":
        pytest.importorskip("isal")
    fq = _fq(tmp_path / "a.fq")
    with open(fq, "rb") as a, gzip.open(str(fq) + ".gz", "wb") as b:
        b.write(a.read())
    ref = smp.sample([fq], tmp_path / "plain", _p("c"), force=True)
    try:
        i = smp.sample([str(fq) + ".gz"], tmp_path / dec, _p("c", sample_decomp=dec), force=True)
    except RuntimeError as e:          # tool not installed on this machine
        pytest.skip(str(e))
    assert open(i["path"], "rb").read() == open(ref["path"], "rb").read()


def test_multi_input_and_fallback(tmp_path):
    a, b = _fq(tmp_path / "a.fq", 800, 1), _fq(tmp_path / "b.fq", 800, 2)
    pc = smp.sample([a, b], tmp_path / "c", _p("c"), force=True)
    pp = smp.sample([a, b], tmp_path / "p", _p("python", sample_workers=2, threads=2), force=True)
    assert open(pc["path"], "rb").read() == open(pp["path"], "rb").read() and pc.get("backend") == "c"
    fa = tmp_path / "x.fa"                       # FASTA: c backend declines, python path samples it
    fa.write_text("".join(f">r{i}\n{'ACGT' * 100}\n" for i in range(1000)))
    i = smp.sample([fa], tmp_path / "f", _p("c"), force=True)
    assert i.get("backend") is None and i["n_reads"] > 0


@pytest.mark.parametrize("dec", ["isal", "gzip"])
def test_multiline_fastq_gz_falls_back(tmp_path, dec):
    """Irregular (wrapped) FASTQ big enough to fill the pipe: sampler exits 3, the decompressor dies of EPIPE -> fallback, no error."""
    if dec == "isal":
        pytest.importorskip("isal")                 # python module isal (not the igzip binary) backs --sample-decomp isal
    fq = tmp_path / "w.fq"
    with open(fq, "w") as f:
        for i in range(4000):
            f.write(f"@r{i}\n" + "ACGTACGTAC\n" * 30 + "+\n" + "IIIIIIIIII\n" * 30)
    with open(fq, "rb") as a, gzip.open(str(fq) + ".gz", "wb") as b:
        b.write(a.read())
    assert fastsample.sample_c([str(fq) + ".gz"], tmp_path / "o.fq", 0.5, _p("c", sample_decomp=dec)) is None


def test_corrupt_gz_raises(tmp_path):
    fq = _fq(tmp_path / "a.fq")
    raw = gzip.compress(open(fq, "rb").read())
    bad = tmp_path / "bad.fq.gz"
    bad.write_bytes(raw[: len(raw) // 2])
    with pytest.raises(RuntimeError):           # decompressor exit code is checked, never silently truncated
        fastsample.sample_c([str(bad)], tmp_path / "o.fq", 0.5, _p("c", sample_decomp="gzip"))
