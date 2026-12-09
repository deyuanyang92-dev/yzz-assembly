from pathlib import Path
from types import SimpleNamespace
import random

from mtasm import seqov, tools
from mtasm.config import Params
from mtasm.core import arbitrate as arb, circ
from mtasm.model import PathCand
from mtasm.reads import ec


def _metric(**kw):
    d = dict(id="x", source="sdbg", length=15_000, circular=True, kind="ring",
             span=2, zero_win=0, consist=1.0, edits_kb=0.0, pcg=13,
             frame_warn=[], foreign=False, veto=[])
    d.update(kw)
    return arb.Metric(**d)


def test_arb_each_veto_rule():
    p = Params()
    assert arb.veto(_metric(zero_win=1), p) == ["zero_cov"]
    assert arb.veto(_metric(span=1), p) == ["span"]
    assert arb.veto(_metric(consist=.89), p) == ["inconsistent"]
    assert arb.veto(_metric(length=50), p) == ["junk"]
    assert arb.veto(_metric(foreign=True), p) == ["foreign"]


def test_arb_frameshift_and_source_ties():
    p = Params()
    clean = _metric(id="clean")
    shifted = _metric(id="shifted", frame_warn=["ND2"])
    assert arb.rank_key(clean, p) > arb.rank_key(shifted, p)
    seed = _metric(id="same", source="seed")
    sdbg = _metric(id="same", source="sdbg")
    flye = _metric(id="same", source="flye")
    assert arb.rank_key(seed, p) > arb.rank_key(sdbg, p) > arb.rank_key(flye, p)


def test_sdbg_only_is_exact_legacy_list(tmp_path):
    p = Params(arb_sources="sdbg")
    cands = [PathCand(id="c0", seq="ACGT" * 1500, length=6000,
                      kind="ring", source="sdbg")]
    got, table = arb.arbitrate(cands, "unused.fq", {}, p, tmp_path)
    assert got is cands
    assert got[0] is cands[0]
    assert table[0]["legacy_sdbg_only"] is True


def test_arb_falls_back_after_failed_winner():
    p = Params(arb_max_tries=3)
    cs = [PathCand(id="a", kind="ring"), PathCand(id="b", kind="ring")]

    def build(c):
        verdict = "partial" if c.id == "a" else "circle"
        dec = SimpleNamespace(mt_circles=[SimpleNamespace(verdict=verdict)], mt_partial=[])
        return c.id, dec

    value, _dec, idx = arb.try_ordered(cs, build, p)
    assert (value, idx) == ("b", 1)


def test_overlap_banded_fallback_finds_two_percent_indels():
    rng = random.Random(7)
    a = "".join(rng.choice("ACGT") for _ in range(1000))
    b = list(a)
    for pos in sorted(rng.sample(range(50, 950), 10), reverse=True):
        del b[pos]
    for pos in sorted(rng.sample(range(50, 950), 10), reverse=True):
        b.insert(pos, rng.choice("ACGT"))
    b = "".join(b)
    middle = "".join(rng.choice("ACGT") for _ in range(4000))
    p = Params(overlap_identity=.97)
    assert seqov._overlap_aln_window(a, b, p)[0] < p.overlap_identity
    hit = circ.terminal_overlap(a + middle + b, p)
    assert hit is not None and hit.ov == 1000 and hit.identity >= p.overlap_identity


def test_ta_repeat_has_no_tiny_self_shift():
    assert all(x.shift >= 100 for x in circ._self_overlaps("TA" * 300, Params()))


def test_close_by_reads_creates_missing_workdir(tmp_path):
    """Regression: TemporaryDirectory(dir=workdir) needs an existing parent."""
    wd = tmp_path / "new" / "close_0"
    seq = "ACGT" * 300
    ring, info = arb.close_by_reads(seq, [("r0", seq[:600])], Params(), wd)
    assert wd.is_dir()
    assert ring is None
    assert info["hang"] == 0


def test_arbitration_small_data_uses_fresh_candidate_workdirs(tmp_path, monkeypatch):
    """Exercise close + polish + mapping with real minimap2 on fresh directories."""
    rng = random.Random(19)
    seq = "".join(rng.choice("ACGT") for _ in range(1200))
    seed = "".join(rng.choice("ACGT") for _ in range(1200))
    reads = tmp_path / "reads.fa"
    reads.write_text("".join(f">r{i}\n{seq[i * 100:i * 100 + 700]}\n" for i in range(5)))
    bait = tmp_path / "bait.fa"
    bait.write_text(f">bait\n{seed}\n")
    cands = [PathCand(id="s0", seq=seq, length=len(seq), kind="linear", source="sdbg")]
    p = Params(arb_sources="sdbg,seed", screen_min=1000, polish_rounds=1,
               span_min_reads=2, gene_min_node_len=100_000)

    # Gene annotation needs the external reference DB and is orthogonal to
    # this filesystem/integration regression.  Mapping and polishing remain
    # the real implementations and create their real temporary files.
    def genes(metrics, _p, wd):
        assert Path(wd).is_dir()
        for m in metrics:
            m.pcg = 1
    monkeypatch.setattr(arb, "_genes", genes)

    wd = tmp_path / "work" / "core"
    ordered, table = arb.arbitrate(cands, reads, {"bait_fa": str(bait)}, p, wd)
    assert len(ordered) == len(table) == 2
    assert (wd / "close_0").is_dir() and (wd / "close_1").is_dir()
    assert (wd / "eval_0").is_dir() and (wd / "eval_1").is_dir()
    assert (wd / "arb.tsv").is_file()


def _fq(path: Path, n=3):
    path.write_text("".join(f"@r{i}\nACGT\n+\nIIII\n" for i in range(n)))


def test_ec_missing_error_and_too_few_fall_back(tmp_path, monkeypatch):
    reads = tmp_path / "r.fq"
    _fq(reads)
    p = Params()
    monkeypatch.setattr(tools, "find", lambda _n: None)
    assert ec.correct(reads, p, tmp_path / "missing")[1]["ec_skipped"] == "hifiasm_missing"

    monkeypatch.setattr(tools, "find", lambda _n: "/fake/hifiasm")
    monkeypatch.setattr(tools, "run", lambda *a, **k: (_ for _ in ()).throw(tools.ToolError("boom")))
    assert ec.correct(reads, p, tmp_path / "error")[1]["ec_skipped"].startswith("error:")

    def few(cmd, **_kw):
        prefix = Path(cmd[cmd.index("-o") + 1])
        (Path(str(prefix) + ".ec.fa")).write_text(">x\nACGT\n")
    monkeypatch.setattr(tools, "run", few)
    assert ec.correct(reads, p, tmp_path / "few")[1]["ec_skipped"] == "few_ec_reads:1"


def test_ec_off_never_calls_tool(tmp_path, monkeypatch):
    reads = tmp_path / "r.fq"
    _fq(reads)
    monkeypatch.setattr(tools, "find", lambda _n: (_ for _ in ()).throw(AssertionError("tool lookup")))
    assert ec.correct(reads, Params(sdbg_ec="off"), tmp_path) == (None, {"ec": "off"})


def test_core_sdbg_gets_ec_but_evidence_gets_raw(tmp_path, monkeypatch):
    from mtasm import pipeline
    raw, corrected = tmp_path / "raw.fq", tmp_path / "ec.fa"
    _fq(raw)
    corrected.write_text(">ec0\nTTTT\n>ec1\nCCCC\n>ec2\nGGGG\n")
    p = Params(sdbg_ec="hifiasm", arb_sources="sdbg", repeat_mask="off", foreign_extra=False)
    run = SimpleNamespace(p=p, work=tmp_path / "work", prefix="x")
    seen = {}
    monkeypatch.setattr(ec, "correct", lambda *_a, **_k: (corrected, {"ec": "hifiasm"}))
    monkeypatch.setattr(pipeline.sg, "assemble", lambda seqs, _p: seen.setdefault("sdbg", list(seqs)) or [])
    monkeypatch.setattr(pipeline.th, "thread_assembly", lambda _c, _p: [])

    def candidates(_r, _p, reads, _wd):
        seen["candidates"] = reads
        return [], []
    monkeypatch.setattr(pipeline.paths, "candidates_from_sdbg", candidates)
    monkeypatch.setattr(pipeline.paths, "replicons",
                        lambda _c, reads, _p, **_kw: seen.setdefault("replicons", reads) and pipeline.paths.RepliconSet())

    def arbitration(cands, reads, *_a):
        seen["arbitrate"] = reads
        return cands, [{"legacy_sdbg_only": True}]
    monkeypatch.setattr(arb, "arbitrate", arbitration)

    def polish(_seqs, reads, *_a, **_kw):
        seen["polish"] = reads
        return {}
    monkeypatch.setattr(pipeline.pl, "polish_all", polish)
    monkeypatch.setattr(pipeline.sg, "export_graph", lambda *_a, **_k: (_ for _ in ()).throw(RuntimeError("diagnostic")))
    out = tmp_path / "result.json"
    pipeline._core(run, str(raw), "sdbg", {}, out, None, {})
    assert seen["sdbg"] == ["TTTT", "CCCC", "GGGG"]
    assert all(seen[k] == str(raw) for k in ("candidates", "arbitrate", "replicons", "polish"))
