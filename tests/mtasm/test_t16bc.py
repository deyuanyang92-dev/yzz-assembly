"""Regressions R1--R5 from the t16bc merge follow-up."""
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import json
import random

from mtasm import pipeline, tools
from mtasm.config import Params
from mtasm.core import arbitrate as arb
from mtasm.io.fastx import revcomp
from mtasm.model import PathCand
from mtasm.reads import ec, recruit
from mtasm.sdbg import graph as sg


def test_itr_reverse_orientation_is_not_a_self_bubble():
    rng = random.Random(7)
    repeat = "".join(rng.choice("ACGT") for _ in range(900))
    unique = "".join(rng.choice("ACGT") for _ in range(12_000))
    molecule = repeat + unique + revcomp(repeat)
    reads = []
    for i in range(0, len(molecule) - 6000, 250):
        read = molecule[i:i + 8000]
        reads.append(read if (i // 250) % 2 == 0 else revcomp(read))

    p = Params()
    sg.assemble(reads, p)
    graph = sg.SDBG(reads, sg.sketch_many(reads, p.sync_k, p.sync_s, p.sync_delta),
                    p, p.sdbg_ell[0], range(len(reads)), None, [0])
    assert not any(r.get("reason") == "homologous_collapse" for r in graph.removed_branches)
    assert int(graph.alive.sum()) >= 150


def _write_fastq(path: Path, lengths):
    path.write_text("".join(f"@r{i}\n{'A' * n}\n+\n{'I' * n}\n" for i, n in enumerate(lengths)))


def test_ec_dropped_reads_or_bases_falls_back_to_raw(tmp_path, monkeypatch):
    raw = tmp_path / "raw.fq"
    _write_fastq(raw, [100] * 10)
    monkeypatch.setattr(tools, "find", lambda _name: "/fake/hifiasm")

    def dropped_reads(cmd, **_kw):
        prefix = Path(cmd[cmd.index("-o") + 1])
        (Path(str(prefix) + ".ec.fa")).write_text("".join(f">r{i}\n{'A' * 100}\n" for i in range(8)))

    monkeypatch.setattr(tools, "run", dropped_reads)
    got, info = ec.correct(raw, Params(ec_min_keep_frac=0.9), tmp_path / "drop_reads")
    assert got is None and info == {"ec_skipped": "dropped_reads:8/10"}

    def dropped_bases(cmd, **_kw):
        prefix = Path(cmd[cmd.index("-o") + 1])
        (Path(str(prefix) + ".ec.fa")).write_text("".join(f">r{i}\n{'A' * 80}\n" for i in range(10)))

    monkeypatch.setattr(tools, "run", dropped_bases)
    got, info = ec.correct(raw, Params(ec_min_keep_frac=0.9), tmp_path / "drop_bases")
    assert got is None and info == {"ec_skipped": "dropped_reads:10/10"}


def test_ec_reused_workdir_cannot_resume_stale_reads(tmp_path, monkeypatch):
    first, second = tmp_path / "first.fq", tmp_path / "second.fq"
    first.write_text("@first\nAAAA\n+\nIIII\n")
    second.write_text("@second\nCCCC\n+\nIIII\n")
    monkeypatch.setattr(tools, "find", lambda _name: "/fake/hifiasm")

    def resume_prone_hifiasm(cmd, **_kw):
        prefix = Path(cmd[cmd.index("-o") + 1])
        cache = Path(str(prefix) + ".ec.bin")
        fa = Path(str(prefix) + ".ec.fa")
        if not cache.exists():
            name = Path(cmd[-1]).read_text().splitlines()[0][1:]
            cache.write_text(name)
        name = cache.read_text()
        fa.write_text(f">{name}\nAAAA\n")

    monkeypatch.setattr(tools, "run", resume_prone_hifiasm)
    p = Params(ec_min_reads=1)
    wd = tmp_path / "ec"
    assert [r.name for r in ec.read_fastx(ec.correct(first, p, wd)[0])] == ["first"]
    assert [r.name for r in ec.read_fastx(ec.correct(second, p, wd)[0])] == ["second"]


def test_local_normalise_caps_end_depth_separately():
    p = replace(Params(), max_depth=1, target_depth=30, norm_end_keep=2000)
    ids, hits = {}, {}
    for zone, start, n in (("left", 0, 506), ("mid", 7500, 506), ("right", 15_000, 506)):
        for i in range(n):
            name = f"{zone}{i}"
            ids[name] = 15_000
            hits[name] = [("bait", start, min(16_000, start + 1000), 16_000)]
    kept, _depth, subsampled, ends = recruit.normalise(ids, 16_000, p, hits)
    counts = {z: sum(name.startswith(z) for name in kept) for z in ("left", "mid", "right")}
    assert subsampled and ends == {"left": 506.0, "right": 506.0}
    assert 45 <= counts["left"] <= 75 and 45 <= counts["right"] <= 75
    assert 20 <= counts["mid"] <= 40


def test_recruit_more_maps_old_reads_before_local_normalise(tmp_path, monkeypatch):
    old, new, bait = tmp_path / "old.fq", tmp_path / "new.fq", tmp_path / "bait.fa"
    old.write_text("".join(f"@old{i}\n{'A' * 100}\n+\n{'I' * 100}\n" for i in range(10)))
    new.write_text("".join(f"@new{i}\n{'C' * 100}\n+\n{'I' * 100}\n" for i in range(100)))
    bait.write_text(">bait\n" + "A" * 1000 + "\n")

    def mapped(_bait, reads, _p, _wd):
        names = [r.name for r in recruit.read_fastx(reads)]
        at_end = str(reads) == str(old)
        start, end = (0, 500) if at_end else (400, 500)
        return ({n: 100 for n in names}, {n: [("bait", start, end, 1000)] for n in names})

    monkeypatch.setattr(recruit, "recruit_ids", mapped)
    p = replace(Params(), max_depth=1, target_depth=5, norm_end_keep=200, norm_end_cap_mult=2)
    res = recruit.recruit_more(new, [bait], old, 1000, p, tmp_path / "work")
    names = {r.name for r in recruit.read_fastx(res.rec_fq)}
    assert {f"old{i}" for i in range(10)} <= names


def test_all_vetoed_arbitration_uses_legacy_sdbg_decision(tmp_path, monkeypatch):
    raw = tmp_path / "raw.fq"
    _write_fastq(raw, [100] * 3)
    cands = [PathCand(id=f"s{i}", seq="ACGT" * 300, length=1200, kind="linear") for i in range(3)]
    p = replace(Params(), sdbg_ec="off", repeat_mask="off", foreign_extra=False)
    run = SimpleNamespace(p=p, work=tmp_path / "work", prefix="x")

    monkeypatch.setattr(pipeline.sg, "assemble", lambda *_a: [])
    monkeypatch.setattr(pipeline.th, "thread_assembly", lambda *_a: [])
    monkeypatch.setattr(pipeline.paths, "candidates_from_sdbg", lambda *_a: (cands, []))
    table = [{"id": f"other{i}", "veto": ["span"]} for i in range(3)]
    monkeypatch.setattr(arb, "arbitrate", lambda *_a: (list(reversed(cands)), table))
    seen = {}

    def replicons(got, *_a, **_kw):
        seen["ordered"] = got
        return pipeline.paths.RepliconSet()

    monkeypatch.setattr(pipeline.paths, "replicons", replicons)
    decision = SimpleNamespace(mt_circles=[], mt_partial=[], excluded=[], dropped_tiny=[], n_unresolved=0,
                               length_warnings=[], status="no_result", kind="", reasons=[], exit_code=1,
                               summary=lambda: "no_result")
    monkeypatch.setattr(pipeline.dc, "decide", lambda *_a, **_kw: decision)
    monkeypatch.setattr(pipeline.pl, "polish_all", lambda *_a, **_kw: {})
    monkeypatch.setattr(pipeline.sg, "export_graph", lambda *_a, **_kw: (_ for _ in ()).throw(RuntimeError("diagnostic")))

    out = tmp_path / "result.json"
    pipeline._core(run, str(raw), "sdbg", {}, out, None, {})
    result = json.loads(out.read_text())
    assert seen["ordered"] is cands
    assert result["arbitration"]["arb_fallback"] == "all_vetoed"
    assert result["arbitration"]["winner"] == "s0"


def test_resolved_linear_molecule_does_not_escalate():
    res = {"status": "complete", "reasons": ["broken"], "replicons": [{
        "role": "mt", "verdict": "linear_molecule", "reason": "broken",
        "depth": 30, "length": 15_000,
    }]}
    trigger, _skipped = pipeline._post_core_decision(res, Params(), {"left": 0, "right": 0})
    assert trigger is None


def _arbitrate_spans(tmp_path, monkeypatch, seed_span, sdbg_span):
    seed = PathCand(id="seed", seq="A" * 1000, length=1000, source="seed")
    sdbg = PathCand(id="sdbg", seq="C" * 1000, length=1000, source="sdbg")
    metrics = {
        "seed": arb.Metric(id="seed", source="seed", length=1000, span=seed_span,
                           circular=True, consist=1, pcg=13, seq=seed.seq),
        "sdbg": arb.Metric(id="sdbg", source="sdbg", length=1000, span=sdbg_span,
                           circular=True, consist=1, pcg=13, seq=sdbg.seq),
    }
    monkeypatch.setattr(arb, "gather", lambda *_a: ([seed, sdbg], []))
    monkeypatch.setattr(arb, "_close", lambda c, *_a: c)
    monkeypatch.setattr(arb, "evaluate", lambda c, *_a: metrics[c.id])
    monkeypatch.setattr(arb, "_genes", lambda *_a: None)
    return arb.arbitrate([], "unused", {}, Params(screen_min=1), tmp_path)


def test_arbitration_demotes_below_half_max_span(tmp_path, monkeypatch):
    ordered, table = _arbitrate_spans(tmp_path / "far", monkeypatch, 20, 45)
    assert [c.id for c in ordered] == ["sdbg", "seed"]
    assert {r["id"]: r["span_ratio"] for r in table} == {"sdbg": 1.0, "seed": 0.444}


def test_arbitration_preserves_source_order_with_similar_spans(tmp_path, monkeypatch):
    ordered, table = _arbitrate_spans(tmp_path / "near", monkeypatch, 40, 45)
    assert [c.id for c in ordered] == ["seed", "sdbg"]
    assert {r["id"]: r["span_ratio"] for r in table} == {"seed": 0.889, "sdbg": 1.0}


def test_try_ordered_never_uses_vetoed_circular_fallback():
    linear = PathCand(id="linear", kind="linear")
    vetoed = PathCand(id="vetoed", kind="ring")
    vetoed._arb_veto = True

    def build(c):
        verdict = "circle" if c is vetoed else "partial"
        return c.id, SimpleNamespace(mt_circles=[SimpleNamespace(verdict=verdict)], mt_partial=[])

    value, _dec, idx = arb.try_ordered([linear, vetoed], build, Params())
    assert (value, idx) == ("linear", 0)


def test_span_demotion_never_penalises_linear_candidate(tmp_path, monkeypatch):
    circle = PathCand(id="circle", seq="A" * 1000, length=1000, kind="ring", source="sdbg")
    linear = PathCand(id="linear", seq="C" * 1000, length=1000, kind="linear", source="seed")
    metrics = {
        "circle": arb.Metric(id="circle", source="sdbg", length=1000, span=3, circular=True,
                             consist=1, pcg=8, seq=circle.seq),
        "linear": arb.Metric(id="linear", source="seed", length=1000, span=0, circular=False,
                             consist=1, pcg=13, seq=linear.seq),
    }
    monkeypatch.setattr(arb, "gather", lambda *_a: ([circle, linear], []))
    monkeypatch.setattr(arb, "_close", lambda c, *_a: c)
    monkeypatch.setattr(arb, "evaluate", lambda c, *_a: metrics[c.id])
    monkeypatch.setattr(arb, "_genes", lambda *_a: None)
    ordered, _table = arb.arbitrate([], "unused", {}, Params(screen_min=1), tmp_path)
    assert [c.id for c in ordered] == ["linear", "circle"]


def _rand_seq(n, seed):
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq, frac, seed):
    import random
    rng = random.Random(seed)
    s = list(seq)
    for i in rng.sample(range(len(s)), int(len(s) * frac)):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def _ring(cid, seq):
    return PathCand(id=cid, seq=seq, length=len(seq), kind="ring", source="sdbg")


def test_extra_dedup_drops_rotated_revcomp_copy():
    from mtasm.io.fastx import revcomp
    main = _ring("m", _rand_seq(16000, 1))
    rot = main.seq[5000:] + main.seq[:5000]
    kept, dropped = arb.dedup_extras(main, [_ring("x", revcomp(rot))], Params())
    assert kept == [] and list(dropped) == ["x"] and dropped["x"].startswith("dup(")
    assert float(dropped["x"][4:-1]) > 0.99


def test_extra_dedup_drops_one_percent_point_mutant():
    main = _ring("m", _rand_seq(16000, 2))
    kept, dropped = arb.dedup_extras(main, [_ring("x", _mutate(main.seq, 0.01, 3))], Params())
    assert kept == [] and "x" in dropped


def test_extra_dedup_keeps_unrelated_ring_and_drops_copy_of_kept_extra():
    main = _ring("m", _rand_seq(16000, 4))
    other = _ring("o", _rand_seq(9000, 5))
    copy = _ring("oc", other.seq[3000:] + other.seq[:3000])
    kept, dropped = arb.dedup_extras(main, [other, copy], Params())
    assert [c.id for c in kept] == ["o"] and list(dropped) == ["oc"]


def test_extra_dedup_keeps_twenty_percent_divergent_haplotype():
    main = _ring("F", _rand_seq(16000, 6))
    kept, dropped = arb.dedup_extras(main, [_ring("M", _mutate(main.seq, 0.20, 7))], Params())
    assert [c.id for c in kept] == ["M"] and dropped == {}


def test_extra_dedup_disabled_by_zero_threshold():
    main = _ring("m", _rand_seq(4000, 8))
    kept, dropped = arb.dedup_extras(main, [_ring("x", main.seq)], replace(Params(), extra_dup_contain=0.0))
    assert [c.id for c in kept] == ["x"] and dropped == {}
