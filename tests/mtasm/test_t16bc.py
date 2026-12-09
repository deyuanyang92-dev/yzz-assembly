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
from mtasm.reads import ec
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
