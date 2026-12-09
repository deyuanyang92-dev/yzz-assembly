"""T16c D-norm local depth, terminal extension/diagnosis, and escalation."""
from dataclasses import replace
import random

from mtasm.config import Params
from mtasm.core import circ
from mtasm.io.fastx import revcomp
from mtasm.io.paf import Paf
from mtasm import pipeline
from mtasm.reads import recruit
from mtasm.reads.sample import keep


def _paf(name, qlen, qs, qe, L, ts, te, strand="+"):
    n = min(qe - qs, te - ts)
    return Paf(name, qlen, qs, qe, strand, "c", L, ts, te, n, n, 60, {"cs": f":{n}"})


def test_local_normalise_keeps_linear_end_reads_and_reports_raw_depth():
    p = replace(Params(), max_depth=2, target_depth=1, norm_end_keep=2000)
    ids = {f"mid{i}": 1000 for i in range(20)}
    ids.update(left=1000, right=1000)
    hits = {f"mid{i}": [("b", 4000, 5000, 10_000)] for i in range(20)}
    hits.update(left=[("b", 0, 1000, 10_000)], right=[("b", 9000, 10_000, 10_000)])
    got, depth, sub, ends = recruit.normalise(ids, 10_000, p, hits)
    assert sub and depth > p.max_depth and {"left", "right"} <= set(got)
    assert ends == {"left": 1.0, "right": 1.0}


def test_local_normalise_keeps_low_depth_span_and_is_deterministic():
    p = replace(Params(), max_depth=1, target_depth=3, norm_end_keep=0)
    ids = {f"hot{i}": 1000 for i in range(30)}
    ids["cold"] = 1000
    hits = {f"hot{i}": [("b", 2000, 3000, 6000)] for i in range(30)}
    hits["cold"] = [("b", 4000, 5000, 6000)]
    a = recruit.normalise(ids, 6000, p, hits)
    b = recruit.normalise(ids, 6000, p, hits)
    assert "cold" in a[0] and a == b


def test_normalise_none_and_global_are_exact_legacy_selection():
    p = replace(Params(), max_depth=1, target_depth=3)
    ids = {f"r{i}": 100 for i in range(100)}
    frac = p.target_depth / (sum(ids.values()) / 1000)
    legacy = {k: v for k, v in ids.items() if keep(k, p.seed, frac, salt="norm")}
    assert recruit.normalise(ids, 1000, p, None)[0] == legacy
    hits = {k: [("b", 100, 200, 1000)] for k in ids}
    assert recruit.normalise(ids, 1000, replace(p, norm_mode="global"), hits)[0] == legacy


def test_subsampled_does_not_block_end_depth_escalation_and_skip_is_traced():
    p = Params()
    res = {"status": "partial", "reasons": [], "replicons": [
        {"role": "mt", "verdict": "partial", "reason": "no_unique_start", "depth": 30, "length": 15000}
    ]}
    assert pipeline._post_core_decision(res, p, {"left": 10, "right": 40})[0] == "core:end_depth<25"
    why = pipeline._skip_reason(p, {"frac": 1.0}, {"subsampled": True}, None, "sdbg", 0,
                                type("R", (), {"over_budget": lambda self: False})())
    assert why == "full_input_used"


def test_broken_reason_triggers_escalation():
    res = {"status": "partial", "reasons": ["broken"], "replicons": [
        {"role": "mt", "verdict": "partial", "reason": "broken", "depth": 30, "length": 15000}
    ]}
    assert pipeline._post_core_trigger(res, Params()) == "core:broken"


def test_ta_terminal_has_terminal_lowcx_diagnostic():
    seq = "TA" * 120 + "ACGTGCACTG" * 100 + "TA" * 120
    ev = circ.terminal_lowcx_evidence(seq, [], replace(Params(), terminal_lowcx_run=200))
    assert ev and ev["kind"] == "terminal_lowcx" and ev["motif"] in ("TA", "TATA")
    assert set(ev["coordinates"]) == {"left", "right"} and ev["spanning_reads"] == 0


def test_synthetic_itr_with_end_pileup_stays_linear_molecule():
    rnd = random.Random(11)
    itr = "".join(rnd.choice("ACGT") for _ in range(300))
    middle = "".join(rnd.choice("ACGT") for _ in range(1400))
    seq = itr + middle + revcomp(itr)
    pf = [_paf(f"r{i}", len(seq), 0, len(seq), len(seq), 0, len(seq)) for i in range(4)]
    ev = circ.CircEvidence()
    reason, piles = circ.linear_class(len(seq), pf, ev, Params(), seq)
    assert reason == "linear_molecule" and piles == (4, 4) and ev.inverted_terminal >= 250


def test_lowcx_terminal_without_pileup_is_not_linear_molecule():
    seq = "TA" * 120 + "ACGT" * 500 + "TA" * 120
    ev = circ.CircEvidence()
    reason, piles = circ.linear_class(len(seq), [], ev, Params(), seq)
    assert reason == "broken" and piles == (0, 0)
    assert circ.terminal_lowcx_evidence(seq, [], Params())["kind"] == "terminal_lowcx"


def test_terminal_extension_stops_inside_continuous_low_complexity():
    rnd = random.Random(5)
    seq = "".join(rnd.choice("ACGT") for _ in range(1000))
    tail = "TA" * 100 + "GCTAGC" * 30
    reads = [(f"r{i}", seq + tail) for i in range(2)]
    pf = [_paf(n, len(s), 0, len(seq), len(seq), 0, len(seq)) for n, s in reads]
    p = replace(Params(), clip_min=20, sync_k=25, terminal_lowcx_run=80)
    out, st = circ.extend_terminals(seq, pf, reads, p)
    ext = out[len(seq):]
    assert st["right"]["stopped_lowcx"] and 80 <= len(ext) < len(tail)
    assert st["right"]["spanning_reads"] == 0       # T16e S2: GCTAGC never re-anchors on the opposite end
    assert "GCTAGC" not in ext


def test_terminal_lowcx_complete_near_repeat_does_not_escalate():
    rep = {"role": "mt", "verdict": "partial", "reason": "repeat_unspanned", "depth": 30, "length": 15000,
           "gene_completeness": {"pcg": "13/13", "rrna": "2/2", "missing": []},
           "repeat_fill": [{"kind": "terminal_lowcx", "distance": 0}]}
    res = {"status": "partial", "reasons": ["repeat_unspanned"], "replicons": [rep]}
    trig, skipped = pipeline._post_core_decision(res, Params(), {"left": 30, "right": 30})
    assert trig is None and skipped.startswith("no_depth_reason:")
