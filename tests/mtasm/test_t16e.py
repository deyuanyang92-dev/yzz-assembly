"""T16e: registered terminal extension (S1), re-anchored spanning (S2), F4 terminal_dropout / terminal_lowcx (S4)."""
from dataclasses import replace
import random

from mtasm.config import Params
from mtasm.core import circ
from mtasm.io.fastx import revcomp
from mtasm.io.paf import Paf


def _paf(name, qlen, qs, qe, L, ts, te, strand="+"):
    n = min(qe - qs, te - ts)
    return Paf(name, qlen, qs, qe, strand, "c", L, ts, te, n, n, 60, {"cs": f":{n}"})


def _rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


TRUTH = _rnd(6000, 1)          # genome; contig = TRUTH[1000:5000], true extension 150 bp past either end
CONTIG = TRUTH[1000:5000]
L = len(CONTIG)


def _left_read(name, tstart, overhang, strand="+"):
    """Read covering TRUTH[1000 + tstart - overhang : 1000 + tstart + 800], aligned from contig tstart."""
    s = TRUTH[1000 + tstart - overhang:1000 + tstart + 800]
    paf = _paf(name, len(s), overhang, len(s), L, tstart, tstart + 800)
    if strand == "-":
        s = revcomp(s)
        paf = Paf(name, len(s), 0, len(s) - overhang, "-", "c", L, tstart, tstart + 800, 800, 800, 60, {})
    return (name, s), paf


def _right_read(name, tend, overhang):
    s = TRUTH[1000 + tend - 800:1000 + tend + overhang]
    return (name, s), _paf(name, len(s), 0, 800, L, tend - 800, tend)


def test_registered_tails_with_offset_extend_to_truth():
    """(1) alignments starting 30 bp inside the end: the tail offset is removed, extension equals the truth."""
    reads, pf = [], []
    for i in range(6):
        rd, a = _left_read(f"l{i}", 30, 150 + 30, "-" if i % 2 else "+")
        reads.append(rd); pf.append(a)
        rd, a = _right_read(f"r{i}", L - 30, 150 + 30)
        reads.append(rd); pf.append(a)
    out, st = circ.extend_terminals(CONTIG, pf, reads, Params())
    assert st["left"]["length"] == 150 and st["right"]["length"] == 150
    assert out == TRUTH[850:5150]
    assert st["left"]["spanning_reads"] == 0 and st["left"]["clipped_reads"] == 0


def test_deep_clipped_alignment_is_counted_not_voted():
    """(2) an alignment starting 500 bp inside with a 1 kb clip is a clipped read, never a tail."""
    junk = _rnd(1000, 9)
    s = junk + CONTIG[500:1300]
    reads = [("c1", s)]
    pf = [_paf("c1", len(s), 1000, len(s), L, 500, 1300)]
    out, st = circ.extend_terminals(CONTIG, pf, reads, Params())
    assert out == CONTIG and st["left"]["clipped_reads"] == 1 and st["left"]["reads"] == 0


def test_short_genuine_tails_win_over_long_chimeras():
    """(3) 10 tails of 150 bp + 2 chimeric 3 kb tails -> ~150 bp extension (old clip_min=300 kept only chimeras)."""
    reads, pf = [], []
    for i in range(10):
        rd, a = _right_read(f"r{i}", L, 150)
        reads.append(rd); pf.append(a)
    for i in range(2):
        s = CONTIG[-800:] + _rnd(3000, 20 + i)
        reads.append((f"x{i}", s)); pf.append(_paf(f"x{i}", len(s), 0, 800, L, L - 800, L))
    out, st = circ.extend_terminals(CONTIG, pf, reads, Params())
    assert 140 <= st["right"]["length"] <= 150 and out[L:] == TRUTH[5000:5000 + st["right"]["length"]]
    assert st["right"]["beyond"] == 2 and st["right"]["spanning_reads"] == 0


def test_short_adapter_like_leftovers_are_not_beyond():
    """ERR13725951: read molecules end at the contig end and carry an untrimmed 23 bp PCR primer plus a few ragged
    bases -> beyond_short only (beyond counts continuations >= clip_min), so F4 can still call terminal_dropout."""
    primer = "AAGCAGTGGTATCAACGCAGAGT"
    reads, pf = [], []
    for i in range(8):
        s = CONTIG[-800:] + _rnd(3 + i, 40 + i) + revcomp(primer)
        reads.append((f"p{i}", s)); pf.append(_paf(f"p{i}", len(s), 0, 800, L, L - 800, L))
    s = CONTIG[-800:] + _rnd(2500, 50)
    reads.append(("x", s)); pf.append(_paf("x", len(s), 0, 800, L, L - 800, L))
    _, st = circ.extend_terminals(CONTIG, pf, reads, Params())
    assert st["right"]["beyond"] == 1 and st["right"]["beyond_short"] >= 7
    ext = {"left": {"total_length": 0}, "right": dict(st["right"], total_length=0)}
    ev = circ.terminal_end_evidence(CONTIG, pf, Params(), ext, {"left": 1, "right": 9}, 30.0)
    assert ev and ev["kind"] == "terminal_dropout" and ev["per_end"]["right"]["beyond_short"] >= 7


def test_spanning_requires_reanchor_on_opposite_end():
    """(5) TA-run then random sequence -> spanning 0; TA-run then the opposite contig end (a ring) -> 1."""
    p = replace(Params(), terminal_lowcx_run=80)
    ta = "TA" * 60
    chim = ta + _rnd(400, 33)
    ring = ta + CONTIG[:400]
    assert not circ._tail_spans_lowcx(chim, p, CONTIG[:2000], left=False)
    assert circ._tail_spans_lowcx(ring, p, CONTIG[:2000], left=False)
    # left end: tail is endpoint-outward (reversed); the ring continues into the right end of the contig
    left_ring = (CONTIG[-400:] + ta)[::-1]
    assert circ._tail_spans_lowcx(left_ring, p, CONTIG[-2000:], left=True)
    # through extend_terminals: reads crossing the right end into TA then the contig start
    reads = [(f"r{i}", CONTIG[-800:] + ring) for i in range(2)] + [(f"x{i}", CONTIG[-800:] + chim) for i in range(2)]
    pf = [_paf(n, len(s), 0, 800, L, L - 800, L) for n, s in reads]
    _, st = circ.extend_terminals(CONTIG, pf, reads, p)
    assert st["right"]["spanning_reads"] == 2


def _ext(n_left=150, n_right=150, **kw):
    d = {"length": 0, "spanning_reads": 0, "beyond": 0, "clipped_reads": 0, "enter_lowcx": 0}
    d.update(kw)
    return {"left": dict(d, total_length=n_left), "right": dict(d, total_length=n_right)}


def test_f4_dropout_fires_with_real_like_piles():
    """(6) pile 10/5 below thr 30, no spanning / beyond -> terminal_dropout (reason stays broken in paths)."""
    ev = circ.terminal_end_evidence(CONTIG, [], Params(), _ext(), {"left": 10, "right": 5}, 30.0)
    assert ev and ev["kind"] == "terminal_dropout" and ev["spanning_reads"] == 0
    assert ev["per_end"]["left"]["ext"] == 150 and ev["per_end"]["right"]["pile"] == 5


def test_f4_lowcx_tip_fires_terminal_lowcx():
    seq = CONTIG + "TA" * 100
    ev = circ.terminal_end_evidence(seq, [], Params(), _ext(), {"left": 2, "right": 1}, 30.0)
    assert ev and ev["kind"] == "terminal_lowcx" and ev["ends"] == ["right"] and ev["distance"] == 0
    assert ev["motif"] in ("TA", "AT", "TATA", "ATAT")


def test_f4_enter_lowcx_tails_fire_terminal_lowcx():
    ext = _ext()
    ext["left"]["enter_lowcx"] = 3
    ev = circ.terminal_end_evidence(CONTIG, [], Params(), ext, {"left": 2, "right": 1}, 30.0)
    assert ev["kind"] == "terminal_lowcx" and ev["ends"] == ["left"]


def test_f4_blocked_by_pile_spanning_or_beyond():
    p = Params()
    assert circ.terminal_end_evidence(CONTIG, [], p, _ext(), {"left": 40, "right": 35}, 30.0) is None   # ITR / linear pile
    ext = _ext()
    ext["right"]["spanning_reads"] = 1
    assert circ.terminal_end_evidence(CONTIG, [], p, ext, {"left": 1, "right": 1}, 30.0) is None
    ext = _ext()
    ext["left"]["beyond"] = 2
    assert circ.terminal_end_evidence(CONTIG, [], p, ext, {"left": 1, "right": 1}, 30.0) is None
    # no reads examined: no dropout claim
    assert circ.terminal_end_evidence(CONTIG, [], p, None, {"left": 0, "right": 0}, 3.0) is None


def test_itr_pileup_stays_linear_molecule_and_f4_silent():
    itr = _rnd(300, 11)
    seq = itr + _rnd(1400, 12) + revcomp(itr)
    pf = [_paf(f"r{i}", len(seq), 0, len(seq), len(seq), 0, len(seq)) for i in range(4)]
    ev = circ.CircEvidence()
    reason, piles = circ.linear_class(len(seq), pf, ev, Params(), seq)
    assert reason == "linear_molecule"
    thr = circ.end_pile_threshold(len(seq), pf, Params())
    assert circ.terminal_end_evidence(seq, pf, Params(), _ext(0, 0), dict(zip(("left", "right"), piles)), thr) is None


def test_round_limit_reevaluates_end_evidence_on_final_sequence(monkeypatch):
    """S3+S4: when terminal_ext_rounds is exhausted, F4 must judge stats collected on the final sequence."""
    from mtasm.core import paths
    from mtasm.model import GeneHit, PathCand
    seq0 = _rnd(4000, 7)
    calls = []

    def fake_map(refs, reads, p, preset=None, workdir=None):
        out = {}
        for k, s in refs.items():
            n = len(s)
            out[k] = [_paf(f"m{i}", 3000, 0, 3000, n, st, st + 3000) for i, st in enumerate(range(0, n - 3000, 50))]
        return out

    def stats(beyond):
        e = {"reads": 8, "agreement": 1.0, "low_complexity": False, "stopped_lowcx": False, "length": 0,
             "lowcx_start": None, "spanning_reads": 0, "clipped_reads": 0, "beyond": beyond,
             "beyond_short": 0, "enter_lowcx": 0}
        return {"left": dict(e), "right": dict(e)}

    def fake_ext(seq, pafs, reads, p):
        calls.append(len(seq))
        if len(calls) <= 3:                      # three changing rounds; stats of the old end say "beyond"
            st = stats(2)
            st["right"]["length"] = 1
            return seq + "A", st
        return seq, stats(0)                     # evidence on the final sequence: reads stop here

    def fake_ann(cands, p, genes=None, workdir=None):
        for c in cands:
            c.genes = [GeneHit("cox1", c.id, 100, 1600, 1, 1.0, 1.0, "diamond")]

    monkeypatch.setattr(paths, "annotate_cands", fake_ann)
    monkeypatch.setattr(circ, "map_reads", fake_map)
    monkeypatch.setattr(circ, "extend_terminals", fake_ext)
    p = replace(Params(), terminal_ext_rounds=3)
    cand = PathCand(id="c", seq=seq0, length=len(seq0), kind="linear")
    paths.replicons([cand], [("r0", seq0)], p)
    assert calls == [4000, 4001, 4002, 4003]
    assert cand.length == 4003
    rec = [f for f in cand.repeat_fill if f.get("kind") == "terminal_dropout"]
    assert len(rec) == 1
    rec = rec[0]
    assert rec["per_end"]["right"]["ext"] == 3 and rec["per_end"]["right"]["beyond"] == 0
