"""polish_hp (2026-12-10): homopolymer run vote, read dedup, gap-compressed outlier divergence, kept-read floor.
Root case ERR14209174: a correct C10 run 100 bp after a length-variable AT repeat was polished to C9 (outlier filter on NM / block length
dropped every repeat-spanning read; 4 of 22 reads voted). Mutation checks: the old settings give the old (wrong) answer."""
import dataclasses
import random
import shutil
from types import SimpleNamespace

import pytest

from mtasm.config import Params, preset
from mtasm.core import polish as pl
from mtasm.io.paf import Paf

HAS_MM = shutil.which("minimap2") is not None
OLD = dict(polish_outlier_metric="nm", polish_hp_run_vote=False, polish_min_kept_frac=0.0)
P = Params()
P_OLD = dataclasses.replace(Params(), **OLD)


def _rand(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


LEFT, RIGHT = _rand(150, 1) + "AAAT", "AGCC" + _rand(146, 2)
SEQ = LEFT + "C" * 9 + RIGHT                        # reference: C9 at 154..162
S0, N0 = len(LEFT), 9


def _aln(name, op=None, arg="", t0=20, t1=280, at=S0, de=0.001):
    """Fake alignment of one read over [t0, t1) of SEQ with one indel at the run (op '+' insert before at, '-' delete at..)."""
    if op is None:
        cs = f":{t1 - t0}"
    elif op == "+":
        cs = f":{at - t0}+{arg.lower()}:{t1 - at}"
    elif op == "-":
        cs = f":{at - t0}-{arg.lower()}:{t1 - at - len(arg)}"
    else:                                           # '*': substitution ref->alt at 'at'
        cs = f":{at - t0}*{arg.lower()}:{t1 - at - 1}"
    nm = len(arg) if op else 0
    return Paf(name, t1 - t0, 0, t1 - t0, "+", "ref", len(SEQ), t0, t1, t1 - t0 - nm, t1 - t0, 60, {"cs": cs, "NM": nm, "de": de})


def _reads_c10_majority():
    """ERR14209174-like vote at the run: 14 reads C10, 7 reads C9, 1 read C7 (64 % < old polish_homopolymer_frac 0.7)."""
    return ([_aln(f"i{i}", "+", "C") for i in range(14)] + [_aln(f"n{i}") for i in range(7)] + [_aln("d0", "-", "CC")])


def test_hp_runs_and_wrap():
    assert pl.hp_runs("ACCCGTTTTA", 3) == [(1, 3, "C"), (5, 4, "T")]
    assert pl.hp_runs("AAGTCAA", 3) == [(5, 4, "A")]               # the run across the origin wraps
    assert pl.hp_runs("AAAA", 3) == []


def test_run_vote_majority_inserts():
    al = _reads_c10_majority()
    ed = pl.vote_edits(SEQ, al, P)
    assert ed == [pl.Edit(S0, "ins", "C")]
    assert pl.vote_edits(SEQ, al, P_OLD) == []                      # mutation: old per-position 0.7 rule leaves C9
    new, st = pl._vote_round(SEQ, al, P)
    assert new == LEFT + "C" * 10 + RIGHT and st["ins"] == 1


def test_run_vote_insert_placed_after_run_counts():
    """minimap2 may put the extra C after the run (insert before the flank base): same run, same vote."""
    al = [_aln(f"i{i}", "+", "C", at=S0 + N0) for i in range(8)] + [_aln(f"n{i}") for i in range(4)]
    assert pl.vote_edits(SEQ, al, P) == [pl.Edit(S0, "ins", "C")]


def test_run_vote_deletion():
    al = [_aln(f"d{i}", "-", "C", at=S0 + 3) for i in range(8)] + [_aln(f"n{i}") for i in range(5)]
    new, _ = pl._vote_round(SEQ, al, P)
    assert new == LEFT + "C" * 8 + RIGHT


def test_other_base_insert_at_run_keeps_per_position_rule():
    """q22/10x regression (first polish_hp draft): an insertion of a base other than the run base next to a run (G after the C run) was
    routed to the run vote and dropped. It is not a run-length change: the old per-position rule decides it, as before."""
    al = [_aln(f"g{i}", "+", "G", at=S0 + N0) for i in range(10)] + [_aln(f"n{i}") for i in range(2)]
    want = [pl.Edit(S0 + N0, "ins", "G")]
    assert pl.vote_edits(SEQ, al, P) == want
    assert pl.vote_edits(SEQ, al, P_OLD) == want


def test_deletion_reaching_past_run_is_applied_whole():
    """A deletion of the last run base plus the flank (-CA) is not a pure run-length change: per-position rule, applied whole, never split
    into a flank-only deletion."""
    al = [_aln(f"d{i}", "-", "CA", at=S0 + N0 - 1) for i in range(10)] + [_aln(f"n{i}") for i in range(2)]
    want = LEFT + "C" * (N0 - 1) + RIGHT[1:]
    assert pl._vote_round(SEQ, al, P)[0] == want
    assert pl._vote_round(SEQ, al, P_OLD)[0] == want


def test_run_vote_dedups_reads():
    """A read counts once per run even with several alignments over it: 2 reads x 3 alignments +C vs 2 plain reads = 2 of 4, no majority."""
    al = [_aln(f"i{i}", "+", "C") for i in range(2) for _ in range(3)] + [_aln(f"n{i}") for i in range(2)]
    assert pl.vote_edits(SEQ, al, dataclasses.replace(P, polish_min_cov=2)) == []
    v = pl.hp_run_votes(SEQ, al, P)[(S0, N0, "C")]
    assert v[None] == 2 + 2 and v[10] == 2 and v[9] == 2


def test_run_vote_no_majority_in_variable_repeat():
    """Reads spread over many run lengths (a length-variable repeat): no read majority, no edit (also no per-position edit)."""
    al = []
    for k, ln in enumerate([6, 7, 8, 10, 10, 11, 11, 12, 13, 9, 9, 10]):
        d = ln - N0
        al.append(_aln(f"r{k}") if d == 0 else _aln(f"r{k}", "+", "C" * d) if d > 0 else _aln(f"r{k}", "-", "C" * -d))
    assert pl.vote_edits(SEQ, al, P) == []


def test_run_vote_complex_read_spans_but_does_not_vote():
    """A read with a substitution inside the run (or a non-C insertion) spans it but votes no length: 4 +C of 8 spanning is no majority."""
    al = [_aln(f"i{i}", "+", "C") for i in range(4)] + [_aln(f"x{i}", "*", "ca", at=S0 + 4) for i in range(2)] + \
         [_aln(f"y{i}", "+", "CA", at=S0 + 2) for i in range(2)]
    v = pl.hp_run_votes(SEQ, al, P)[(S0, N0, "C")]
    assert v[None] == 8 and v[10] == 4 and sum(x for k, x in v.items() if k is not None) == 4
    assert all(e.kind != "ins" or e.payload != "C" for e in pl.vote_edits(SEQ, al, P))


def test_run_vote_needs_spanning_reads():
    """Reads that end inside the run (or on its flank base) do not vote."""
    al = [_aln(f"i{i}", "+", "C", t1=S0 + 5) for i in range(10)]
    assert (S0, N0, "C") not in pl.hp_run_votes(SEQ, al, P)
    assert pl.vote_edits(SEQ, al, P) == []


def test_run_vote_low_complexity_context():
    """An A run inside an AT microsatellite-like context is still corrected when the reads agree (no masking of low complexity)."""
    left = _rand(150, 3) + "TATATAT"
    seq = left + "A" * 6 + "TATATAT" + _rand(150, 4)
    s = len(left)
    mk = lambda n, op=None, arg="": Paf(n, 260, 0, 260, "+", "ref", len(seq), 20, 280, 260, 260, 60,
                                        {"cs": f":{s - 20}+{arg.lower()}:{280 - s}" if op else ":260", "NM": 1, "de": .001})
    al = [mk(f"i{i}", "+", "A") for i in range(6)] + [mk(f"n{i}") for i in range(3)]
    assert pl.vote_edits(seq, al, P) == [pl.Edit(s, "ins", "A")]


def test_outlier_metric_gap_compressed():
    """A read whose only difference is one long indel (a repeat allele 300 bp off) is not an outlier under 'de'; it is under 'nm' (old)."""
    mk = lambda nm, de: SimpleNamespace(tags={"NM": nm, "de": de}, alen=10000, nmatch=10000 - nm, identity=1 - nm / 10000)
    al = [mk(5, 0.0005) for _ in range(20)] + [mk(320, 0.0008), mk(300, 0.03)]
    keep = pl._outlier_filter(al, P)
    assert len(keep) == 21 and all(a.tags["de"] < 0.01 for a in keep)
    assert len(pl._outlier_filter(al, P_OLD)) == 20


def test_kept_frac_floor_blocks_remnant_vote():
    """polish_all case: the outlier filter left 4 of 22 reads at the site (3 C9 : 1 C10 on a C10 reference) -> no edit with the floor."""
    seq = LEFT + "C" * 10 + RIGHT
    kept = [_aln(f"d{i}", "-", "C", at=S0 + 2) for i in range(3)] + [_aln("n0")]
    cov_all = pl._span_cov(len(seq), kept + [_aln(f"o{i}") for i in range(18)])
    assert pl.vote_edits_cov(seq, kept, P_OLD)[0] == [pl.Edit(S0 + 2, "del", None)]       # the old answer: C10 -> C9
    assert pl.vote_edits_cov(seq, kept, P, cov_all=cov_all)[0] == []
    assert pl.vote_edits_cov(seq, kept, dataclasses.replace(P, polish_min_kept_frac=0.0), cov_all=cov_all)[0] != []


def test_ont_preset_keeps_old_polish():
    o = preset("ONT")
    assert o.polish_outlier_metric == "nm" and o.polish_hp_run_vote is False


@pytest.mark.skipif(not HAS_MM, reason="minimap2 not available")
def test_polish_real_minimap2_c10(tmp_path):
    """End to end (minimap2): circle with a C10 run, reads 62 % C10 / 30 % C9 / 8 % C11; a C9 draft is polished to C10 (old: stays C9),
    a C10 draft is left alone."""
    rnd = random.Random(11)
    left, right = _rand(1500, 21) + "AAAT", "AGCC" + _rand(1500, 22)
    truth = {k: left + "C" * k + right for k in (9, 10, 11)}
    reads = []
    for i in range(60):
        k = 10 if i % 13 < 8 else 9 if i % 13 < 12 else 11
        s = truth[k]
        st = rnd.randrange(len(s))
        ss = (s + s)[st:st + 2200]
        reads.append(f"@r{i}\n{ss}\n+\n{'I' * len(ss)}\n")
    fq = tmp_path / "r.fq"
    fq.write_text("".join(reads))
    p = dataclasses.replace(Params(threads=4))
    out9, _ = pl.polish(truth[9], str(fq), p, tmp_path)
    assert out9 == truth[10] or out9 in (truth[10] + truth[10])
    out10, st = pl.polish(truth[10], str(fq), p, tmp_path)
    assert out10 == truth[10] and st["changes"] == 0
    old9, _ = pl.polish(truth[9], str(fq), dataclasses.replace(p, **OLD), tmp_path)
    assert old9 == truth[9]                                                    # mutation: old rule keeps C9
    pa = pl.polish_all({"0": truth[9]}, str(fq), p, tmp_path)["0"][0]
    assert pa == truth[10]
