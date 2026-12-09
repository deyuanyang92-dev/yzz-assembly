"""P1 auto-escalation: limit ladder, post-core trigger, nested new-read extraction, recruit merge, CLI flags, stage hash."""
import random
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from mtasm import cli, pipeline as pl
from mtasm.config import STAGE_OWN_FIELDS, Params
from mtasm.reads import recruit as rc, sample as smp
from mtasm.io.fastx import read_fastx


# ---------------------------------------------------------------- _next_limit
def test_next_limit_ladder_and_cap():
    p = Params()
    assert p.escalate_depth == 25.0 and p.escalate_mult == 4.0 and p.escalate_steps == 2
    assert pl._next_limit(p, {"limit": 1_000_000_000, "frac": 0.1}) == 4_000_000_000
    assert pl._next_limit(p, {"limit": 4_000_000_000, "frac": 0.4}) == 8_000_000_000          # capped at 8e9
    assert pl._next_limit(p, {"limit": 8_000_000_000, "frac": 0.8}) == 0                       # already at the cap
    assert pl._next_limit(p, {"limit": 5_000_000_000, "frac": 0.5}) == 8_000_000_000


def test_next_limit_off_or_data_exhausted():
    assert pl._next_limit(replace(Params(), escalate_depth=0.0), {"limit": 10, "frac": 0.1}) == 0
    assert pl._next_limit(Params(), {"limit": 10, "frac": 1.0}) == 0                           # whole input already used


# ---------------------------------------------------------------- _post_core_trigger
@pytest.mark.parametrize("res,exp", [
    ({"status": "complete", "reasons": ["low_depth"]}, None),
    ({"status": "complete_with_partial", "reasons": ["repeat_unspanned"]}, None),
    ({"status": "partial", "reasons": ["repeat_unspanned"]}, "core:repeat_unspanned"),
    ({"status": "partial", "replicons": [{"reason": "low_depth"}]}, "core:low_depth"),
    ({"status": "partial", "reasons": ["low_depth"], "replicons": [{"reason": "repeat_unspanned"}]}, "core:low_depth+repeat_unspanned"),
    ({"status": "partial", "reasons": ["no_unique_start"]}, None),
    ({"status": "no_result"}, None),
])
def test_post_core_trigger(res, exp):
    assert pl._post_core_trigger(res) == exp


# ---------------------------------------------------------------- write_new_reads
def _fq(path, n, L=60, gz=False):
    rnd = random.Random(3)
    with open(path, "w") as f:
        for i in range(n):
            s = "".join(rnd.choice("ACGT") for _ in range(L))
            f.write(f"@m64011/{i}/ccs extra\n{s}\n+\n{'I' * L}\n")
    return path


def _names(path):
    return [r.name for r in read_fastx(path)]


@pytest.mark.parametrize("lo,hi", [(0.1, 0.4), (0.0, 0.25), (0.3, 1.0)])
def test_write_new_reads_is_superset_minus_previous(tmp_path, lo, hi):
    fq = _fq(tmp_path / "in.fq", 3000)
    out = tmp_path / "new.fq"
    n, b = rc.write_new_reads(fq, out, 1, lo)
    got = _names(out)
    allnames = _names(fq)
    prev = {x for x in allnames if smp.keep(x, 1, lo)}
    sup = {x for x in allnames if smp.keep(x, 1, hi)}
    assert n == len(got) and b == 60 * n
    assert set(got) == {x for x in allnames if smp.u_of(x, 1) >= lo}                            # the u >= lo property
    assert set(got) & prev == set()
    assert (prev | (set(got) & sup)) == sup                                                       # prev + (new within hi) = superset
    assert 0.5 * (1 - lo) * 3000 < n < 1.5 * (1 - lo) * 3000 or lo == 1.0


def test_write_new_reads_fasta_and_trailing_no_newline(tmp_path):
    fa = tmp_path / "in.fa"
    fa.write_text("".join(f">r{i}\nACGTACGT\n" for i in range(500)))
    n, _ = rc.write_new_reads(fa, tmp_path / "o.fq", 2, 0.5)
    assert n == sum(1 for i in range(500) if smp.u_of(f"r{i}", 2) >= 0.5)
    fq = tmp_path / "in.fq"
    _fq(fq, 400)
    fq.write_text(fq.read_text().rstrip("\n"))
    n2, _ = rc.write_new_reads(fq, tmp_path / "o2.fq", 1, 0.5)
    assert n2 == sum(1 for x in _names(fq) if smp.u_of(x, 1) >= 0.5)


# ---------------------------------------------------------------- recruit_more
@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not on PATH")
def test_recruit_more_merges_old_and_new(tmp_path):
    rnd = random.Random(5)
    genome = "".join(rnd.choice("ACGT") for _ in range(6000))
    bait = tmp_path / "bait.fa"
    bait.write_text(">b\n" + genome + "\n")

    def rd(start, i):
        s = genome[start:start + 1500]
        return f"@{i}\n{s}\n+\n{'I' * len(s)}\n"
    old = tmp_path / "old.fq"
    old.write_text("".join(rd(100 * i, f"old{i}") for i in range(10)))
    junk = lambda i: f"@junk{i}\n{''.join(rnd.choice('ACGT') for _ in range(1500))}\n+\n{'I' * 1500}\n"
    new = tmp_path / "new.fq"
    new.write_text("".join(rd(200 * i, f"new{i}") for i in range(10)) + "".join(junk(i) for i in range(10)))
    p = Params()
    res = rc.recruit_more(new, [str(bait)], old, 6000, p, tmp_path / "rm")
    names = set(_names(res.rec_fq))
    assert {f"old{i}" for i in range(10)} <= names and {f"new{i}" for i in range(10)} <= names
    assert not any(n.startswith("junk") for n in names)
    assert res.round_log[-1]["new"] == 10 and res.round_log[-1]["old"] == 10
    assert res.n_reads == 20 and abs(res.depth - 20 * 1500 / 6000) < 0.01


# ---------------------------------------------------------------- CLI / Params / stage hash
def test_cli_flags_parse():
    ap = cli.build_parser()
    a = ap.parse_args(["reads", "-i", "x.fq", "-o", "out", "--no-escalate"])
    assert a.no_escalate is True and a.escalate_depth is None
    b = ap.parse_args(["reads", "-i", "x.fq", "-o", "out", "--escalate-depth", "40"])
    assert b.no_escalate is False and b.escalate_depth == 40.0


def test_escalate_fields_in_recruit_stage_hash():
    own = STAGE_OWN_FIELDS["recruit"]
    for f in ("escalate_depth", "escalate_mult", "escalate_steps", "max_input_bases_cap"):
        assert f in own and hasattr(Params(), f)
