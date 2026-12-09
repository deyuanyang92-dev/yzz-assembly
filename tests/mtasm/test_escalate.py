"""P1 auto-escalation: limit ladder, post-core trigger, nested new-read extraction, recruit merge, CLI flags, stage hash."""
import json
import random
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from mtasm import cli, pipeline as pl
from mtasm.config import STAGE_OWN_FIELDS, Params
from mtasm.reads import recruit as rc, sample as smp, seed as sd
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


# ---------------------------------------------------------------- clean_complete / _post_core_trigger (PLAN 8.2 E2)
def _rep(verdict="circle", reason="", depth=40.0, role="mt", repcheck="none", span=30):
    return {"role": role, "verdict": verdict, "reason": reason, "depth": depth, "repcheck": repcheck, "span_reads": span}


PATELLA = {"status": "complete", "reasons": [], "replicons": [_rep(depth=12.69)]}                          # ERR6412040: complete at 12.7x
LITTORINA = {"status": "partial", "reasons": ["broken", "repeat_unspanned"],
             "replicons": [_rep("partial", "repeat_unspanned", 5.9), _rep("partial", "broken", 2.7)]}
NO_UNIQUE_START = {"status": "partial", "reasons": ["no_unique_start"], "replicons": [_rep("partial", "no_unique_start", 25.5)]}


def test_clean_complete_pure_function():
    p = Params()
    assert pl.clean_complete(PATELLA, p) is True
    assert pl.clean_complete({"status": "complete_with_partial", "reasons": ["broken"],
                              "replicons": [_rep(depth=37.0), _rep("partial", "broken", 4.4)]}, p) is True      # fragments are not main molecules
    assert pl.clean_complete(LITTORINA, p) is False
    assert pl.clean_complete({"status": "complete", "replicons": [_rep(depth=4.0)]}, p) is False                  # main depth < min_depth
    assert pl.clean_complete({"status": "complete", "replicons": [_rep(reason="repeat_masked_broken")]}, p) is False
    assert pl.clean_complete({"status": "complete", "replicons": [_rep(reason="low_depth")]}, p) is False
    assert pl.clean_complete({"status": "complete", "replicons": [_rep(repcheck="checked", span=1)]}, p) is False  # repeat check, too few spanning reads
    assert pl.clean_complete({"status": "complete", "replicons": [_rep(repcheck="checked", span=2)]}, p) is True
    assert pl.clean_complete({"status": "complete", "replicons": [_rep(verdict="linear_molecule", repcheck="none")]}, p) is True
    assert pl.clean_complete({"status": "complete", "replicons": []}, p) is False                                # no main molecule
    assert pl.clean_complete({"status": "partial", "replicons": [_rep()]}, p) is False


@pytest.mark.parametrize("res,exp,skipped", [
    (PATELLA, None, "clean_complete depth=12.69"),                                                              # Patella type: no escalation
    (LITTORINA, "core:broken+repeat_unspanned", None),                                                          # both actionable reasons are traced
    (NO_UNIQUE_START, None, "no_depth_reason:no_unique_start"),                                                 # structural: no escalation
    ({"status": "complete", "reasons": [], "replicons": [_rep(depth=4.0)]}, "core:main_depth<5", None),          # complete at 4x: escalate
    ({"status": "partial", "reasons": ["low_depth"], "replicons": [_rep("partial", "repeat_masked_broken", 9)]},
     "core:low_depth+repeat_masked_broken", None),
    ({"status": "partial", "replicons": [{"reason": "low_depth"}]}, "core:low_depth", None),
    ({"status": "no_result"}, None, "no_depth_reason:no_result"),
])
def test_post_core_decision(res, exp, skipped):
    trig, sk = pl._post_core_decision(res, Params())
    assert trig == exp and sk == skipped
    assert pl._post_core_trigger(res, Params()) == exp


def test_escalate_params_defaults_and_hash():
    p = Params()
    assert p.escalate_pre_depth == 0.0 and p.syncasm_escalate_max_bases == 4_000_000_000
    for f in ("escalate_pre_depth", "syncasm_escalate_max_bases"):
        assert f in STAGE_OWN_FIELDS["recruit"]


# ---------------------------------------------------------------- E3: seed-level escalation
def _fake_sample(limit_to_frac):
    def fake(paths, outdir, p, max_bases=None, force=False, salt=smp.DEFAULT_SALT):
        lim = p.max_input_bases if max_bases is None else max_bases
        info = {"est_bases": 10_000_000, "exact": True, "limit": lim, "seed": p.seed, "salt": salt, "frac": limit_to_frac(lim),
                "path": str(paths[0]), "sampled": True}
        return info
    return fake


def test_escalate_seed_raises_syncasm_limit_no_fallback(tmp_path, monkeypatch):
    seen = {}

    def fake_seed(reads, p, wd, mode="syncasm", final=True, fallback=True):
        seen.update(p=p, fallback=fallback, final=final, reads=reads)
        r = sd.SeedResult()
        r.status = "foreign_only"
        return r
    monkeypatch.setattr(smp, "sample", _fake_sample(lambda lim: lim / 1e10))
    monkeypatch.setattr(sd, "seed", fake_seed)
    fq = _fq(tmp_path / "r.fq", 50)
    p = Params()
    run = pl.Run(tmp_path / "out", p, False, None)
    e = pl._escalate_seed(run, 1, 4_000_000_000, "seed_foreign_only", [str(fq)], {"limit": 1_000_000_000, "frac": 0.1}, "syncasm")
    assert seen["fallback"] is False and seen["final"] is True and seen["p"].syncasm_fallback_gb == 0.0
    assert seen["p"].syncasm_max_bases > p.syncasm_max_bases                      # raised from 1 Gb to the new size
    assert e["escalation"]["trigger"] == "seed_foreign_only" and e["escalation"]["limit_to"] == 4_000_000_000
    assert e["seed"]["status"] == "foreign_only"
    # above the cap the subset limit is the cap
    pl._escalate_seed(run, 2, 8_000_000_000, "seed_not_found", [str(fq)], {"limit": 1_000_000_000, "frac": 0.1}, "syncasm")
    assert seen["p"].syncasm_max_bases == p.syncasm_escalate_max_bases


def test_seed_fallback_flag(tmp_path, monkeypatch):
    calls = []

    def fake(reads, p, wd, retry=True):
        calls.append(str(reads))
        r = sd.SeedResult()
        r.status = "foreign_only"
        return r
    monkeypatch.setattr(sd, "_seed_syncasm_on", fake)
    fq = _fq(tmp_path / "r.fq", 2000)
    r = sd.seed_syncasm(str(fq), Params(syncasm_max_bases=50_000), tmp_path / "w", fallback=False)
    assert len(calls) == 1 and r.status == "foreign_only"                          # subset verdict final, no full-read rerun


def test_seed_level_escalation_runs_once(tmp_path, monkeypatch):
    """foreign_only on a sample (frac < 1): escalate exactly once, stay foreign_only, status.json logs the trigger."""
    fq = _fq(tmp_path / "r.fq", 50)
    n = {"seed": 0, "esc": 0}
    monkeypatch.setattr(smp, "sample", _fake_sample(lambda lim: min(1.0, lim / 1e10)))

    def fake_seed(reads, p, wd, mode="syncasm", final=True, fallback=True):
        n["seed"] += 1
        n.setdefault("finals", []).append((final, fallback))
        r = sd.SeedResult()
        r.status = "foreign_only"
        r.groups = {"Anthozoa": 3}
        return r
    monkeypatch.setattr(sd, "seed", fake_seed)
    orig = pl._escalate_seed

    def counted(*a, **k):
        n["esc"] += 1
        return orig(*a, **k)
    monkeypatch.setattr(pl, "_escalate_seed", counted)
    out = tmp_path / "out"
    pl.run_reads([str(fq)], out, Params(taxon="Annelida"), annotate="fast")
    st = json.loads((out / "status.json").read_text())
    assert (n["seed"], n["esc"]) == (2, 1)
    # PLAN 10.3 step 5: the base round can still escalate -> final=False (no weak retry); E3 round final=True, fallback=False
    assert n["finals"] == [(False, True), (True, False)]
    assert st["status"] == "foreign_only"
    assert [e["trigger"] for e in st["escalation"]] == ["seed_foreign_only"] and st["escalation"][0]["seed_status"] == "foreign_only"
    # off: no escalation
    n.update(seed=0, esc=0, finals=[])
    out2 = tmp_path / "out2"
    pl.run_reads([str(fq)], out2, replace(Params(taxon="Annelida"), escalate_depth=0.0), annotate="fast")
    assert (n["seed"], n["esc"], n["finals"]) == (1, 0, [(True, True)])      # escalation off -> the base round is final
    # whole input already used (frac == 1): nothing to gain
    n.update(seed=0, esc=0, finals=[])
    monkeypatch.setattr(smp, "sample", _fake_sample(lambda lim: 1.0))
    pl.run_reads([str(fq)], tmp_path / "out3", Params(taxon="Annelida"), annotate="fast")
    assert (n["seed"], n["esc"], n["finals"]) == (1, 0, [(True, True)])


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
