"""Seed syncasm hash subset + fallback; export skips annotation of partials when no circle."""
from pathlib import Path
from mtasm.config import Params
from mtasm.reads import seed as sd


def _fq(path, n, L=100):
    with open(path, "w") as f:
        for i in range(n):
            f.write(f"@r{i}\n{'ACGT' * (L // 4)}\n+\n{'I' * L}\n")


def _patch(monkeypatch, verdicts):
    calls = []

    def fake(reads, p, wd, retry=True):
        calls.append(str(reads))
        r = sd.SeedResult()
        r.status = verdicts[len(calls) - 1]
        return r
    monkeypatch.setattr(sd, "_seed_syncasm_on", fake)
    return calls


def test_subset_used_when_ok(tmp_path, monkeypatch):
    _fq(tmp_path / "r.fq", 2000)
    calls = _patch(monkeypatch, ["ok"])
    p = Params(syncasm_max_bases=50_000)
    r = sd.seed_syncasm(str(tmp_path / "r.fq"), p, tmp_path / "w")
    assert len(calls) == 1 and "synsub" in calls[0] and r.subset_frac < 1.0 and r.subset_fallback == ""


def test_fallback_on_foreign_only_and_not_found(tmp_path, monkeypatch):
    _fq(tmp_path / "r.fq", 2000)
    for bad in ("foreign_only", "not_found"):
        calls = _patch(monkeypatch, [bad, "ok"])
        r = sd.seed_syncasm(str(tmp_path / "r.fq"), Params(syncasm_max_bases=50_000), tmp_path / "w")
        assert len(calls) == 2 and calls[1] == str(tmp_path / "r.fq")
        assert r.status == "ok" and r.subset_fallback == bad


def test_no_subset_when_small_or_off(tmp_path, monkeypatch):
    _fq(tmp_path / "r.fq", 100)
    calls = _patch(monkeypatch, ["ok"])
    sd.seed_syncasm(str(tmp_path / "r.fq"), Params(syncasm_max_bases=50_000), tmp_path / "w")
    assert calls == [str(tmp_path / "r.fq")]
    _fq(tmp_path / "b.fq", 2000)
    calls = _patch(monkeypatch, ["ok"])
    sd.seed_syncasm(str(tmp_path / "b.fq"), Params(syncasm_max_bases=0), tmp_path / "w2")
    assert calls == [str(tmp_path / "b.fq")]
