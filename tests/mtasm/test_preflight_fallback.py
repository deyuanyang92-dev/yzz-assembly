"""Preflight fail-fast (exit 2 before any stage) and capped syncasm fallback."""
from pathlib import Path
from mtasm import pipeline
from mtasm.config import Params
from mtasm.reads import seed as sd


def _fq(path, n, L=100):
    with open(path, "w") as f:
        for i in range(n):
            f.write(f"@r{i}\n{'ACGT' * (L // 4)}\n+\n{'I' * L}\n")


def test_missing_db_exits_2_without_stages(tmp_path, monkeypatch, capsys):
    _fq(tmp_path / "r.fq", 10)
    monkeypatch.setenv("MTASM_DB", str(tmp_path / "nodb"))
    monkeypatch.setattr(pipeline.smp, "sample", lambda *a, **k: (_ for _ in ()).throw(AssertionError("sample ran")))
    out = tmp_path / "out"
    assert pipeline.run_reads([str(tmp_path / "r.fq")], out, Params()) == 2
    err = capsys.readouterr().err
    assert "mtasm: error:" in err and "MTASM_DB" in err
    assert not out.exists()


def test_missing_tool_exits_2(tmp_path, monkeypatch, capsys):
    _fq(tmp_path / "r.fq", 10)
    (tmp_path / "db").mkdir()
    (tmp_path / "db" / "ann.dmnd").write_text("x")
    monkeypatch.setenv("MTASM_DB", str(tmp_path / "db"))
    orig = pipeline.tools.find
    monkeypatch.setattr(pipeline.tools, "find", lambda n: None if n == "syncasm" else orig(n) or "/bin/true")
    assert pipeline.run_reads([str(tmp_path / "r.fq")], tmp_path / "out", Params()) == 2
    assert "syncasm" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_contigs_missing_db_exits_2(tmp_path, monkeypatch):
    (tmp_path / "c.fa").write_text(">a\nACGT\n")
    monkeypatch.setenv("MTASM_DB", str(tmp_path / "nodb"))
    assert pipeline.run_contigs(str(tmp_path / "c.fa"), tmp_path / "out", Params()) == 2
    assert not (tmp_path / "out").exists()


def _patch(monkeypatch, verdicts):
    calls = []

    def fake(reads, p, wd, retry=True):
        calls.append(str(reads))
        r = sd.SeedResult()
        r.status = verdicts[len(calls) - 1]
        return r
    monkeypatch.setattr(sd, "_seed_syncasm_on", fake)
    return calls


def test_fallback_capped_superset(tmp_path, monkeypatch):
    _fq(tmp_path / "r.fq", 4000)                  # 400 kb
    calls = _patch(monkeypatch, ["foreign_only", "ok"])
    p = Params(syncasm_max_bases=50_000, syncasm_fallback_gb=200_000 / 1e9)
    r = sd.seed_syncasm(str(tmp_path / "r.fq"), p, tmp_path / "w")
    assert "synsub2" in calls[1] and r.status == "ok" and r.subset_fallback == "foreign_only"
    n1 = sum(1 for _ in open(calls[0])) // 4
    n2 = sum(1 for _ in open(calls[1])) // 4
    assert n1 < n2 < 4000
    assert set(l for l in open(calls[0]) if l.startswith("@")) <= set(l for l in open(calls[1]) if l.startswith("@"))


def test_fallback_cap_off(tmp_path, monkeypatch):
    _fq(tmp_path / "r.fq", 2000)
    calls = _patch(monkeypatch, ["not_found", "ok"])
    sd.seed_syncasm(str(tmp_path / "r.fq"), Params(syncasm_max_bases=50_000, syncasm_fallback_gb=0), tmp_path / "w")
    assert calls[1] == str(tmp_path / "r.fq")
