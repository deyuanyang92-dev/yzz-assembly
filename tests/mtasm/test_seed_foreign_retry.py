"""R1-A (PLAN 7.1.1 + 8.1 M1-M6): strong seeds all foreign -> weak-seed retry (minus foreign-like unitigs) before foreign_only."""
import subprocess
from mtasm.config import Params
from mtasm.model import TaxonVote
from mtasm.reads import seed as sd


def _setup(monkeypatch, tmp_path, uts, hits_by_tag, verdict, cov=None):
    """uts: [(name, seq, kc)]; hits_by_tag: {'cand': {...}, 'weak_retry': {...}}; verdict: {name: 'in'|'out'}."""
    def fake_run(cmd, **kw):
        (tmp_path / "w" / "sa.utg.gfa").write_text("S\tx\n")
        return subprocess.CompletedProcess(cmd, 0)
    monkeypatch.setattr(sd.tools, "run", fake_run)
    monkeypatch.setattr(sd, "parse_gfa_unitigs", lambda g: uts)
    monkeypatch.setattr(sd, "_hit_ids", lambda fa, p, wd, tag: set(hits_by_tag.get(tag, ())))
    monkeypatch.setattr(sd.taxon, "taxon_vote", lambda fa, tx, p, wd: {n: TaxonVote(v, 1.0, 1.0, 2.0, "Cnidaria") for n, v in verdict.items()})
    seen = {}

    def fake_cov(q, t, wd, p, tag, min_block=200):
        seen["called"] = True
        return dict(cov or {})
    monkeypatch.setattr(sd, "_covered_by", fake_cov)
    return seen


UTS = [("strong_f", "A" * 3000, 9000), ("weak_in", "C" * 800, 2080), ("weak_fcopy", "G" * 800, 2080), ("weak_nohit", "T" * 700, 1750),
       ("low_kc", "CA" * 400, 1600), ("strong_nohit", "AC" * 1500, 9000)]   # KC/l: 2.6, 2.6, 2.5, 2.0, 3.0
P = dict(taxon="Annelida", seed_min_len=2000, seed_min_kc_per_bp=3.0, weak_min_len=500, weak_min_kc_per_bp=1.0, seed_foreign_retry=True)


def test_retry_rescues_weak_in(tmp_path, monkeypatch):
    seen = _setup(monkeypatch, tmp_path, UTS, {"cand": {"strong_f"}, "weak_retry": {"weak_in"}},
                  {"strong_f": "out", "weak_in": "in"}, cov={"weak_fcopy": 0.9})
    r = sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    assert r.status == "ok" and r.weak and r.ids == ["weak_in"] and r.foreign_ids == ["strong_f"] and r.foreign_retry == "weak_in"
    assert seen["called"] and (tmp_path / "w" / "bait.fa").exists()


def test_retry_nothing_stays_foreign_only(tmp_path, monkeypatch):
    _setup(monkeypatch, tmp_path, UTS, {"cand": {"strong_f"}, "weak_retry": set()}, {"strong_f": "out"})
    r = sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    assert r.status == "foreign_only" and r.foreign_ids == ["strong_f"] and r.foreign_retry == "none" and r.groups == {"Cnidaria": 2.0}


def test_foreign_like_weak_is_excluded(tmp_path, monkeypatch):
    """a weak unitig that is >= 0.5 covered by a foreign unitig never reaches diamond (the hit set only matters if it is queried)."""
    queried = {}
    _setup(monkeypatch, tmp_path, UTS, {"cand": {"strong_f"}, "weak_retry": {"weak_fcopy"}}, {"strong_f": "out", "weak_fcopy": "in"},
           cov={"weak_fcopy": 0.9, "weak_in": 0.1})
    orig = sd.write_fasta

    def spy(path, recs, width=0):
        queried[path.name] = [n for n, _ in recs]
        return orig(path, recs, width=width)
    monkeypatch.setattr(sd, "write_fasta", spy)
    monkeypatch.setattr(sd, "_hit_ids", lambda fa, p, wd, tag: ({"strong_f"} if tag == "cand" else {"weak_fcopy"} & set(queried.get("weak_retry.fa", ()))))
    r = sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    assert "weak_fcopy" not in queried["weak_retry.fa"] and "strong_f" not in queried["weak_retry.fa"]
    assert "weak_in" in queried["weak_retry.fa"] and r.status == "foreign_only" and r.foreign_retry == "none"


def test_flag_off_is_old_behaviour(tmp_path, monkeypatch):
    seen = _setup(monkeypatch, tmp_path, UTS, {"cand": {"strong_f"}, "weak_retry": {"weak_in"}}, {"strong_f": "out", "weak_in": "in"})
    r = sd._seed_syncasm_on("x.fq", Params(**{**P, "seed_foreign_retry": False}), tmp_path / "w")
    assert r.status == "foreign_only" and r.foreign_retry == "" and not seen and not r.weak


def test_ok_strong_unchanged(tmp_path, monkeypatch):
    _setup(monkeypatch, tmp_path, UTS, {"cand": {"strong_f"}}, {"strong_f": "in"})
    r = sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    assert r.status == "ok" and not r.weak and r.ids == ["strong_f"] and r.foreign_retry == ""


def test_band_filter(tmp_path, monkeypatch):
    """M3: KC/l 2.0 dropped, 2.6 kept, strong unitigs (already searched) not re-queried; seed_retry_min_kc_per_bp=0 = every weak unitig."""
    queried = {}
    for kc_min, expect in ((2.5, {"weak_in", "weak_fcopy", "weak_nohit"}), (0.0, {"weak_in", "weak_fcopy", "weak_nohit", "low_kc"})):
        _setup(monkeypatch, tmp_path, UTS, {"cand": {"strong_f"}, "weak_retry": set()}, {"strong_f": "out"})
        orig = sd.write_fasta

        def spy(path, recs, width=0, _o=orig):
            queried[path.name] = [n for n, _ in recs]
            return _o(path, recs, width=width)
        monkeypatch.setattr(sd, "write_fasta", spy)
        sd._seed_syncasm_on("x.fq", Params(**{**P, "seed_retry_min_kc_per_bp": kc_min}), tmp_path / "w")
        assert set(queried["weak_retry.fa"]) == expect, (kc_min, queried["weak_retry.fa"])
        assert "strong_f" not in queried["weak_retry.fa"] and "strong_nohit" not in queried["weak_retry.fa"]
        monkeypatch.undo()


def test_nonfinal_never_retries(tmp_path, monkeypatch):
    """M1: retry=False (not the final round) -> foreign_only with foreign_ids, no asm20 / weak diamond."""
    seen = _setup(monkeypatch, tmp_path, UTS, {"cand": {"strong_f"}, "weak_retry": {"weak_in"}}, {"strong_f": "out", "weak_in": "in"})
    r = sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w", retry=False)
    assert r.status == "foreign_only" and r.foreign_ids == ["strong_f"] and r.foreign_retry == "" and not seen


def _subset_env(monkeypatch, frac, calls):
    class FakeRes(sd.SeedResult):
        pass

    def fake_on(reads, p, wd, retry=True):
        calls.append((str(reads), retry))
        return sd.SeedResult(status="foreign_only")
    monkeypatch.setattr(sd, "_seed_syncasm_on", fake_on)
    monkeypatch.setattr(sd.os.path, "exists", lambda x: True)
    monkeypatch.setattr(sd.smp, "sample", lambda *a, **k: {"sampled": True, "path": "sub.fq", "frac": frac})


def test_near_full_subset_no_fallback(tmp_path, monkeypatch):
    """M2: frac >= 0.95 -> the subset verdict is final (one syncasm run, retry allowed if final)."""
    calls: list = []
    _subset_env(monkeypatch, 0.995, calls)
    r = sd.seed_syncasm("r.fq", Params(**P), tmp_path, final=True)
    assert calls == [("sub.fq", True)] and r.status == "foreign_only" and r.subset_frac == 0.995 and r.subset_fallback == ""
    calls.clear()
    sd.seed_syncasm("r.fq", Params(**P), tmp_path, final=False)
    assert calls == [("sub.fq", False)]


def test_small_subset_falls_back_without_retry_on_subset(tmp_path, monkeypatch):
    """frac < 0.95: subset round never retries; the fallback round retries only when final."""
    calls: list = []
    _subset_env(monkeypatch, 0.2, calls)
    r = sd.seed_syncasm("r.fq", Params(**P), tmp_path, final=True)
    assert [c[1] for c in calls] == [False, True] and r.subset_fallback == "foreign_only"
    calls.clear()
    sd.seed_syncasm("r.fq", Params(**P), tmp_path, final=False)
    assert [c[1] for c in calls] == [False, False]


def test_default_off():
    """PLAN 10.2 a: seed_foreign_retry is opt-in."""
    assert Params().seed_foreign_retry is False and Params().seed_retry_min_kc_per_bp == 2.5
    from mtasm import cli
    a = cli.build_parser().parse_args(["reads", "-i", "x.fq", "-o", "out"])
    assert a.seed_foreign_retry is False
    a = cli.build_parser().parse_args(["reads", "-i", "x.fq", "-o", "out", "--seed-foreign-retry"])
    assert a.seed_foreign_retry is True


def test_default_params_no_retry(tmp_path, monkeypatch):
    """default Params (no seed_foreign_retry kwarg): foreign_only stays foreign_only, no weak search."""
    seen = _setup(monkeypatch, tmp_path, UTS, {"cand": {"strong_f"}, "weak_retry": {"weak_in"}}, {"strong_f": "out", "weak_in": "in"})
    q = {k: v for k, v in P.items() if k != "seed_foreign_retry"}
    r = sd._seed_syncasm_on("x.fq", Params(**q), tmp_path / "w")
    assert r.status == "foreign_only" and r.foreign_retry == "" and not seen and not r.weak
