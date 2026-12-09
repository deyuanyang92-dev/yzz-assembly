"""R1-A (PLAN 7.1.1): strong seeds all foreign -> weak-seed retry (minus foreign-like unitigs) before foreign_only."""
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


UTS = [("strong_f", "A" * 3000, 9000), ("weak_in", "C" * 800, 1200), ("weak_fcopy", "G" * 800, 1200), ("weak_nohit", "T" * 700, 900)]
P = dict(taxon="Annelida", seed_min_len=2000, seed_min_kc_per_bp=3.0, weak_min_len=500, weak_min_kc_per_bp=1.0)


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
    r = sd._seed_syncasm_on("x.fq", Params(seed_foreign_retry=False, **P), tmp_path / "w")
    assert r.status == "foreign_only" and r.foreign_retry == "" and not seen and not r.weak


def test_ok_strong_unchanged(tmp_path, monkeypatch):
    _setup(monkeypatch, tmp_path, UTS, {"cand": {"strong_f"}}, {"strong_f": "in"})
    r = sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    assert r.status == "ok" and not r.weak and r.ids == ["strong_f"] and r.foreign_retry == ""
