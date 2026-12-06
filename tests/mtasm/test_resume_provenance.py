"""P0-8: --resume keys include a per-stage code hash and a DB fingerprint (docs/DESIGN_P0-8_opus.md). Bare-env tests: no MTASM_DB / bench."""
import json
import shutil
from pathlib import Path
import pytest
import mtasm
from mtasm import cli
try:
    from mtasm import provenance
except ImportError:        # before P0-8 step 2: only the tests that need the module fail
    provenance = None
from mtasm.config import Params, STAGE_ORDER
from mtasm.pipeline import Run
from mtasm.stage import Stage, _stat

PKG = Path(mtasm.__file__).resolve().parent


def _db(tmp, name, size):
    d = tmp / name
    d.mkdir()
    (d / "ann.dmnd").write_bytes(b"a" * size)
    (d / "metasm.dmnd").write_bytes(b"m" * size)
    return d


def _hmm(tmp, name, size):
    d = tmp / name
    d.mkdir()
    (d / "Annelida.rrnL.hmm").write_bytes(b"h" * size)
    return d


@pytest.fixture
def env(tmp_path, monkeypatch):
    db1, hm1 = _db(tmp_path, "db1", 100), _hmm(tmp_path, "hmm1", 50)
    monkeypatch.setenv("MTASM_DB", str(db1))
    monkeypatch.setenv("MTASM_RRNA_HMM", str(hm1))
    return tmp_path


def _mark(run, names, tmp):
    inp = tmp / "in.txt"
    inp.write_text("x")
    outs = {}
    for n in names:
        out = tmp / f"out_{n}.txt"
        out.write_text("y")
        run.stage(n, [inp], [out]).mark()
        outs[n] = out
    return inp, outs


def _done(run, name, inp, outs):
    return run.stage(name, [inp], [outs[name]]).done()


def test_resume_reruns_seed_when_MTASM_DB_changes(env, monkeypatch):
    o = env / "o"
    r1 = Run(o, Params(), True, "x")
    inp, outs = _mark(r1, ["seed", "recruit", "core"], env)
    db2 = _db(env, "db2", 200)
    monkeypatch.setenv("MTASM_DB", str(db2))
    r2 = Run(o, Params(), True, "x")
    assert not any(_done(r2, n, inp, outs) for n in ("seed", "recruit", "core"))


def test_db_change_keeps_sample(env, monkeypatch):
    o = env / "o"
    r1 = Run(o, Params(), True, "x")
    inp, outs = _mark(r1, ["sample"], env)
    monkeypatch.setenv("MTASM_DB", str(_db(env, "db2", 200)))
    assert _done(Run(o, Params(), True, "x"), "sample", inp, outs)


def test_resume_reruns_when_rrna_hmm_changes(env, monkeypatch):
    o = env / "o"
    r1 = Run(o, Params(), True, "x")
    inp, outs = _mark(r1, ["core"], env)
    monkeypatch.setenv("MTASM_RRNA_HMM", str(_hmm(env, "hmm2", 77)))
    assert not _done(Run(o, Params(), True, "x"), "core", inp, outs)


def test_db_same_files_moved_path_still_done(env, monkeypatch):
    o = env / "o"
    r1 = Run(o, Params(), True, "x")
    inp, outs = _mark(r1, ["seed"], env)
    shutil.copytree(env / "db1", env / "db1b", copy_function=shutil.copy2)
    monkeypatch.setenv("MTASM_DB", str(env / "db1b"))
    assert _done(Run(o, Params(), True, "x"), "seed", inp, outs)


def _patch_core(monkeypatch):
    orig = provenance.stage_code_hashes
    monkeypatch.setattr(provenance, "stage_code_hashes", lambda root=None: {**orig(), "core": "ffffffffffff"})
    return orig()["core"]


def test_code_change_reruns_stage(env, monkeypatch):
    o = env / "o"
    r1 = Run(o, Params(), True, "x")
    inp, outs = _mark(r1, ["seed", "recruit", "core"], env)
    _patch_core(monkeypatch)
    r2 = Run(o, Params(), True, "x")
    assert not _done(r2, "core", inp, outs)
    assert _done(r2, "seed", inp, outs) and _done(r2, "recruit", inp, outs)


def test_old_done_without_code_hash_reruns(env):
    o = env / "o"
    r1 = Run(o, Params(), True, "x")
    inp = env / "in.txt"
    inp.write_text("x")
    out = env / "out.txt"
    out.write_text("y")
    st = r1.stage("core", [inp], [out])
    (st.dir / ".done").write_text(json.dumps({"stage": "core", "params_hash": st.params_hash, "inputs": [_stat(inp)],
                                              "outputs": [str(out)]}))
    assert not Run(o, Params(), True, "x").stage("core", [inp], [out]).done()
    assert Run(o, Params(), True, "x", ignore_code=True).stage("core", [inp], [out]).done()


def test_resume_ignore_code_reuses_and_records(env, monkeypatch, capsys):
    o = env / "o"
    r1 = Run(o, Params(), True, "x")
    inp, outs = _mark(r1, ["core"], env)
    was = _patch_core(monkeypatch)
    r2 = Run(o, Params(), True, "x", ignore_code=True)
    called = []
    st = r2.stage("core", [inp], [outs["core"]])
    assert r2.timed("core", lambda: called.append(1), st) is False and not called
    rec = r2.status["stages"]["core"]
    assert rec["skipped"] is True and rec["code_mismatch_ignored"] == {"was": was, "now": "ffffffffffff"}
    assert len(r2.status["warnings"]) == 1
    assert "--resume-ignore-code" in capsys.readouterr().err


def test_ignore_code_does_not_ignore_db(env, monkeypatch):
    o = env / "o"
    inp, outs = _mark(Run(o, Params(), True, "x"), ["seed"], env)
    monkeypatch.setenv("MTASM_DB", str(_db(env, "db2", 200)))
    assert not _done(Run(o, Params(), True, "x", ignore_code=True), "seed", inp, outs)


def _changed(tmp, name, relpath, extra):
    dst = tmp / name / "mtasm"
    shutil.copytree(PKG, dst, ignore=shutil.ignore_patterns("__pycache__"))
    with open(dst / relpath, "a") as f:
        f.write(extra)
    return provenance.stage_code_hashes(root=dst)


def test_stage_code_scope(tmp_path):
    base = provenance.stage_code_hashes(root=PKG)
    cases = [("core/canon.py", "\n_P08_PROBE = 1\n", {"core"}),
             ("reads/seed.py", "\n_P08_PROBE = 1\n", {"seed", "recruit", "flye", "core"}),
             ("reads/sample.py", "\n_P08_PROBE = 1\n", set(STAGE_ORDER)),
             ("export/annot.py", "\n_P08_PROBE = 1\n", set()),
             ("core/canon.py", "\n# only a comment\n", set())]
    for i, (rel, extra, want) in enumerate(cases):
        h = _changed(tmp_path, f"c{i}", rel, extra)
        assert {s for s in STAGE_ORDER if h[s] != base[s]} == want, (rel, extra)


def test_every_package_file_classified():
    import fnmatch
    files = provenance.stage_code_files(root=PKG)
    allf = sorted(str(f.relative_to(PKG)) for f in PKG.rglob("*") if f.suffix in (".py", ".c") and "__pycache__" not in f.parts)
    assert allf
    core = set(files["core"])
    for f in allf:
        assert f in core or any(fnmatch.fnmatch(f, g) for g in provenance.UNSTAGED_CODE), f
    assert not [f for f in core if f.startswith("export/")]
    prev = set()
    for s in STAGE_ORDER:
        assert prev <= set(files[s]), s
        prev = set(files[s])


def test_status_has_provenance(env):
    o = env / "o"
    run = Run(o, Params(), False, "x")
    run.flush()
    st = json.loads((o / "status.json").read_text())
    assert st["mtasm_version"] == mtasm.__version__ and st["code_hash"]
    assert set(st["code_hashes"]) >= set(STAGE_ORDER)
    assert st["db"]["fingerprint"] and st["resume_ignore_code"] is False


def test_cli_resume_ignore_code_flag():
    ap = cli.build_parser()
    assert ap.parse_args(["reads", "-i", "a", "-o", "o", "--resume-ignore-code"]).resume_ignore_code is True
    assert ap.parse_args(["contigs", "-i", "a", "-o", "o", "--resume-ignore-code"]).resume_ignore_code is True
    assert ap.parse_args(["reads", "-i", "a", "-o", "o"]).resume_ignore_code is False
