"""Step 2c: cleanup_work (--keep-work off) deletes only recomputable files inside run.work and logs them."""
import json
import os
from mtasm.config import Params
from mtasm.pipeline import Run, cleanup_work


def _mk(tmp_path):
    run = Run(tmp_path / "out", Params(), False, "x")
    w = run.work
    ext = tmp_path / "external_reads.fq"
    ext.write_text("@a\nA\n+\nI\n")
    for d in ("sample", "seed", "recruit/next", "core/graph", "export"):
        (w / d).mkdir(parents=True, exist_ok=True)
    (w / "sample/reads.fq").write_text("r")
    (w / "sample/info.json").write_text("{}")
    (w / "sample/link.fq").symlink_to(ext)
    (w / "seed/seed.json").write_text("{}")
    (w / "seed/bait.fa").write_text(">a\nA\n")
    (w / "seed/syncasm.gfa").write_text("S")
    (w / "recruit/rec.fq").write_text("rec")
    (w / "recruit/recruit.json").write_text("{}")
    (w / "recruit/recruit.paf").write_text("p")
    (w / "recruit/next/bait.fa").write_text("b")
    (w / "recruit/next/x.paf").write_text("p")
    (w / "core/result.json").write_text("{}")
    (w / "core/graph/utg.gfa").write_text("H")
    (w / "export/e.txt").write_text("e")
    for s in ("sample", "seed", "recruit", "core"):
        (w / s / ".done").write_text("{}")
    run.inputs = [str(ext)]
    return run, ext


def test_cleanup(tmp_path):
    run, ext = _mk(tmp_path)
    w = run.work
    r = cleanup_work(run, 0)
    for keep in ("recruit/recruit.json", "core/result.json", "core/graph/utg.gfa", "export/e.txt",
                 "seed/seed.json", "seed/bait.fa", "sample/info.json", "core/.done"):
        assert (w / keep).exists(), keep
    for gone in ("recruit/recruit.paf", "recruit/next/bait.fa", "recruit/next/x.paf", "sample/reads.fq", "seed/syncasm.gfa"):
        assert not (w / gone).exists(), gone
    assert ext.exists()                                      # symlink target outside work is untouched
    assert r["files"] == 6 and not (w / "recruit/rec.fq").exists()
    lines = (w / "CLEANUP.log").read_text().strip().splitlines()
    assert len(lines) == r["files"] and all(len(l.split("\t")) == 3 for l in lines)
    for s in ("sample", "seed", "recruit"):                  # touched stages invalidated
        assert not (w / s / ".done").exists()
    assert (w / "core" / ".done").exists()


def test_cleanup_skips_user_input(tmp_path):
    run, ext = _mk(tmp_path)
    inp = run.work / "sample" / "reads.fq"
    run.inputs = [str(inp)]
    cleanup_work(run)
    assert inp.exists()


def test_level2_keeps_everything(tmp_path):
    run, _ = _mk(tmp_path)
    r = cleanup_work(run, 2)
    assert r["files"] == 0 and (run.work / "recruit/recruit.paf").exists() and not (run.work / "PRUNED.json").exists()


def test_level1_prunes_but_keeps_stages_done(tmp_path):
    """--keep 1 (default): bulk deleted, rec.fq kept, .done kept, PRUNED.json lists the deleted paths (Stage.done tolerates them)."""
    import json
    from mtasm.stage import Stage
    run, ext = _mk(tmp_path)
    w = run.work
    r = cleanup_work(run, 1)
    assert r["files"] == 5 and (w / "recruit/rec.fq").exists()
    for s in ("sample", "seed", "recruit", "core"):
        assert (w / s / ".done").exists(), s
    assert len(json.loads((w / "PRUNED.json").read_text())) == 5
    st = Stage(w, "seed", [w / "sample/reads.fq"], [w / "seed/seed.json"], "h")
    (w / "seed/.done").write_text(json.dumps({"stage": "seed", "params_hash": "h", "inputs": [[str(w / "sample/reads.fq"), 1, 1]], "outputs": []}))
    assert st.done()                                           # its pruned input is tolerated
    st2 = Stage(w, "seed", [w / "sample/other.fq"], [w / "seed/seed.json"], "h")
    (w / "seed/.done").write_text(json.dumps({"stage": "seed", "params_hash": "h", "inputs": [[str(w / "sample/other.fq"), 1, 1]], "outputs": []}))
    assert not st2.done()                                      # a missing, never-pruned input still invalidates


def test_level0_also_removes_rec_fq_and_invalidates(tmp_path):
    run, _ = _mk(tmp_path)
    r = cleanup_work(run, 0)
    assert r["files"] == 6 and not (run.work / "recruit/rec.fq").exists() and not (run.work / "recruit/.done").exists()


def test_level0_after_level1_invalidates_earlier_pruned_stages(tmp_path):
    """Opus R3 review: --keep 1 then --keep 0 must also unlink .done of stages whose files were pruned by the first call."""
    run, _ = _mk(tmp_path)
    cleanup_work(run, 1)
    cleanup_work(run, 0)
    for s in ("sample", "seed", "recruit"):                  # core had no pruned file: stays done
        assert not (run.work / s / ".done").exists(), s
