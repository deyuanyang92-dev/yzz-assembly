"""Round 4 end-to-end (fixtures a, same data dependencies as test_gfa_export): paths.tsv lengths, prefix rename, --keep 1 + resume."""
import json
import pytest
from mtasm.config import Params
from mtasm.io.fastx import read_fastx
from mtasm.pipeline import run_export, run_reads


def _run(fx, out, name="a", prefix=None, inputs=None, **kw):
    rc = run_reads(inputs or [str(fx / name / "reads.fq")], out, Params(threads=2), prefix=prefix or name, **kw)
    return rc, json.loads((out / "status.json").read_text())


def _split(fx, tmp_path, name="a"):
    """Two input files: the sampler then always writes work/sample/reads.fq (a single small file is used in place and never pruned)."""
    L = (fx / name / "reads.fq").read_text().splitlines(keepends=True)
    recs = [L[i:i + 4] for i in range(0, len(L), 4)]
    h = len(recs) // 2
    a, b = tmp_path / "in1.fq", tmp_path / "in2.fq"
    a.write_text("".join("".join(r) for r in recs[:h]))
    b.write_text("".join("".join(r) for r in recs[h:]))
    return [str(a), str(b)]


def test_paths_tsv_lengths_match_fasta(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    rc, st = _run(fixtures_dir, out)
    assert rc == 0
    rows = [l.split("\t") for l in (out / "graph" / "a.mito.paths.tsv").read_text().splitlines() if not l.startswith("#")]
    assert rows[0][-2:] == ["final_length", "polished"]
    r = next(iter(read_fastx(out / "a_mt_circles.fasta")))
    assert int(rows[1][-2]) == len(r.seq) and rows[1][-1] in ("yes", "no")
    hdr = (out / "a_mt_circles.fasta").read_text().splitlines()[0]
    assert f"length={len(r.seq)}" in hdr and f"graph_length={rows[1][4]}" in hdr and " graph_path=" in hdr and " path=" not in hdr.replace("graph_path=", "")


@pytest.mark.parametrize("old", ["A", "utg"])
def test_export_prefix_rename_boundary(fixtures_dir, tmp_path, old):
    out = tmp_path / "o"
    _run(fixtures_dir, out, prefix=old)
    src = (out / "graph" / f"{old}.mito.gfa").read_text().splitlines()
    assert run_export(out, annotate="fast", prefix="NEW") == 0
    new = (out / "graph" / "NEW.mito.gfa").read_text().splitlines()
    assert len(src) == len(new)
    for x, y in zip(src, new):
        a, b = x.split("\t"), y.split("\t")
        if a[0] == "S":
            assert a[:3] == b[:3] and [t for t in a[3:] if not t.startswith("LB:Z:")] == [t for t in b[3:] if not t.startswith("LB:Z:")]
            assert "LB:Z:" in x and [t.replace(old + "_mt", "NEW_mt") for t in a[3:]] == b[3:]
        elif a[0] == "P":
            assert b[1] == a[1].replace(old, "NEW", 1) and a[2:] == b[2:]
        else:
            assert x == y
    assert "utg000001c" in "\n".join(new)                                       # segment ids keep their utg prefix even when old prefix is utg


def test_keep1_resume_after_downstream_change(fixtures_dir, tmp_path):
    out, ins = tmp_path / "o", _split(fixtures_dir, tmp_path)
    rc, st = _run(fixtures_dir, out, inputs=ins)                               # default --keep 1 prunes work/sample/reads.fq
    assert rc == 0 and not (out / "work/sample/reads.fq").exists()
    for s in ("seed", "recruit", "core"):
        (out / "work" / s / ".done").unlink()
    rc2, st2 = _run(fixtures_dir, out, inputs=ins, resume=True)
    assert rc2 == 0 and st2["status"] != "error" and st2["stages"]["sample"].get("regenerated_for") == "seed"


def test_seed_mode_change_reruns_seed(fixtures_dir, tmp_path):
    out, ins = tmp_path / "o", _split(fixtures_dir, tmp_path)
    rc, _ = _run(fixtures_dir, out, inputs=ins)
    assert rc == 0 and not (out / "work/sample/reads.fq").exists()
    rc2, st2 = _run(fixtures_dir, out, inputs=ins, resume=True, seed_mode="protein")
    assert st2["status"] != "error" and "skipped" not in st2["stages"]["seed"] and st2["stages"]["sample"].get("regenerated_for") == "seed"
    assert st2["evidence"]["seed_mode"] == "protein"
