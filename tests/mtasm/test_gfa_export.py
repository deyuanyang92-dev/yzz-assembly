"""Step 3: GFA export through the real pipeline (fixtures a = single ring, b = repeat-resolved multi-segment ring, e = broken / partial)."""
import json
import pytest
from mtasm.config import Params
from mtasm.io.fastx import read_fastx, revcomp
from mtasm.io.gfa import parse_gfa
from mtasm.pipeline import Run, _core, run_export, run_reads


def _run(fx, name, out, **kw):
    kw.setdefault("annotate", "fast")
    rc = run_reads([str(fx / name / "reads.fq")], out, Params(threads=2), prefix=name, **kw)
    return rc, json.loads((out / "status.json").read_text())


def _path_seq(gfa_path, pname):
    """Sequence spelled by walking a P line (overlaps from the L lines, closing edge removed)."""
    lines = [l.split("\t") for l in open(gfa_path).read().splitlines()]
    g = parse_gfa(gfa_path)
    ovs = {}
    for e in g.edges:
        ovs[(e.u, e.us, e.v, e.vs)] = e.overlap
        ovs[(e.v, 1 - e.vs, e.u, 1 - e.us)] = e.overlap
    segs = [(s[:-1], 1 if s[-1] == "+" else 0) for l in lines if l[0] == "P" and l[1] == pname for s in l[2].split(",")]
    sq = lambda k, d: g.nodes[k].seq if d else revcomp(g.nodes[k].seq)
    seq = sq(*segs[0])
    for a, b in zip(segs[:-1], segs[1:]):
        seq += sq(*b)[ovs[(a[0], a[1], b[0], b[1])]:]
    cl = ovs.get((segs[-1][0], segs[-1][1], segs[0][0], segs[0][1]), 0)
    return seq[:len(seq) - cl] if cl else seq


def _same_circle(a, b, tol=0.95):
    if abs(len(a) - len(b)) > 50:
        return False
    for x in (b, revcomp(b)):
        ks = {x[i:i + 31] for i in range(0, len(x) - 31)} | {(x + x)[i:i + 31] for i in range(len(x))}
        if sum(a[i:i + 31] in ks for i in range(0, len(a) - 31, 5)) / (len(a) / 5) >= tol:
            return True
    return False


def test_single_ring(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    rc, st = _run(fixtures_dir, "a", out)
    assert rc == 0 and st["graph"]["written"]
    assert sorted(st["outputs"]["graph"]) == ["graph/a.mito.gfa", "graph/a.mito.paths.tsv", "graph/a.utg.gfa"]
    g = parse_gfa(out / "graph" / "a.mito.gfa")
    ring = [n for n in g.nodes.values() if n.circ_flag and n.id.endswith("c")]
    assert ring and any(e.u == e.v and e.overlap == 0 for e in g.edges)        # self-loop 0M
    tsv = [l.split("\t") for l in (out / "graph" / "a.mito.paths.tsv").read_text().splitlines() if not l.startswith("#")]
    assert tsv[0][0] == "replicon" and tsv[1][0] == "a_mt_circle_1" and tsv[1][3] == "circle" and tsv[1][6] == "1"
    hdr = (out / "a_mt_circles.fasta").read_text().splitlines()[0]
    assert " graph_path=" + tsv[1][5] in hdr and "graph_length=" + tsv[1][4] in hdr and hdr.split()[0] == ">a_mt_circle_1"                  # R3: FASTA header carries the P-line path
    g2 = [l.split("\t") for l in (out / "graph" / "a.mito.gfa").read_text().splitlines()]
    assert any(l[0] == "P" and l[1] == "a_mt_circle_1" for l in g2)                            # one identifier for FASTA / P line / tsv
    s = [l for l in g2 if l[0] == "S" and l[1] in tsv[1][5]][0]
    assert any(x.startswith("KC:i:") for x in s) and any(x.startswith("SC:f:") for x in s) and any(x.startswith("CL:Z:#66c2a5") for x in s)
    r = next(iter(read_fastx(out / "a_mt_circles.fasta")))
    assert _same_circle(_path_seq(out / "graph" / "a.mito.gfa", "a_mt_circle_1"), r.seq)   # (e)


def test_multi_segment_ring(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    rc, st = _run(fixtures_dir, "b", out)
    assert rc == 0
    tsv = [l.split("\t") for l in (out / "graph" / "b.mito.paths.tsv").read_text().splitlines() if not l.startswith("#")][1:]
    assert tsv and tsv[0][2] == "resolved" and len(tsv[0][5].split(",")) >= 2 and tsv[0][6] == "1"
    r = next(iter(read_fastx(out / "b_mt_circles.fasta")))
    assert _same_circle(_path_seq(out / "graph" / "b.mito.gfa", "b_mt_circle_1"), r.seq)   # (e) with orientation / ov


def test_unresolved_or_partial_written(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    rc, st = _run(fixtures_dir, "e", out)
    assert st["n_partial"] >= 1 or st["n_circles"] >= 1
    assert st["graph"]["written"] and any(f.endswith("utg.gfa") for f in st["outputs"]["graph"])
    if any(f.endswith("mito.gfa") for f in st["outputs"]["graph"]):
        tsv = (out / "graph" / "e.mito.paths.tsv").read_text()
        for row in [l.split("\t") for l in tsv.splitlines() if l and not l.startswith("#")][1:]:
            if row[2] not in ("ring", "resolved"):                             # joined / linear / unresolved_part: no P line
                assert not any(l.startswith("P\t" + row[0] + "\t") for l in (out / "graph" / "e.mito.gfa").read_text().splitlines())


def test_gfa_deterministic(fixtures_dir, tmp_path):
    a, b = tmp_path / "o1", tmp_path / "o2"
    _run(fixtures_dir, "b", a)
    _run(fixtures_dir, "b", b)
    for f in ("utg.gfa", "mito.gfa", "mito.paths.tsv"):
        assert (a / "work/core/graph" / f).read_bytes() == (b / "work/core/graph" / f).read_bytes()      # (f)


def test_terminal_no_graph(fixtures_dir, tmp_path):
    run = Run(tmp_path / "o", Params(threads=2), False, "t")
    cj = run.work / "core" / "result.json"
    (run.work / "core").mkdir(parents=True, exist_ok=True)
    _core(run, "", "sdbg", {}, cj, "not_found")
    res = json.loads(cj.read_text())
    assert res["graph"] == {"written": False, "reason": "terminal:not_found"}
    from mtasm.export import writer
    st = writer.export_run(run.out, "t", run.p, res, run.status, None, "fast")
    assert st["outputs"]["graph"] == [] and not (run.out / "graph").exists() and not (run.work / "core" / "graph").exists()   # (g)


def test_export_new_prefix_copies_graph(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    _run(fixtures_dir, "a", out)
    assert run_export(out, annotate="fast", prefix="newp") == 0
    assert (out / "graph" / "newp.mito.gfa").exists() and not (out / "graph" / "a.mito.gfa").exists()     # (h)
    st = json.loads((out / "status.json").read_text())
    assert "graph/newp.mito.gfa" in st["outputs"]["graph"]


def test_old_run_without_graph_key(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    _run(fixtures_dir, "a", out)
    cj = out / "work" / "core" / "result.json"
    res = json.loads(cj.read_text())
    del res["graph"]
    cj.write_text(json.dumps(res))
    assert run_export(out, annotate="fast") == 0
    st = json.loads((out / "status.json").read_text())
    assert st["graph"]["reason"].startswith("absent") and st["outputs"]["graph"] == []


def test_export_new_prefix_renames_graph_ids(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    _run(fixtures_dir, "a", out)
    assert run_export(out, annotate="fast", prefix="newp") == 0
    gfa = (out / "graph" / "newp.mito.gfa").read_text()
    tsv = (out / "graph" / "newp.mito.paths.tsv").read_text()
    fa = (out / "newp_mt_circles.fasta").read_text().splitlines()[0]
    assert "a_mt_circle" not in gfa + tsv and "P\tnewp_mt_circle_1\t" in gfa and fa.startswith(">newp_mt_circle_1")
