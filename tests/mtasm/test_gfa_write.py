"""Step 3: write_gfa round trip, self-loop / orientation / tag conventions, segs of joined fragments."""
import random
from mtasm.config import Params
from mtasm.core import paths
from mtasm.core.model import AsmGraph, Edge, Node, PathCand
from mtasm.io.fastx import revcomp
from mtasm.io.gfa import parse_gfa, write_gfa


def _graph():
    g = AsmGraph(source="sdbg", has_reads=True)
    g.nodes["utg000001c"] = Node("utg000001c", "ACGTACGTAC", 10, 87.5, "sdbg", True)
    g.nodes["utg000002l"] = Node("utg000002l", "AAAACCCCGG", 10, 12.0, "sdbg", False)
    g.nodes["utg000003l"] = Node("utg000003l", "CCGGTTTTAA", 10, 12.5, "sdbg", False)
    g.edges = [Edge("utg000001c", 1, "utg000001c", 1, 0), Edge("utg000002l", 1, "utg000003l", 0, 4),
               Edge("utg000003l", 1, "utg000002l", 1, 3)]
    return g


def _read(path):
    return open(path).read().splitlines()


def test_roundtrip(tmp_path):
    g = _graph()
    seqs = {n.id: n.seq for n in g.nodes.values()}
    f = tmp_path / "x.gfa"
    st = write_gfa(g, f, seqs, [("mt1", [("utg000002l", "+"), ("utg000003l", "-")])], {"utg000001c": {"xe": 16, "xc": 1}})
    assert st == {"segments": 3, "links": 3, "paths": 1, "bases": 30}
    h = parse_gfa(f)
    assert set(h.nodes) == set(g.nodes)
    for k, n in g.nodes.items():
        m = h.nodes[k]
        assert (m.seq, m.length, m.depth, m.circ_flag) == (n.seq, n.length, n.depth, n.circ_flag)
    assert [(e.u, e.us, e.v, e.vs, e.overlap) for e in h.edges] == [(e.u, e.us, e.v, e.vs, e.overlap) for e in g.edges]
    assert not (tmp_path / "x.gfa.tmp").exists()
    txt = _read(f)
    assert any(l.startswith("S\tutg000001c\t") and "xe:i:16" in l and "xc:i:1" in l and "KC:i:875" in l for l in txt)
    assert "P\tmt1\tutg000002l+,utg000003l-\t*" in txt


def test_selfloop_zero_m_orientation_no_ll(tmp_path):
    g = _graph()
    f = tmp_path / "x.gfa"
    write_gfa(g, f, {n.id: n.seq for n in g.nodes.values()})
    txt = _read(f)
    assert "L\tutg000001c\t+\tutg000001c\t+\t0M" in txt                 # (b)
    assert "L\tutg000002l\t+\tutg000003l\t-\t4M" in txt                 # (c) Edge(us=0 -> vs) written as '-'
    assert "L\tutg000003l\t+\tutg000002l\t+\t3M" in txt
    assert not any("ll:" in l for l in txt)                                  # (d)


def test_circ_flag_without_selfedge_gets_loop(tmp_path):
    g = AsmGraph()
    g.nodes["n1"] = Node("n1", "ACGT", 4, 5.0, "x", True)
    f = tmp_path / "x.gfa"
    st = write_gfa(g, f, {"n1": "ACGT"})
    assert st["links"] == 1 and parse_gfa(f).nodes["n1"].circ_flag


def test_missing_seq_star_with_ln(tmp_path):
    g = _graph()
    f = tmp_path / "x.gfa"
    write_gfa(g, f, {})
    assert "S\tutg000002l\t*\tLN:i:10\tKC:i:120\tSC:f:12.000\tdp:f:12.000" in _read(f)


def test_oatk_compatible_depth_tags(tmp_path):
    """R3: Oatk (path.c:2426) reads only KC / FC (integer KC / LN); Bandage / parse_gfa read dp first: all three are written, no double counting."""
    g = _graph()
    f = tmp_path / "x.gfa"
    write_gfa(g, f, {}, None, {"utg000001c": {"CL": "#66c2a5", "LB": "utg000001c 88x mt1", "xe": 16, "ex": 0.5}})
    s = next(l for l in _read(f) if l.startswith("S\tutg000001c"))
    kv = dict(t.split(":", 1) for t in s.split("\t")[3:])
    assert kv["LN"] == "i:10" and kv["KC"] == "i:875" and kv["SC"] == "f:87.500" and kv["dp"] == "f:87.500"
    assert kv["CL"] == "Z:#66c2a5" and kv["LB"] == "Z:utg000001c 88x mt1" and kv["xe"] == "i:16" and kv["ex"] == "f:0.5"
    kc, ln = int(kv["KC"][2:]), int(kv["LN"][2:])
    assert kc // ln == 87                                       # what Oatk's integer division sees
    write_gfa(g, f, {n.id: n.seq for n in g.nodes.values()}, None, {"utg000001c": {"CL": "#66c2a5"}})
    assert parse_gfa(f).nodes["utg000001c"].depth == 87.5      # dp wins, KC / SC are not added


# ---- segs of joined fragments (x[1] == 1 means the fragment is taken reverse-complemented)
def test_flip_segs():
    assert paths.flip_segs([("a", "+"), ("b", "-")]) == [("b", "+"), ("a", "-")]


def test_join_linear_segs_follow_strand():
    r = random.Random(5)
    g = "".join(r.choice("ACGT") for _ in range(9000))
    gg = g + g
    fr = [gg[0:3250], gg[3000:6250], revcomp(gg[6000:9250])]           # third fragment given on the other strand
    cands = [PathCand(id=f"u{i}", seq=s, length=len(s), kind="linear", depth=30.0, source="sdbg", segs=[(f"t.{i}", "+")])
             for i, s in enumerate(fr)]
    reads = [gg[i:i + 3000] for i in range(0, 9000, 100)]
    out = paths.join_linear(cands, reads, Params())
    j = [c for c in out if c.kind == "joined"]
    assert len(j) == 1 and len(j[0].segs) == 3
    dbl = j[0].seq * 2
    pos = []
    for k, s in j[0].segs:
        piece = fr[int(k[2:])]
        piece = piece if s == "+" else revcomp(piece)
        assert piece[300:500] in dbl                                    # the strand written in segs is the strand in the sequence
        pos.append(dbl.index(piece[300:500]))
    assert pos == sorted(pos) or pos[1:] + pos[:1] == sorted(pos[1:] + pos[:1])   # in path order (circular rotation allowed)


def test_path_in_graph_closing_edge():
    from mtasm.sdbg.graph import path_in_graph
    e = {("a", 1, "b", 1), ("b", 0, "a", 0), ("b", 1, "c", 0), ("c", 1, "b", 0)}       # a+ -> b+ -> c-  (both orientations stored)
    p = [("a", "+"), ("b", "+"), ("c", "-")]
    assert path_in_graph(p, e, False) == 1
    assert path_in_graph(p, e, True) == 0                                            # no edge c- -> a+: not closed
    assert path_in_graph(p, e | {("c", 0, "a", 1)}, True) == 1
    assert path_in_graph([("a", "+")], {("a", 1, "a", 1)}, True) == 1                 # 0M self-loop ring
    assert path_in_graph([("a", "+")], set(), True) == 0                              # circle by overlap only: not a graph circle
    assert path_in_graph([], e, False) == 0
