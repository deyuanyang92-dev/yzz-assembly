"""DESIGN_GFA §3.1-3.3, §7.5 fix 2: graphcand.candidates_from_graph and contigs.screen on synthetic graphs (no diamond)."""
import random
from mtasm.config import Params
from mtasm.contigs import screen
from mtasm.core import graphcand
from mtasm.core.graphcand import candidates_from_graph
from mtasm.model import AsmGraph, Edge, GeneHit, Node


def _rs(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _node(nid, n, seed, depth=30.0, genes=False, circ=False):
    hits = [GeneHit("cox1", nid, 0, min(n, 1500), 1, 500.0, 1.0, "diamond")] if genes else []
    return Node(id=nid, seq=_rs(n, seed), length=n, depth=depth, depth_src="dp", circ_flag=circ, genes=hits)


def _mut(seq, seed, every=150):
    """R7 H1: an allelic copy of seq (one SNP per ~every bp): bubble arms must be homologous to be collapsed."""
    r = random.Random(seed)
    s = list(seq)
    for i in range(r.randrange(every), len(s), every):
        s[i] = r.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def _g(nodes, edges):
    return AsmGraph(nodes={n.id: n for n in nodes}, edges=[Edge(*e) for e in edges])


def _ring():
    return _g([_node("a", 9000, 1, genes=True), _node("b", 6000, 2)], [("a", 1, "b", 1, 0), ("b", 1, "a", 1, 0)])


def test_two_node_ring():
    g = _ring()
    cands, unres = candidates_from_graph(g, Params())
    assert len(cands) == 1 and not unres
    c = cands[0]
    assert c.kind == "ring" and c.circular_graph and c.length == 15000 and c.source == "graph"
    assert c.seq == g.nodes["a"].seq + g.nodes["b"].seq
    assert c.segs == [("a", "+"), ("b", "+")]


def test_single_node_self_loop_ring():
    g = _g([_node("a", 15000, 3, genes=True)], [("a", 1, "a", 1, 0)])
    cands, _ = candidates_from_graph(g, Params())
    assert len(cands) == 1 and cands[0].kind == "ring" and cands[0].length == 15000


def test_linear_chain():
    g = _g([_node("a", 5000, 4, genes=True), _node("b", 4000, 5)], [("a", 1, "b", 0, 0)])
    cands, _ = candidates_from_graph(g, Params())
    assert len(cands) == 1 and cands[0].kind == "linear" and cands[0].length == 9000
    assert cands[0].segs == [("a", "+"), ("b", "-")]


def test_theta_without_reads_unresolved():
    # Y -> R -> X -> R -> Y, R the 2-copy repeat: no reads -> never guessed
    g = _g([_node("Y", 5000, 6, genes=True), _node("R", 1000, 7, depth=60.0), _node("X", 4000, 8, genes=True)],
           [("Y", 1, "R", 1, 0), ("R", 1, "X", 1, 0), ("X", 1, "R", 1, 0), ("R", 1, "Y", 1, 0)])
    cands, unres = candidates_from_graph(g, Params())
    assert len(unres) == 1 and unres[0]["reason"] == "repeat_conflict"
    assert unres[0]["copy"] == {"Y": 1, "R": 2, "X": 1}
    assert cands and all(c.kind == "unresolved_part" and c.reason == "repeat_conflict" for c in cands)


def test_graph_too_large(monkeypatch):
    monkeypatch.setattr(graphcand, "GRAPH_MAX_NODES", 1)
    cands, unres = candidates_from_graph(_ring(), Params())
    assert unres[0]["reason"] == "graph_too_large" and unres[0]["n_nodes"] == 2
    assert {c.kind for c in cands} == {"unresolved_part"}


def test_mt_subgraph_threshold_per_component():
    nodes = [_node("s1", 5000, 10, depth=100.0, genes=True), _node("lo1", 3000, 11, depth=5.0),
             _node("ok1", 3000, 12, depth=20.0),
             _node("s2", 5000, 13, depth=1000.0, genes=True), _node("lo2", 3000, 14, depth=50.0)]
    g = _g(nodes, [("s1", 1, "lo1", 1, 0), ("s1", 1, "ok1", 1, 0), ("s2", 1, "lo2", 1, 0)])
    comps = screen.mt_subgraph(g, {"s1", "s2"}, Params())
    assert comps == [{"s1", "ok1"}, {"s2"}]


def test_prefilter_small_component_budget(monkeypatch):
    monkeypatch.setattr(screen, "SCREEN_MAX_BASES", 100)
    monkeypatch.setattr(screen, "SCREEN_SMALL_COMP_BASES", 500)
    monkeypatch.setattr(screen, "SCREEN_SMALL_BUDGET", 250)
    big = [_node(f"n{i}", 1000, 20 + i, depth=10.0) for i in range(3)]
    small = [_node("c_circ", 100, 30, depth=1.0, circ=True), _node("c_hi", 100, 31, depth=50.0),
             _node("c_mid", 100, 32, depth=20.0), _node("c_low", 100, 33, depth=1.0)]
    g = _g(big + small, [("n0", 1, "n1", 1, 0), ("n1", 1, "n2", 1, 0)])
    kept, info = screen.prefilter(g, Params())
    assert info["mode"] == "filtered" and info["global_median"] == 10.0
    assert {"c_circ", "c_hi"} <= kept
    assert "c_mid" not in kept and "c_low" not in kept and not kept & {"n0", "n1", "n2"}
    assert info["small_comps"] == 2 and info["small_truncated"] == 1


def test_prefilter_small_graph_keeps_all():
    g = _g([_node("a", 600, 40), _node("b", 300, 41)], [])
    kept, info = screen.prefilter(g, Params())
    assert kept == {"a"} and info["mode"] == "all"


# ------------------------------------------------------------------ R7: 50/50 bubble collapse is deterministic
def _bubble_5050(order_seed):
    """Ring A -> {B1 | B2} -> C -> A, equal-depth (50/50) equal-length arms; nodes and edges shuffled by order_seed."""
    nodes = [_node("A", 12000, 10, depth=66.0, genes=True), _node("B1", 2400, 11, depth=33.0),
             _node("B2", 2400, 12, depth=33.0), _node("C", 1800, 13, depth=66.0)]
    nodes[2].seq = _mut(nodes[1].seq, 12)                      # R7 H1: allelic (homologous) arms
    edges = [("A", 1, "B1", 1, 0), ("A", 1, "B2", 1, 0), ("B1", 1, "C", 1, 0), ("B2", 1, "C", 1, 0), ("C", 1, "A", 1, 0)]
    r = random.Random(order_seed)
    r.shuffle(nodes)
    r.shuffle(edges)
    return _g(nodes, edges)


def _rot_norm(seq, anchor):
    i = seq.find(anchor)
    return seq[i:] + seq[:i]


def test_5050_bubble_collapse_deterministic_under_input_order():
    import json
    from mtasm.io.fastx import revcomp
    outs = []
    for order_seed in (1, 2, 3, 4):
        g = _bubble_5050(order_seed)
        cands, unres = candidates_from_graph(g, Params())
        assert len(cands) == 1 and cands[0].kind == "resolved"
        notes = unres[0]["bubbles_collapsed"]
        anchor = g.nodes["A"].seq[:200]
        outs.append((json.dumps(notes, sort_keys=True).encode(), _rot_norm(cands[0].seq, anchor).encode()))
    assert len(set(outs)) == 1                                 # byte-identical whatever the GFA node / edge order
    b1, b2 = (_bubble_5050(0).nodes[k].seq for k in ("B1", "B2"))
    want = "B1" if min(b1, revcomp(b1)) < min(b2, revcomp(b2)) else "B2"
    assert json.loads(outs[0][0])[0]["dropped"] == ["B2" if want == "B1" else "B1"]


def test_5050_bubble_same_arm_from_either_strand():
    """The same bubble written on the reverse strand (all edges flipped) keeps the same arm."""
    g = _bubble_5050(0)
    flipped = _g(list(g.nodes.values()), [(e.v, 1 - e.vs, e.u, 1 - e.us, e.overlap) for e in g.edges])
    d1 = candidates_from_graph(g, Params())[1][0]["bubbles_collapsed"][0]["dropped"]
    d2 = candidates_from_graph(flipped, Params())[1][0]["bubbles_collapsed"][0]["dropped"]
    assert d1 == d2
