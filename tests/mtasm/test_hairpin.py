"""DESIGN_GFA §7.2.2: hairpin artefacts H1 (gfa), H2 (graphcand), H3 (resolve_walks), H4 (inverted_terminal)."""
import random
from mtasm.config import Params
from mtasm.core.circ import circularize, inverted_terminal
from mtasm.core.graphcand import candidates_from_graph
from mtasm.core.model import AsmGraph, Edge, GeneHit, Node
from mtasm.io.fastx import revcomp
from mtasm.io.gfa import parse_gfa
from mtasm.sdbg.thread import resolve_walks


def _rs(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _gfa(tmp_path, link):
    f = tmp_path / "g.gfa"
    f.write_text("H\tVN:Z:1.0\nS\ta\t" + _rs(2000, 1) + "\tdp:f:30\n" + link + "\n")
    return parse_gfa(f)


def test_h1_hairpin_not_circular(tmp_path):
    g = _gfa(tmp_path, "L\ta\t+\ta\t-\t0M")
    assert not g.nodes["a"].circ_flag
    assert len(g.edges) == 1


def test_h1_true_self_loop_circular(tmp_path):
    g = _gfa(tmp_path, "L\ta\t+\ta\t+\t0M")
    assert g.nodes["a"].circ_flag


def _node(nid, n, seed, depth=30.0, genes=True):
    hits = [GeneHit("cox1", nid, 0, 1500, 1, 500.0, 1.0, "diamond")] if genes else []
    return Node(id=nid, seq=_rs(n, seed), length=n, depth=depth, depth_src="dp", genes=hits, role="mt" if genes else "unknown")


def test_h2_single_node_hairpin_is_linear():
    g = AsmGraph(nodes={"a": _node("a", 5000, 2)}, edges=[Edge("a", 1, "a", 0, 0)])
    cands, unres = candidates_from_graph(g, Params())
    assert len(cands) == 1
    assert cands[0].kind == "linear" and cands[0].reason == "hairpin_end" and not cands[0].circular_graph


def test_h2_fold_back_chain_not_ring():
    # a+ -> b+ -> b- -> a- : a fold-back pseudo-ring
    g = AsmGraph(nodes={"a": _node("a", 4000, 3), "b": _node("b", 3000, 4, genes=False)},
                 edges=[Edge("a", 1, "b", 1, 0), Edge("b", 1, "b", 0, 0)])
    cands, _ = candidates_from_graph(g, Params())
    assert cands and all(c.kind not in ("ring", "resolved") for c in cands)
    assert cands[0].reason == "hairpin_end"


# A=0, B=1: A+ -> B+ -> B- -> A- -> A+ (closed walk with fold-backs at both ends)
_HP = {0: {2}, 2: {3}, 3: {1}, 1: {0}}


def test_h3_hairpin_walk_blocked():
    r = resolve_walks(_HP, {0: 30.0, 1: 30.0}, {0: 1000, 1: 1000}, [], Params())
    assert r.status == "unresolved" and r.reason == "hairpin"


def test_h3_switch_off():
    r = resolve_walks(_HP, {0: 30.0, 1: 30.0}, {0: 1000, 1: 1000}, [], Params(), hairpin_check=False)
    assert r.status == "resolved"


def test_plant_ir_is_not_a_hairpin():
    # L+ -> I+ -> S+ -> I- -> L+ (inverted repeat I visited in both orientations, never adjacent o, o^1)
    s = {}
    for a, b in [(0, 2), (2, 4), (4, 3), (3, 0)]:
        s.setdefault(a, set()).add(b)
        s.setdefault(b ^ 1, set()).add(a ^ 1)
    walks = [[0, 2, 4]] * 5 + [[4, 3, 0]] * 5
    r = resolve_walks(s, {0: 30.0, 1: 60.0, 2: 30.0}, {0: 8000, 1: 2000, 2: 3000}, walks, Params())
    assert r.status == "resolved" and r.reason == "" and r.visits[1] == 2


def test_h4_inverted_terminal_diagnosis_only():
    p = Params()
    core, itr = _rs(8000, 5), _rs(300, 6)
    s = itr + core + revcomp(itr)
    ov = inverted_terminal(s, p)
    assert ov is not None and ov.ov == 300
    assert inverted_terminal(core, p) is None
    assert circularize(s, p)[1] == circularize(core, p)[1]
