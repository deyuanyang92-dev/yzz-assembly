"""R7 adjudication of the Codex review (docs/R7_codex_review.md, docs/R7_adjudication.md): one regression test per finding
that held, each with the switch that restores the R6 behaviour where one exists."""
import random
from dataclasses import replace
import pytest
from mtasm import pipeline
from mtasm.config import Params
from mtasm.core import circ, decide, graphcand
from mtasm.core.graphcand import candidates_from_graph, collapse_bubbles
from mtasm.core.paths import RepliconSet
from mtasm.model import AsmGraph, Edge, GeneHit, Node, PathCand, Replicon


def _rs(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _node(nid, seq, depth=30.0, genes=None):
    hits = [GeneHit(x, nid, 0, min(len(seq), 1500), 1, 500.0, 1.0, "diamond") for x in (genes or [])]
    return Node(id=nid, seq=seq, length=len(seq), depth=depth, depth_src="dp", genes=hits)


def _g(nodes, edges):
    return AsmGraph(nodes={n.id: n for n in nodes}, edges=[Edge(*e) for e in edges])


# ------------------------------------------------------------------ H1: bubble arms must be homologous alleles
def _two_rings_sharing_a_node():
    return _g([_node("A", _rs(2000, 1), 60, ["COX1"]), _node("B1", _rs(10000, 2), 30, ["ND5"]),
               _node("B2", _rs(10000, 3), 30, ["ND4"])],
              [("A", 1, "B1", 1, 0), ("B1", 1, "A", 1, 0), ("A", 1, "B2", 1, 0), ("B2", 1, "A", 1, 0)])


def test_h1_two_chromosomes_sharing_a_segment_not_collapsed():
    cands, unres = candidates_from_graph(_two_rings_sharing_a_node(), Params())
    assert not any("bubbles_collapsed" in u for u in unres)
    assert {s for c in cands for s, _ in c.segs} == {"A", "B1", "B2"}       # neither chromosome is lost
    old, unres_old = candidates_from_graph(_two_rings_sharing_a_node(), replace(Params(), bubble_arm_min_shared=0.0))
    assert len(old) == 1 and old[0].length == 12000                         # R6 switch: the old collapse


def test_h1_homologous_arms_with_a_gene_only_on_the_dropped_arm_not_collapsed():
    b1 = _rs(10000, 2)
    b2 = "".join(c if i % 150 else ("A" if c != "A" else "C") for i, c in enumerate(b1))
    g = _g([_node("A", _rs(2000, 1), 60, ["COX1"]), _node("B1", b1, 30), _node("B2", b2, 30, ["ND4"])],
           [("A", 1, "B1", 1, 0), ("B1", 1, "A", 1, 0), ("A", 1, "B2", 1, 0), ("B2", 1, "A", 1, 0)])
    G = graphcand._G(g)
    I = set(range(3))
    _, _, notes = collapse_bubbles(G, I, G.sub(I), {i: G.depth_of(i) for i in I}, Params())
    assert notes == []
    g.nodes["B2"].genes = []                                                # same gene content: allelic, collapsed
    _, _, notes = collapse_bubbles(graphcand._G(g), I, graphcand._G(g).sub(I), {i: 30.0 if i else 60.0 for i in I}, Params())
    assert len(notes) == 1


# ------------------------------------------------------------------ H2: strict NUMT exclusion
def _rep(rid, L, genes, depth, circle=False):
    c = PathCand(id=rid, seq="A" * L, length=L, steps=[], genes=[GeneHit(g, rid, s, e, 1, 1.0, 1.0, "diamond") for g, s, e in genes])
    r = Replicon(id=rid, best=c, depth=depth)
    if circle:
        r.circ.circular = "yes"
        r.repcheck = "none"
    return r


CIRC_GENES = [(g, 1000 * k, 1000 * k + 900) for k, g in enumerate(["COX1", "COX2", "COX3", "CYTB", "ND1", "ND3", "ND5"])]


def _decide(lin, cdepth=100.0, p=None):
    return decide.decide(RepliconSet(replicons=[_rep("c1", 18000, CIRC_GENES, cdepth, True)], linears=[lin]), p or Params(),
                         has_reads=False)


@pytest.mark.parametrize("depth,cdepth,reason", [(20.0, 100.0, "linear_or_broken"), (0.0, 0.0, "linear_or_broken"),
                                                 (20.0, 100.0, "linear_molecule")])
def test_h2_short_flank_low_copy_piece_stays_partial(depth, cdepth, reason):
    """Codex case: 8 kb, COX1/2/3 over 2100 bp, flanks < 2 kb, 20x beside 100x (or no depth at all)."""
    lin = _rep("c0", 8000, [("COX1", 1500, 2200), ("COX2", 3000, 3700), ("COX3", 4500, 5200)], depth)
    lin.reason = reason
    _decide(lin, cdepth)
    assert lin.verdict == ("linear_molecule" if reason == "linear_molecule" else "partial") and lin.role != "numt"      # T15a: linear_molecule verdict
    lin2 = _rep("c0", 8000, [("COX1", 1500, 2200), ("COX2", 3000, 3700), ("COX3", 4500, 5200)], depth)
    _decide(lin2, cdepth, replace(Params(), numt_rule="r6"))                # R6 switch: excluded
    assert lin2.verdict == "excluded"


def test_h2_long_flank_linear_molecule_is_kept():
    lin = _rep("c0", 39628, [("CYTB", 22, 887), ("COX1", 3388, 4798), ("COX3", 6368, 6770)], 45.2)
    lin.reason = "linear_molecule"
    _decide(lin, 310.0)
    assert lin.verdict == "linear_molecule"                       # kept (not NUMT-excluded); T15a verdict


def test_h2_oatk_39kb_numt_still_excluded():
    """ERR13725949 oatk utg c1: 39628 bp, 45x beside a 310x circle, genes on 6.8 %, one 32.9 kb gene-free flank."""
    lin = _rep("c0", 39628, [("CYTB", 22, 887), ("COX1", 3388, 4798), ("COX3", 6368, 6770)], 45.2)
    _decide(lin, 310.0)
    assert lin.verdict == "excluded" and lin.reason == "numt_candidate"


def test_h2_unknown_depth_never_excludes():
    lin = _rep("c0", 39628, [("CYTB", 22, 887), ("COX1", 3388, 4798), ("COX3", 6368, 6770)], 0.0)
    _decide(lin, 310.0)
    assert lin.verdict == "partial"


# ------------------------------------------------------------------ H3: a 0M graph ring keeps its spelling
def _uxu_ring():
    U, X = _rs(600, 5), _rs(14800, 6)
    return _g([_node("u", U + X + U, 30, ["COX1"])], [("u", 1, "u", 1, 0)])


def test_h3_two_junction_repeat_copies_kept_on_0M_ring():
    cands, _ = candidates_from_graph(_uxu_ring(), Params())
    assert cands[0].length == 16000
    old, _ = candidates_from_graph(_uxu_ring(), replace(Params(), graph_ring_trim="always"))
    assert old[0].length == 15400


def test_h3_tandem_multimer_on_0M_ring_still_reduced():
    m = _rs(15000, 8)
    cands, _ = candidates_from_graph(_g([_node("u", m + m, 30, ["COX1"])], [("u", 1, "u", 1, 0)]), Params())
    assert cands[0].length == 15000


# ------------------------------------------------------------------ H4: indel-penalised identity, cut from alignment
def test_h4a_drifting_window_offsets_are_penalised():
    m = _rs(20000, 7)
    ds = [min(3 * w, 57, max(0, 57 - 3 * (w - 24))) for w in range(48)]
    d = "".join(m[100 * w + ds[w]: 100 * w + ds[w] + 100] for w in range(48))   # offsets drift to 57 and back: 114 edits
    assert circ.overlap_identity(d, m[:4800], Params()) < Params().overlap_identity
    assert circ.overlap_identity(d, m[:4800], replace(Params(), ident_indel_penalty=False)) == 1.0
    assert circ.terminal_overlap(m + d, Params()) is None


def test_h4b_cut_at_the_alignment_start_not_the_voted_diagonal():
    m = _rs(20000, 11)
    seq = m + m[:100] + "T" + m[100:1500]          # duplicated prefix with one insertion at 100
    cut, how, o = circ.circularize(seq, Params())
    assert how == "overlap" and cut == m


def test_h4_clean_overlap_unchanged():
    m = _rs(20000, 1)
    assert circ.circularize(m + m[:2500], Params())[0] == m


# ------------------------------------------------------------------ H5: several read files
def test_h5_multiple_read_files_combined(tmp_path, monkeypatch):
    f1, f2 = tmp_path / "r1.fq", tmp_path / "r2.fa"
    f1.write_text("@a\nACGTACGT\n+\nIIIIIIII\n")
    f2.write_text(">a\nTTTTGGGG\n")
    gfa = tmp_path / "in.gfa"
    gfa.write_text("H\tVN:Z:1.0\nS\tu\t" + _rs(16000, 3) + "\tdp:f:30\n")
    seen = []

    def fake(run, g, contigs, rd, cj):
        seen.append(rd)
        raise RuntimeError("stop")
    monkeypatch.setattr(pipeline, "_core_graph", fake)
    try:
        pipeline.run_contigs(gfa, tmp_path / "out", reads=[f1, f2], annotate="none")
    except Exception:
        pass
    assert seen and isinstance(seen[0], str)
    got = circ._reads_list(seen[0])
    assert [s for _, s in got] == ["ACGTACGT", "TTTTGGGG"] and len({n for n, _ in got}) == 2


# ------------------------------------------------------------------ M7: direct source -> sink edge
def test_m7_direct_edge_blocks_collapse():
    g = _g([_node("A", _rs(12000, 10), 60, ["COX1"]), _node("B", _rs(2400, 11), 20), _node("C", _rs(2400, 11), 20),
            _node("D", _rs(1800, 13), 60)],
           [("A", 1, "B", 1, 0), ("A", 1, "C", 1, 0), ("B", 1, "D", 1, 0), ("C", 1, "D", 1, 0), ("A", 1, "D", 1, 0), ("D", 1, "A", 1, 0)])
    G = graphcand._G(g)
    I = set(range(4))
    assert graphcand._bubble_paths(G.sub(I), 0, 6, {2, 4}) is not None and [] in graphcand._bubble_paths(G.sub(I), 0, 6, {2, 4})
    assert collapse_bubbles(G, I, G.sub(I), {i: G.depth_of(i) for i in I}, Params())[2] == []


# ------------------------------------------------------------------ M8: graph_length = spelled P path
def test_m8_graph_length_is_the_spelled_path(tmp_path):
    from mtasm.contigs.graphout import export_input_graph
    m = _rs(15861, 7)
    g = _g([_node("u", m + m, 30, ["COX1"])], [("u", 1, "u", 1, 15558)])
    c, _ = candidates_from_graph(g, Params())
    assert c[0].length == 15861                                       # candidate trimmed past the graph overlap
    r = Replicon(id="c0", best=c[0], depth=30)
    r.verdict = "circle"
    row = export_input_graph(g, [{"u"}], [r], tmp_path)["rows"][0]
    assert row[4] == 2 * 15861 - 15558 == 16164
