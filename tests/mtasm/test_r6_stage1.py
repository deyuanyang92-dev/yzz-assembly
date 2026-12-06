"""Round 6 stage 1: terminal overlap without the 999 bp cap (+ junction-tandem guard), single-node ring circularize,
allelic bubble collapse, NUMT exclusion next to circles, no-depth screening, no-reads evidence label, default prefix."""
import random
import pytest
from mtasm import pipeline
from mtasm.config import Params, preset
from mtasm.contigs import screen
from mtasm.core import circ, decide, graphcand
from mtasm.core.graphcand import candidates_from_graph, collapse_bubbles
from mtasm.model import AsmGraph, Edge, GeneHit, Node, PathCand, Replicon
from mtasm.core.paths import RepliconSet
from mtasm.export import status as stt


def _rs(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _node(nid, seq, depth=30.0, genes=False, src="dp", circ_flag=False):
    hits = [GeneHit("cox1", nid, 0, min(len(seq), 1500), 1, 500.0, 1.0, "diamond")] if genes else []
    return Node(id=nid, seq=seq, length=len(seq), depth=depth, depth_src=src, circ_flag=circ_flag, genes=hits)


def _mut(seq, seed, every=150):
    """R7 H1: an allelic copy of seq (one SNP per ~every bp): bubble arms must be homologous to be collapsed."""
    r = random.Random(seed)
    s = list(seq)
    for i in range(r.randrange(every), len(s), every):
        s[i] = r.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def _g(nodes, edges):
    return AsmGraph(nodes={n.id: n for n in nodes}, edges=[Edge(*e) for e in edges])


# ------------------------------------------------------------------ task 1: terminal_overlap / circularize
@pytest.mark.parametrize("ov", [300, 1000, 2500, 5000])
def test_terminal_overlap_no_upper_cap(ov):
    m = _rs(20000, 1)                    # 5 kb overlap on 20 kb: 1.25 copies, still terminal_overlap's (< tandem_min_copies 1.3)
    o = circ.terminal_overlap(m + m[:ov], Params())
    assert o is not None and o.shift == 20000 and o.ov == ov
    cut, how, _ = circ.circularize(m + m[:ov], Params())
    assert cut == m and how == "overlap"


def test_long_overlap_hands_over_to_tandem_cut():
    """5 kb on 16 kb = 1.31 copies >= tandem_min_copies: tandem_cut owns it and still trims to the unit."""
    m = _rs(16000, 1)
    assert circ.terminal_overlap(m + m[:5000], Params()) is None
    cut, how, _ = circ.circularize(m + m[:5000], Params())
    assert cut == m and how == "tandem"


def test_terminal_overlap_hands_over_to_tandem_at_min_copies():
    m = _rs(10000, 2)
    seq = m + m[:4000]                      # 1.4 copies >= tandem_min_copies 1.3 -> tandem_cut, not terminal_overlap
    assert circ.terminal_overlap(seq, Params()) is None
    cut, how, _ = circ.circularize(seq, Params())
    assert cut == m and how == "tandem"


def test_terminal_overlap_junction_tandem_not_cut():
    """A real 3-copy tandem array split by the start/end (U2 U3 X U1): the 'overlap' U1~U2 is a repeat copy, not redundancy."""
    u, x = _rs(400, 3), _rs(14000, 4)
    seq = u + u + x + u
    assert circ.terminal_overlap(seq, Params()) is None
    assert circ.circularize(seq, Params())[1] == ""


def test_inverted_terminal_keeps_overlap_max_bound():
    """overlap_max (999) is kept only as the H4 ITR scan bound: a 600 bp ITR is reported, the direct-overlap rule is not used."""
    p = Params()
    core, itr = _rs(14000, 5), _rs(600, 6)
    seq = itr + core + circ.revcomp(itr)
    it = circ.inverted_terminal(seq, p)
    assert it is not None and abs(it.ov - 600) <= 10
    assert circ.terminal_overlap(seq, p) is None


def test_ont_preset_identity():
    p = preset("ONT")
    assert p.overlap_identity == 0.95 and p.tandem_identity == 0.95
    assert Params().overlap_identity == 0.99


def test_single_node_ring_wrong_loop_overlap_trimmed():
    """ERR12760787 utg004270c: a dimer node whose L self-overlap is too short leaves a 303 bp redundancy; form 2 now trims it."""
    m = _rs(15861, 7)
    g = _g([_node("u", m + m, genes=True)], [("u", 1, "u", 1, 15558)])
    cands, _ = candidates_from_graph(g, Params())
    assert len(cands) == 1 and cands[0].length == 15861 and cands[0].seq == m


def test_single_node_ring_correct_loop_unchanged():
    m = _rs(15000, 8)
    g = _g([_node("u", m, genes=True)], [("u", 1, "u", 1, 0)])
    cands, _ = candidates_from_graph(g, Params())
    assert cands[0].seq == m


# ------------------------------------------------------------------ task 3: bubbles
def _bubble_ring(d1=47.0, d2=16.0, l2=2410, dA=66.0, dC=63.0, src="dp"):
    nodes = [_node("A", _rs(12000, 10), dA, genes=True, src=src), _node("B1", _rs(2400, 11), d1, src=src),
             _node("B2", (_mut(_rs(2400, 11), 12) + _rs(max(0, l2 - 2400), 14))[:l2], d2, src=src), _node("C", _rs(1800, 13), dC, src=src)]
    edges = [("A", 1, "B1", 1, 0), ("A", 1, "B2", 1, 0), ("B1", 1, "C", 1, 0), ("B2", 1, "C", 1, 0), ("C", 1, "A", 1, 0)]
    return _g(nodes, edges)


def test_allelic_bubble_collapsed_to_ring():
    g = _bubble_ring()
    cands, unres = candidates_from_graph(g, Params())
    assert len(cands) == 1 and cands[0].circular_graph and cands[0].length == 12000 + 2400 + 1800
    assert [s for s, _ in cands[0].segs] == ["A", "B1", "C"] or sorted(s for s, _ in cands[0].segs) == ["A", "B1", "C"]
    assert unres[0]["reason"] == "resolved_with_notes" and unres[0]["bubbles_collapsed"][0]["dropped"] == ["B2"]


def test_p3_like_crossed_bubble():
    """ERR14835533 p3 shape: A -> {B1, B2} -> {C1, C2} -> A with B1 -> C1, B1 -> C2, B2 -> C1 only."""
    nodes = [_node("A", _rs(12081, 20), 66.0, genes=True), _node("B1", _rs(2411, 21), 47.0), _node("B2", _mut(_rs(2411, 21), 22), 16.0),
             _node("C1", _rs(1812, 23), 61.0), _node("C2", _mut(_rs(1812, 23), 24) + "ACGTA", 1.0)]
    edges = [("A", 1, "B1", 1, 0), ("A", 1, "B2", 1, 0), ("B1", 1, "C1", 1, 0), ("B1", 1, "C2", 1, 0), ("B2", 1, "C1", 1, 0),
             ("C1", 1, "A", 1, 0), ("C2", 1, "A", 1, 0)]
    g = _g(nodes, edges)
    cands, unres = candidates_from_graph(g, Params())       # C2 (1x) is already left out by mt_subgraph's depth threshold
    assert len(cands) == 1 and sorted(s for s, _ in cands[0].segs) == ["A", "B1", "C1"]
    assert [d for b in unres[0]["bubbles_collapsed"] for d in b["dropped"]] == ["B2"]
    G = graphcand._G(g)                                     # the whole crossed region: one superbubble A+ -> A+
    I = set(range(len(G.ids)))
    _, _, notes = collapse_bubbles(G, I, G.sub(I), {i: G.depth_of(i) for i in I}, Params())
    assert sorted(d for b in notes for d in b["dropped"]) == ["B2", "C2"]


def test_bubble_with_copy_number_difference_not_collapsed():
    """Both arms at the flank depth sum to 2x flank: they are not alternatives -> left to copy propagation (no reads: unresolved)."""
    g = _bubble_ring(d1=66.0, d2=66.0, dC=66.0)
    cands, unres = candidates_from_graph(g, Params())
    assert unres[0]["reason"] == "repeat_conflict" and "bubbles_collapsed" not in unres[0]


def test_bubble_with_length_difference_not_collapsed():
    g = _bubble_ring(l2=2700)              # arms differ by 300 bp > max(50, 10 % x 2700)
    _, unres = candidates_from_graph(g, Params())
    assert unres[0]["reason"] == "repeat_conflict"


def test_bubble_without_depth_not_collapsed():
    g = _bubble_ring(src="none")
    _, unres = candidates_from_graph(g, Params())
    assert unres[0]["reason"] == "repeat_conflict"


def test_tandem_loop_is_not_a_bubble():
    nodes = [_node("A", _rs(12000, 30), 60.0, genes=True), _node("R", _rs(800, 31), 180.0), _node("C", _rs(2000, 32), 60.0)]
    edges = [("A", 1, "R", 1, 0), ("R", 1, "R", 1, 0), ("R", 1, "C", 1, 0), ("C", 1, "A", 1, 0)]
    g = _g(nodes, edges)
    G = graphcand._G(g)
    I = set(range(3))
    depth = {i: G.depth_of(i) for i in I}
    I2, _, notes = collapse_bubbles(G, I, G.sub(I), depth, Params())
    assert I2 == I and notes == []


# ------------------------------------------------------------------ task 4: NUMT
def _rep(rid, L, genes, depth, circle=False):
    c = PathCand(id=rid, seq="A" * L, length=L, steps=[], genes=[GeneHit(g, rid, s, e, 1, 1.0, 1.0, "diamond") for g, s, e in genes])
    r = Replicon(id=rid, best=c, depth=depth)
    if circle:
        r.circ.circular = "yes"
        r.repcheck = "none"
    return r


_CIRC_GENES = [(g, 1000 * k, 1000 * k + 900) for k, g in enumerate(["COX1", "COX2", "COX3", "CYTB", "ND1", "ND5", "rrnL"])]


def _decide(lin, circles=True):
    rs = RepliconSet(replicons=[_rep("c1", 18000, _CIRC_GENES, 310.0, circle=True)] if circles else [], linears=[lin])
    return decide.decide(rs, Params(), has_reads=False)


def test_numt_partial_excluded_next_to_circle():
    lin = _rep("c0", 39628, [("COX1", 20000, 21500), ("COX3", 22000, 22800), ("CYTB", 23000, 24100)], 45.0)
    d = _decide(lin)
    assert d.status == "complete" and lin.verdict == "excluded" and lin.role == "numt" and lin.reason == "numt_candidate"


def test_numt_partial_kept_without_circle():
    lin = _rep("c0", 39628, [("COX1", 20000, 21500)], 45.0)
    d = _decide(lin, circles=False)
    assert d.status == "partial" and lin.verdict == "partial"


def test_numt_partial_kept_when_gene_unique():
    lin = _rep("c0", 39628, [("COX1", 20000, 21500), ("ATP8", 22000, 22150)], 45.0)
    assert _decide(lin).status == "complete_with_partial"


def test_numt_partial_kept_at_mt_depth():
    lin = _rep("c0", 39628, [("COX1", 20000, 21500)], 300.0)
    assert _decide(lin).status == "complete_with_partial"


def test_dense_mt_fragment_not_numt():
    lin = _rep("c0", 6000, [("COX1", 200, 1700), ("COX2", 1800, 2500), ("COX3", 2600, 3400), ("CYTB", 3500, 4600),
                            ("ND1", 4700, 5650)], 40.0)
    assert _decide(lin).status == "complete_with_partial"


# ------------------------------------------------------------------ task 2: screening without depth
def test_prefilter_nodepth_short_first(monkeypatch):
    monkeypatch.setattr(screen, "SCREEN_MAX_BASES", 1000)
    monkeypatch.setattr(screen, "SCREEN_FIRST_MAX_LEN", 5000)
    g = _g([_node("s", _rs(3000, 40), 0.0, src="none"), _node("big", _rs(8000, 41), 0.0, src="none"),
            _node("bigc", _rs(8000, 42), 0.0, src="none", circ_flag=True)], [])
    kept, info = screen.prefilter(g, Params())
    assert info["mode"] == "nodepth_short_first" and kept == {"s", "bigc"}


def test_screen_graph_falls_back_when_short_pass_empty(monkeypatch, tmp_path):
    import mtasm.core.genes as genes
    monkeypatch.setattr(screen, "SCREEN_MAX_BASES", 1000)
    monkeypatch.setattr(screen, "SCREEN_FIRST_MAX_LEN", 5000)
    calls = []

    def fake(fa, p, wd):
        ids = [l[1:].strip() for l in open(fa) if l.startswith(">")]
        calls.append(sorted(ids))
        return [GeneHit("cox1", "big", 0, 1500, 1, 1.0, 1.0, "diamond")] if "big" in ids else []
    monkeypatch.setattr(genes, "locate_pcg", fake)
    g = _g([_node("s", _rs(3000, 43), 0.0, src="none"), _node("big", _rs(8000, 44), 0.0, src="none")], [])
    seeds, _ = screen.screen_graph(g, Params(), tmp_path)
    assert seeds == {"big"} and calls == [["s"], ["big"]]


def test_fasta_screen_sets(monkeypatch):
    monkeypatch.setattr(screen, "SCREEN_MAX_BASES", 10_000)
    monkeypatch.setattr(screen, "SCREEN_FIRST_MAX_LEN", 9000)
    p = Params()
    c = {"a": "A" * 8000, "b": "A" * 20000, "tiny": "A" * 100}
    first, fb, mode = screen.fasta_screen_sets(c, p)
    assert mode == "short_first" and [n for n, _ in first] == ["a"] and [n for n, _ in fb] == ["b"]
    monkeypatch.setattr(screen, "SCREEN_MAX_BASES", 10 ** 9)
    first, fb, mode = screen.fasta_screen_sets(c, p)
    assert mode == "all" and sorted(n for n, _ in first) == ["a", "b"] and fb == []


# ------------------------------------------------------------------ task 1d: no-reads evidence label
def test_no_reads_evidence_label(tmp_path):
    assert stt.no_reads_run({"evidence": {"evidence": "e1_only(no_reads)"}})
    assert not stt.no_reads_run({"evidence": {}})
    row = {"id": "c1", "role": "mt", "verdict": "circle", "reason": "", "length": 10, "depth": 1, "rel_copy": 1, "circular": "yes",
           "method": "graph", "span_reads": None, "repcheck": "none", "gene_completeness": {}, "variants": []}
    stt.write_tables(tmp_path, [row], no_reads=True)
    lines = (tmp_path / "candidates.tsv").read_text().splitlines()
    assert lines[0].endswith("\tevidence") and lines[1].endswith("\te1_only(no_reads)")
    assert stt.evidence_text(dict(row, span_reads=7), False) == "graph+reads:7"


# ------------------------------------------------------------------ task 5: default prefix
def test_default_prefix(tmp_path):
    d = tmp_path / "ERR14835533.0.25.s11"
    d.mkdir()
    assert pipeline.default_prefix(d / "rec.fq") == "ERR14835533"
    assert pipeline.default_prefix(tmp_path / "SRR1.fastq.gz") == "SRR1"
    assert pipeline.default_prefix(d / "sa.utg.final.gfa") == "ERR14835533"


def test_run_reads_flye_prefix_inherits_sample(tmp_path, monkeypatch):
    from mtasm.asm import flye as fl
    d = tmp_path / "ERR14835533.0.25.s11"
    d.mkdir()
    (d / "rec.fq").write_text("@r\nACGT\n+\nIIII\n")
    monkeypatch.setattr(fl, "available", lambda: True)
    seen = {}

    class Stop(Exception):
        pass

    def fake_run(outdir, p, resume, prefix, **kw):
        seen["prefix"] = prefix
        raise Stop
    monkeypatch.setattr(pipeline, "Run", fake_run)
    with pytest.raises(Stop):
        pipeline.run_reads([str(d / "rec.fq")], str(tmp_path / "o"), Params(), assembler="flye")
    assert seen["prefix"] == "ERR14835533"
