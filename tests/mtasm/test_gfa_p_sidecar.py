"""Phase 2 step 1: GFA P lines -> AsmGraph.paths (write_gfa round trip) and sidecar FASTA for '*' S lines."""
from __future__ import annotations
import gzip
import pytest
from mtasm.model import AsmGraph, Edge, Node
from mtasm.io.gfa import parse_gfa, write_gfa


def _g():
    g = AsmGraph()
    g.nodes["a"] = Node("a", "ACGTACGTAA", 10, 5.0)
    g.nodes["b"] = Node("b", "CCCCGGGGTT", 10, 6.0)
    g.edges = [Edge("a", 1, "b", 0, 2)]
    return g


def test_p_lines_roundtrip(tmp_path):
    g = _g()
    paths = [("mt1", [("a", "+"), ("b", "-")]), ("mt2", [("b", "+")])]
    f = tmp_path / "x.gfa"
    write_gfa(g, f, {n.id: n.seq for n in g.nodes.values()}, paths)
    h = parse_gfa(f)
    assert h.paths == paths
    f2 = tmp_path / "y.gfa"
    write_gfa(h, f2, {n.id: n.seq for n in h.nodes.values()}, h.paths)
    assert f2.read_text() == f.read_text()
    assert getattr(h, "circ_paths", []) == []          # P lines are not circularity hints


def test_p_line_overlap_column_forms(tmp_path):
    f = tmp_path / "x.gfa"
    f.write_text("S\ta\tACGT\nS\tb\tGGCC\nP\tp1\ta+,b-\t2M\nP\tp2\tb-\nP\tp3\ta-,b+\t*\n")
    assert parse_gfa(f).paths == [("p1", [("a", "+"), ("b", "-")]), ("p2", [("b", "-")]), ("p3", [("a", "-"), ("b", "+")])]


@pytest.mark.parametrize("pline", ["P\tp1", "P\tp1\t*\t*", "P\t\ta+\t*", "P\tp1\ta,b+\t*", "P\tp1\ta+,,b+\t*",
                                   "P\tp1\t+\t*"])
def test_malformed_p_line(tmp_path, pline):
    f = tmp_path / "x.gfa"
    f.write_text("S\ta\tACGT\nS\tb\tGGCC\n" + pline + "\n")
    with pytest.raises(ValueError, match="malformed P line"):
        parse_gfa(f, strict_paths=True)


def test_malformed_p_line_default_is_lenient(tmp_path, caplog):
    f = tmp_path / "x.gfa"
    f.write_text("S\ta\tACGT\nS\tb\tGGCC\nP\tbad\ta,b+\t*\nP\tok\ta+,b-\t*\n")
    with caplog.at_level("WARNING"):
        g = parse_gfa(f)
    assert g.paths == [("ok", [("a", "+"), ("b", "-")])] and set(g.nodes) == {"a", "b"}
    assert "malformed P line" in caplog.text


def test_gfa_gz_sidecar_next_to_original(tmp_path):
    from mtasm.contigs.load import load_input
    d = tmp_path / "in"
    d.mkdir()
    with gzip.open(d / "g.gfa.gz", "wt") as fh:
        fh.write("S\ts1\t*\tLN:i:4\nS\ts2\tACGTA\nL\ts1\t+\ts2\t+\t0M\n")
    (d / "g.fa").write_text(">s1\nGGTT\n")
    g, _ = load_input(d / "g.gfa.gz", workdir=tmp_path / "wd")
    assert g.nodes["s1"].seq == "GGTT"


def _star_gfa(path):
    path.write_text("H\tVN:Z:1.0\nS\ts1\t*\tLN:i:4\nS\ts2\tACGTA\nL\ts1\t+\ts2\t+\t0M\n")
    return path


@pytest.mark.parametrize("side", ["g.fa", "g.fasta", "g.fna", "g.gfa.fa", "g.gfa.fasta", "g.fa.gz"])
def test_sidecar_found(tmp_path, side):
    f = _star_gfa(tmp_path / "g.gfa")
    s = tmp_path / side
    data = ">s1 some desc\nGGTT\n"
    if side.endswith(".gz"):
        with gzip.open(s, "wt") as fh:
            fh.write(data)
    else:
        s.write_text(data)
    g = parse_gfa(f)
    assert g.nodes["s1"].seq == "GGTT" and g.nodes["s2"].seq == "ACGTA"


def test_explicit_fasta_wins(tmp_path):
    f = _star_gfa(tmp_path / "g.gfa")
    (tmp_path / "g.fa").write_text(">s1\nGGTT\n")
    assert parse_gfa(f, fasta={"s1": "CCAA"}).nodes["s1"].seq == "CCAA"
    p = tmp_path / "other.fasta"
    p.write_text(">s1\nTTTT\n")
    assert parse_gfa(f, fasta=p).nodes["s1"].seq == "TTTT"
    assert parse_gfa(f, fasta=str(p)).nodes["s1"].seq == "TTTT"


def test_sidecar_missing_raises_with_names(tmp_path):
    f = _star_gfa(tmp_path / "g.gfa")
    with pytest.raises(ValueError, match="no sequence") as ei:
        parse_gfa(f)
    msg = str(ei.value)
    for n in ("g.fa", "g.fasta", "g.fna", "g.gfa.fa", "g.gfa.fasta", "g.fa.gz"):
        assert n in msg


def test_sidecar_lacks_segment_raises(tmp_path):
    f = _star_gfa(tmp_path / "g.gfa")
    (tmp_path / "g.fa").write_text(">other\nGGTT\n")
    with pytest.raises(ValueError, match="s1 has no sequence"):
        parse_gfa(f)


def test_no_sidecar_lookup_without_star(tmp_path):
    f = tmp_path / "g.gfa"
    f.write_text("S\ts1\tACGT\n")
    (tmp_path / "g.fa").write_text("not a fasta at all\n")      # would raise if it were read
    assert parse_gfa(f).nodes["s1"].seq == "ACGT"
