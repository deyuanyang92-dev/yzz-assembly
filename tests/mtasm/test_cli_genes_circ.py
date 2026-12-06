"""Phase 2 step 5: thin CLI wrappers mtasm genes / mtasm circ (main([...]) + tmp_path; no diamond DB needed)."""
import random

import pytest

from mtasm import cli
from mtasm.model import GeneHit


def _rand(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _read_tsv(path):
    rows = [ln.rstrip("\n").split("\t") for ln in open(path)]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def test_parser_accepts_genes_and_circ_arguments():
    ap = cli.build_parser()
    a = ap.parse_args(["genes", "-i", "x.fa", "-o", "y.tsv", "--taxon", "Annelida", "--gencode", "5", "-t", "2",
                       "--workdir", "w"])
    assert (a.cmd, a.input, a.out, a.taxon, a.gencode, a.threads, a.workdir) == ("genes", "x.fa", "y.tsv", "Annelida", 5, 2, "w")
    b = ap.parse_args(["circ", "-i", "x.fa", "-o", "o.fa", "--reads", "r1.fq", "r2.fq", "--report", "r.tsv"])
    assert (b.cmd, b.input, b.out, b.reads, b.report) == ("circ", "x.fa", "o.fa", ["r1.fq", "r2.fq"], "r.tsv")


def test_genes_help_states_coordinates(capsys):
    with pytest.raises(SystemExit):
        cli.main(["genes", "--help"])
    h = " ".join(capsys.readouterr().out.split())
    assert "1-based, inclusive" in h and "0-based half-open" in h


def test_circ_trims_circular_and_reports_linear(tmp_path):
    body = _rand(6000, 7)
    lin = _rand(5000, 8)
    fa = tmp_path / "in.fa"
    fa.write_text(f">ring\n{body + body[:200]}\n>lin\n{lin}\n")
    rc = cli.main(["circ", "-i", str(fa), "-o", str(tmp_path / "out.fa"), "--report", str(tmp_path / "rep.tsv")])
    assert rc == 0
    rep = {r["seq"]: r for r in _read_tsv(tmp_path / "rep.tsv")}
    assert rep["ring"]["status"] == "circular" and rep["ring"]["length"] == "6200" and rep["ring"]["out_length"] == "6000"
    assert rep["ring"]["overlap"] == "200"
    assert rep["lin"]["status"] == "linear" and rep["lin"]["out_length"] == "5000"
    from mtasm.io.fastx import read_fastx
    out = {r.name: r.seq for r in read_fastx(tmp_path / "out.fa")}
    assert len(out["ring"]) == 6000 and out["ring"] in (body + body) and out["lin"] == lin


def _ring_fa(tmp_path):
    body = _rand(6000, 7)
    fa = tmp_path / "in.fa"
    fa.write_text(f">ring\n{body + body[:200]}\n")
    return fa, body + body[:200]


def test_circ_reads_multi_file_are_sequences_not_paths(tmp_path, monkeypatch):
    from mtasm.core import circ
    fa, _ = _ring_fa(tmp_path)
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    r1.write_text("@a\nACGTACGTAC\n+\nIIIIIIIIII\n")
    r2.write_text("@b\nGGGGCCCCAA\n+\nIIIIIIIIII\n@c\nTTTTAAAACC\n+\nIIIIIIIIII\n")
    seen = {}

    def fake_map(refs, reads, p, preset=None, workdir=None):
        seen["reads"] = circ._reads_list(reads)
        return {k: [] for k in refs}
    monkeypatch.setattr(circ, "map_reads", fake_map)
    assert cli.main(["circ", "-i", str(fa), "--reads", str(r1), str(r2), "--report", str(tmp_path / "rep.tsv")]) == 0
    assert [s for _, s in seen["reads"]] == ["ACGTACGTAC", "GGGGCCCCAA", "TTTTAAAACC"]
    assert [n for n, _ in seen["reads"]] == ["a", "b", "c"]


def test_circ_unresolved_keeps_untrimmed_sequence(tmp_path, monkeypatch):
    from mtasm.core import circ
    fa, full = _ring_fa(tmp_path)
    r1 = tmp_path / "r1.fq"
    r1.write_text("@a\nACGTACGTAC\n+\nIIIIIIIIII\n")
    monkeypatch.setattr(circ, "map_reads", lambda refs, reads, p, preset=None, workdir=None: {k: [] for k in refs})
    out = tmp_path / "o.fa"
    assert cli.main(["circ", "-i", str(fa), "-o", str(out), "--reads", str(r1), str(r1), "--report", str(tmp_path / "rep.tsv")]) == 0
    row = _read_tsv(tmp_path / "rep.tsv")[0]
    assert row["status"] == "unresolved" and row["out_length"] == row["length"] == "6200"
    from mtasm.io.fastx import read_fastx
    assert {r.name: r.seq for r in read_fastx(out)}["ring"] == full


def test_circ_platform_selects_preset(tmp_path, monkeypatch):
    from mtasm.core import circ
    fa, _ = _ring_fa(tmp_path)
    r1 = tmp_path / "r1.fq"
    r1.write_text("@a\nACGTACGTAC\n+\nIIIIIIIIII\n")
    got = []

    def fake_map(refs, reads, p, preset=None, workdir=None):
        got.append((p.map_preset, p.overlap_identity, p.tandem_identity))
        return {k: [] for k in refs}
    monkeypatch.setattr(circ, "map_reads", fake_map)
    for plat in ("HIFI", "ONT"):
        assert cli.main(["circ", "-i", str(fa), "--reads", str(r1), "--platform", plat, "--report", str(tmp_path / "r.tsv")]) == 0
    assert got[1] == ("map-ont", 0.95, 0.95) and got[0][0] != "map-ont"
    assert cli.build_parser().parse_args(["circ", "-i", "x"]).platform == "HIFI"


def test_circ_missing_input_is_clean_error(tmp_path, capsys):
    assert cli.main(["circ", "-i", str(tmp_path / "nope.fa")]) == 2
    assert "input not found" in capsys.readouterr().err


def _fake_hits(fasta, p, wd):
    return [GeneHit("COX1", "s1", 99, 1638, 1, 812.5, 0.98, "diamond"),
            GeneHit("rrnL", "s1", 2000, 3200, -1, 400.0, 0.9, "nhmmer")]


def test_genes_writes_1based_tsv(tmp_path, monkeypatch):
    from mtasm import genes
    fa = tmp_path / "in.fa"
    fa.write_text(">s1\n" + _rand(4000, 3) + "\n")
    (tmp_path / "db").mkdir()
    (tmp_path / "db" / "ann.dmnd").write_text("")
    monkeypatch.setenv("MTASM_DB", str(tmp_path / "db"))
    monkeypatch.setattr(cli.tools, "find", lambda name: "/fake/" + name)
    seen = {}

    def fake(fasta, p, wd):
        seen.update(gencode=p.gencode, taxon=p.taxon, threads=p.threads)
        return _fake_hits(fasta, p, wd)
    monkeypatch.setattr(genes, "locate_genes", fake)
    rc = cli.main(["genes", "-i", str(fa), "-o", str(tmp_path / "g.tsv"), "--taxon", "Annelida", "-t", "3"])
    assert rc == 0 and seen == {"gencode": 5, "taxon": "Annelida", "threads": 3}
    rows = _read_tsv(tmp_path / "g.tsv")
    assert [(r["gene"], r["start"], r["end"], r["strand"]) for r in rows] == [("COX1", "100", "1638", "+"),
                                                                             ("rrnL", "2001", "3200", "-")]
    assert rows[0]["seq"] == "s1" and rows[0]["source"] == "diamond"


def test_genes_missing_db_is_clean_error(tmp_path, monkeypatch, capsys):
    from mtasm import genes
    fa = tmp_path / "in.fa"
    fa.write_text(">s1\nACGT\n")
    monkeypatch.setenv("MTASM_DB", str(tmp_path / "no_db"))
    monkeypatch.setattr(genes, "locate_genes", lambda *a: pytest.fail("must not run without a DB"))
    assert cli.main(["genes", "-i", str(fa)]) == 2
    err = capsys.readouterr().err
    assert "diamond DB not found" in err and "MTASM_DB" in err and "Traceback" not in err


def test_genes_tool_error_is_clean(tmp_path, monkeypatch, capsys):
    from mtasm import genes
    fa = tmp_path / "in.fa"
    fa.write_text(">s1\nACGT\n")
    (tmp_path / "db").mkdir()
    (tmp_path / "db" / "ann.dmnd").write_text("")
    monkeypatch.setenv("MTASM_DB", str(tmp_path / "db"))
    monkeypatch.setattr(cli.tools, "find", lambda name: "/fake/" + name)

    def boom(*a):
        raise cli.tools.ToolError("diamond failed (exit 1)")
    monkeypatch.setattr(genes, "locate_genes", boom)
    assert cli.main(["genes", "-i", str(fa)]) == 2
    assert "diamond failed" in capsys.readouterr().err
