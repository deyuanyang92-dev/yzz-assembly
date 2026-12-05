"""Step 4 function B (mtasm contigs) and --assembler flye wiring on synthetic GFA / FASTA (no diamond, no bench)."""
from __future__ import annotations
import json
import random
import pytest
from mtasm import pipeline
from mtasm.cli import main
from mtasm.config import Params
from mtasm.contigs import load
from mtasm.core import canon, genes, paths
from mtasm.core.model import GeneHit
from mtasm.io.fastx import read_fastx

MARK = "ATGCGTACCGGTTAGCATCGATCGGCTAAGCTTGCA"          # a record containing this "carries cox1"


def _rs(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _fake_hits(fasta):
    out = []
    for r in read_fastx(str(fasta)):
        i = r.seq.upper().find(MARK)
        if i >= 0:
            out.append(GeneHit("cox1", r.name.split()[0], i, min(len(r.seq), i + 1500), 1, 500.0, 1.0, "diamond"))
    return out


@pytest.fixture
def fake_genes(monkeypatch):
    monkeypatch.setattr(genes, "locate_pcg", lambda fa, p, wd=None: _fake_hits(fa))
    monkeypatch.setattr(genes, "locate_rrna", lambda fa, p, wd=None, phylum=None: [])
    monkeypatch.setattr(paths, "locate_genes", lambda fa, p, wd=None: _fake_hits(fa))
    monkeypatch.setattr(canon, "_locate_default", lambda p, wd: (lambda seq: []))


def _gfa(path, segs, links):
    L = ["H\tVN:Z:1.0"] + [f"S\t{n}\t{s}\tdp:f:{d}" for n, s, d in segs]
    L += [f"L\t{a}\t{ao}\t{b}\t{bo}\t0M" for a, ao, b, bo in links]
    path.write_text("\n".join(L) + "\n")
    return path


def _st(out):
    return json.loads((out / "status.json").read_text())


def test_single_ring_gfa_no_reads(tmp_path, fake_genes):
    s = _rs(3000, 1) + MARK + _rs(12000, 2)
    gfa = _gfa(tmp_path / "ring.gfa", [("u1", s, 40)], [("u1", "+", "u1", "+")])
    out = tmp_path / "o"
    rc = main(["contigs", "-i", str(gfa), "-o", str(out), "--annotate", "fast"])
    st = _st(out)
    assert rc == 0, st.get("error")
    assert st["kind"] in ("circles", "circle") or st["status"].startswith("complete"), st
    assert st["evidence"]["circ_evidence"] == "graph_only" and st["evidence"]["input_type"] == "gfa"
    mg = (out / "graph" / "ring.mito.gfa").read_text()
    assert "\nP\t" in mg and "u1+" in mg
    assert len(next(iter(read_fastx(out / "ring_mt_circles.fasta"))).seq) == len(s)


def test_theta_no_reads_unresolved(tmp_path, fake_genes):
    y, r, x = _rs(5000, 6) + MARK, _rs(1000, 7), _rs(4000, 8) + MARK[::-1]
    gfa = _gfa(tmp_path / "theta.gfa", [("Y", y, 30), ("R", r, 60), ("X", x, 30)],
               [("Y", "+", "R", "+"), ("R", "+", "X", "+"), ("X", "+", "R", "+"), ("R", "+", "Y", "+")])
    out = tmp_path / "o"
    rc = main(["contigs", "-i", str(gfa), "-o", str(out), "--annotate", "fast"])
    st = _st(out)
    assert rc in (0, 1), st.get("error")
    cf = out / "theta_mt_circles.fasta"
    assert not cf.exists() or cf.stat().st_size == 0
    un = st["evidence"].get("unresolved", [])
    assert any(u.get("reason") == "repeat_conflict" for u in un)
    res = json.loads((out / "work" / "core" / "result.json").read_text())
    assert res["replicons"] and all(r["verdict"] != "circle" for r in res["replicons"])


def test_fasta_input(tmp_path, fake_genes):
    fa = tmp_path / "c.fasta"
    fa.write_text(">mt\n" + _rs(4000, 3) + MARK + _rs(9000, 4) + "\n>junk\n" + _rs(8000, 5) + "\n>tiny\nACGT\n")
    out = tmp_path / "o"
    rc = main(["contigs", "-i", str(fa), "-o", str(out), "--annotate", "fast"])
    st = _st(out)
    assert rc in (0, 1), st.get("error")
    assert st["evidence"]["input_type"] == "fasta"
    gi = st["evidence"]["graph_input"]
    assert gi["type"] == "fasta" and gi["screened"] == 2 and gi["with_genes"] == 1 and gi["short_ignored"] == 1
    res = json.loads((out / "work" / "core" / "result.json").read_text())
    assert res["graph"]["reason"] == "fasta_input" and len(res["replicons"]) >= 1


def test_no_mt_not_found(tmp_path, fake_genes):
    gfa = _gfa(tmp_path / "n.gfa", [("a", _rs(9000, 9), 10)], [])
    out = tmp_path / "o"
    rc = main(["contigs", "-i", str(gfa), "-o", str(out), "--annotate", "fast"])
    assert _st(out)["status"] != "error" and rc != 3


def test_gfa_without_sequence_exit2(tmp_path, capsys):
    gfa = tmp_path / "x.gfa"
    gfa.write_text("H\tVN:Z:1.0\nS\ta\t*\tLN:i:5000\n")
    rc = main(["contigs", "-i", str(gfa), "-o", str(tmp_path / "o")])
    assert rc == 2 and "without sequences" in capsys.readouterr().err


def test_numt_flag():
    p = Params()
    h = lambda s, e: GeneHit("cox1", "x", s, e, 1, 1.0, 1.0, "diamond")
    assert not load.numt_flag(50000, [h(20000, 21500)], p)                 # <= max_mt_len
    assert load.numt_flag(200000, [h(80000, 81500)], p)                    # long, sparse genes, both flanks
    assert not load.numt_flag(200000, [h(5000, 6500)], p)                  # left flank < numt_flank
    many = [h(10000 + i * 1000, 10000 + i * 1000 + 900) for i in range(70)]
    assert not load.numt_flag(100000, many, p)                            # gene-covered fraction >= numt_gene_frac


def test_flye_circular_edges(tmp_path):
    info = tmp_path / "assembly_info.txt"
    info.write_text("#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n"
                    "contig_1\t15000\t40\tY\tN\t1\t*\t3\n"
                    "contig_2\t16000\t40\tY\tN\t1\t*\t4,-5,6\n"
                    "contig_3\t9000\t10\tN\tN\t1\t*\t7\n"
                    "contig_4\t9000\t10\tY\tN\t1\t*\t8,*,9\n")
    c = load.flye_circular_edges(info)
    assert c["edge_3"] is True and "edge_7" not in c
    assert c["__paths__"] == [[("edge_4", "+"), ("edge_5", "-"), ("edge_6", "+")]]


def test_flye_missing_clear_error(tmp_path, capsys, monkeypatch):
    """Step 4 replaces Step 2b's 'not implemented' exit 2: flye is implemented; without a flye binary the run still stops with
    exit 2 before creating OUT, now with a hint where to get flye."""
    from mtasm.asm import flye as fl
    monkeypatch.setattr(fl, "available", lambda: False)
    x = tmp_path / "r.fq"
    x.write_text("@a\nACGT\n+\nIIII\n")
    rc = main(["reads", "-i", str(x), "-o", str(tmp_path / "o"), "--assembler", "flye"])
    assert rc == 2
    assert "flye not found" in capsys.readouterr().err
    assert not (tmp_path / "o").exists()


def test_flye_graph_core(tmp_path, fake_genes):
    """--assembler flye core: a flye-style GFA (edge_N, circular hint from assembly_info) -> _core_graph -> circle, utg.gfa copied."""
    from mtasm.io.gfa import parse_gfa
    s = _rs(2000, 11) + MARK + _rs(13000, 12)
    d = tmp_path / "flye"
    d.mkdir()
    gfa = _gfa(d / "assembly_graph.gfa", [("edge_1", s, 50)], [("edge_1", "+", "edge_1", "+")])
    g = parse_gfa(gfa, circular={"edge_1": True})
    run = pipeline.Run(tmp_path / "o", Params(), False, "F")
    cj = run.work / "core" / "result.json"
    pipeline._core_graph(run, g, None, None, cj, utg_src=gfa)
    res = json.loads(cj.read_text())
    assert [r["verdict"] for r in res["replicons"]] == ["circle"]
    assert set(res["graph"]["files"]) >= {"utg.gfa", "mito.gfa", "mito.paths.tsv"}
