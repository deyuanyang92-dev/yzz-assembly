import os
import gzip, subprocess
from pathlib import Path
import pytest
from mtasm.io import fastx, paf, gfa

B = Path(os.environ.get("MTASM_BENCH", "hifimt_bench"))
GFAS = {
 "hifiasm_8575393_pctg": "runs/hifiasm_mitom/ERR8575393/mtmini_0/work/asm.bp.p_ctg.gfa",
 "hifiasm_8575393_putg": "runs/hifiasm_mitom/ERR8575393/mtmini_0/work/asm.bp.p_utg.gfa",
 "hifiasm_12760787_pctg": "runs/hifiasm_mitom/ERR12760787/0.5_23/work/asm.bp.p_ctg.gfa",
 "hifiasm_12760787_putg": "runs/hifiasm_mitom/ERR12760787/0.5_23/work/asm.bp.p_utg.gfa",
 "syncasm_12319376": "dev/proto3/ERR12319376.0.25.s11/sa.utg.final.gfa",
 "oatk_8575393": "runs/oatk/ERR8575393/0.25_11/work/oatk.utg.final.gfa",
 "flye_13725949": "runs/himt/ERR13725949/0.5_23/work/himt/flye_output/assembly_graph.gfa",
 "pmat_13725949": "runs/pmat2/ERR13725949/0.5_23/work/pmat/gfa_result/PMAT_mt_raw.gfa",
 "mitohifi_14835533": "runs/mitohifi/ERR14835533/0.5_23/work/gbk.HiFiMapped.bam.filtered.assembled.p_utg.gfa",
}

def test_revcomp_and_nstats():
    assert fastx.revcomp("AACGT") == "ACGTT"
    assert fastx.revcomp(fastx.revcomp("ACGTNRY")) == "ACGTNRY"
    s = fastx.n_stats("ACNNNGTN")
    assert s == {"length": 8, "n": 4, "max_n_run": 3}

def test_fasta_fastq_roundtrip(tmp_path):
    fa = tmp_path / "a.fa"
    fastx.write_fasta(fa, [("r1 desc here", "ACGT" * 50), ("r2", "GGG")], width=60)
    recs = list(fastx.read_fastx(fa))
    assert [r.name for r in recs] == ["r1", "r2"] and recs[0].desc == "desc here"
    assert recs[0].seq == "ACGT" * 50 and recs[0].qual is None
    fq = tmp_path / "a.fq.gz"
    with gzip.open(fq, "wt") as f:
        f.write("@q1 x\nACGT\n+\nIIII\n@q2\nGG\n+\nII\n")
    r = list(fastx.read_fastx(fq))
    assert [x.seq for x in r] == ["ACGT", "GG"] and r[0].qual == "IIII"
    bad = tmp_path / "b.fq"; bad.write_text("@q\nACGT\n+\nII\n")
    with pytest.raises(ValueError):
        list(fastx.read_fastx(bad))

def test_empty_and_wrong_format(tmp_path):
    e = tmp_path / "e.fa"; e.write_text("")
    assert list(fastx.read_fastx(e)) == []
    x = tmp_path / "x"; x.write_text("hello\n")
    with pytest.raises(ValueError):
        list(fastx.read_fastx(x))

def test_paf_and_cs(tmp_path):
    line = "q1\t100\t5\t95\t+\tt1\t1000\t10\t100\t88\t90\t60\tNM:i:2\tcs:Z:=ACG:10*ag+tt-c:20\tde:f:0.02"
    p = paf.parse_line(line)
    assert p.qname == "q1" and p.tags["NM"] == 2 and abs(p.tags["de"] - 0.02) < 1e-9
    assert abs(p.identity - 88 / 90) < 1e-9 and abs(p.qcov - 0.9) < 1e-9
    ops = list(paf.parse_cs(p.tags["cs"]))
    assert ops == [("=", "ACG"), (":", 10), ("*", ("A", "G")), ("+", "TT"), ("-", "C"), (":", 20)]
    f = tmp_path / "a.paf"; f.write_text(line + "\n\n" + line + "\n")
    assert len(list(paf.read_paf(f))) == 2
    with pytest.raises(ValueError):
        paf.parse_line("a\tb")

def test_gfa_synthetic(tmp_path):
    g = tmp_path / "a.gfa"
    g.write_text("S\tutg1c\tACGTACGT\tLN:i:8\trd:i:30\nS\ts2\tAAAA\tKC:i:40\nS\ts3\t*\tLN:i:5\n"
                 "L\ts2\t+\ts2\t+\t2M\nL\tutg1c\t+\ts2\t-\t0M\n")
    with pytest.raises(ValueError):
        gfa.parse_gfa(g)          # '*' without fasta
    G = gfa.parse_gfa(g, fasta={"s3": "CCCCC"})
    assert len(G.nodes) == 3 and len(G.edges) == 2
    assert G.nodes["utg1c"].circ_flag and G.nodes["s2"].circ_flag and not G.nodes["s3"].circ_flag
    assert G.nodes["utg1c"].depth == 30 and G.nodes["utg1c"].depth_src == "rd"
    assert G.nodes["s2"].depth == 10 and G.nodes["s2"].depth_src == "KC"
    assert G.nodes["s3"].depth_src == "none"
    assert G.edges[0].overlap == 2 and G.edges[1].vs == 0

def test_gfa_hifiasm_names_and_rd0(tmp_path):
    g = tmp_path / "h.gfa"
    g.write_text("S\tptg000001c\tACGT\trd:i:0\nS\tatg000002c\tAC\trd:i:5\nS\thtg000003c\tAC\nS\tutg000004c\tAC\n"
                 "S\tptg000005l\tAC\nS\tctg000006c\tAC\n")
    G = gfa.parse_gfa(g)
    assert all(G.nodes[n].circ_flag for n in ("ptg000001c", "atg000002c", "htg000003c", "utg000004c", "ctg000006c"))
    assert not G.nodes["ptg000005l"].circ_flag
    n = G.nodes["ptg000001c"]
    assert n.depth_src == "rd0" and n.depth == 1.0          # rd:i:0 = no depth, never 0 (no div by zero in function B)
    assert G.nodes["atg000002c"].depth == 5 and G.nodes["atg000002c"].depth_src == "rd"

@pytest.mark.parametrize("name", sorted(GFAS))
def test_real_gfa_counts(name):
    path = B / GFAS[name]
    if not path.exists():
        pytest.skip("real GFA missing")
    ns = int(subprocess.run(["grep", "-c", "^S", str(path)], capture_output=True, text=True).stdout)
    nl = subprocess.run(["grep", "-c", "^L", str(path)], capture_output=True, text=True).stdout
    nl = int(nl or 0)
    try:
        G = gfa.parse_gfa(path)
    except ValueError:
        # '*' segments: look for sibling fasta is out of scope for S1; fail loudly
        raise
    assert len(G.nodes) == ns and len(G.edges) == nl
    assert all(n.length > 0 for n in G.nodes.values())

def test_real_gfa_depth_tags():
    for name, rel in GFAS.items():
        path = B / rel
        if not path.exists():
            continue
        G = gfa.parse_gfa(path)
        nodes = list(G.nodes.values())
        assert nodes, name
        if name == "pmat_13725949":      # PMAT gfa carries no depth tag? recorded, not asserted
            continue
        assert all(n.depth_src != "none" for n in nodes), (name, nodes[0].depth_src)
