"""P0-7: annotation boundary. Coordinates / GFF3 / tbl / internal stops / origin-crossing genes of the fast path and the
gb -> genes table. No external tool: synthetic records and synthetic GeneHit lists only (DESIGN_boundary_genes_vs_mitom_opus.md 2.2)."""
import random
import re
from pathlib import Path
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation, AfterPosition
from Bio.SeqRecord import SeqRecord
from mtasm.config import Params, ExportParams
from mtasm.export import annot as an, mitofinder as mf, status as stt
from mtasm.model import GeneHit

P, XP = Params(), ExportParams()
L = 1000
COX = "ATG" + "GCT" * 98 + "TAA"                      # 300 nt, one clean ORF


def _seq(seed=1):
    rnd = random.Random(seed)
    return "".join(rnd.choice("ACGT") for _ in range(L))


def _gb(tmp_path, feats, topology="circular", seq=None, name="rec"):
    rec = SeqRecord(Seq(seq or _seq()), id=name, name=name, description="t",
                    annotations={"molecule_type": "DNA", "topology": topology})
    rec.features = feats
    p = tmp_path / f"{name}.gb"
    SeqIO.write(rec, str(p), "genbank")
    return p


def _cds(loc, gene="COX1", ftype="CDS", **q):
    return SeqFeature(loc, type=ftype, qualifiers={"gene": [gene], "product": [gene], **q})


def _fl(a, b, s=1):
    return FeatureLocation(a, b, strand=s)


# ---------------------------------------------------------------- a: gb -> genes
def test_genes_wrap_plus(tmp_path):
    gb = _gb(tmp_path, [_cds(CompoundLocation([_fl(900, 1000), _fl(0, 200)]))])
    g = an.genes_from_gb(gb)[0]
    assert (g["start"], g["end"], g["strand"], g["parts"]) == (901, 200, "+", "join(901..1000,1..200)")
    assert len(g["nt"]) == 300


def test_genes_wrap_minus(tmp_path):
    gb = _gb(tmp_path, [_cds(CompoundLocation([_fl(0, 200, -1), _fl(900, 1000, -1)]))])
    g = an.genes_from_gb(gb)[0]
    assert (g["start"], g["end"], g["strand"], g["parts"]) == (901, 200, "-", "complement(join(901..1000,1..200))")
    assert len(g["nt"]) == 300


def test_genes_join_without_wrap(tmp_path):
    gb = _gb(tmp_path, [_cds(CompoundLocation([_fl(0, 100), _fl(199, 300)]), gene="ND2"),
                        _cds(CompoundLocation([_fl(699, 800, -1), _fl(499, 600, -1)]), gene="ND1")])
    a, b = an.genes_from_gb(gb)
    assert (a["start"], a["end"], a["parts"]) == (1, 300, "join(1..100,200..300)")
    assert (b["start"], b["end"], b["parts"]) == (500, 800, "complement(join(500..600,700..800))")


# ---------------------------------------------------------------- b: GFF3
def _gff_rows(path):
    return [l.split("\t") for l in Path(path).read_text().splitlines() if l and not l.startswith("#")]


def test_gff3_wrap_phase_parent(tmp_path):
    gb = _gb(tmp_path, [_cds(CompoundLocation([_fl(900, 1000), _fl(0, 200)]), codon_start=["1"]),
                        _cds(_fl(300, 600), gene="ND1", codon_start=["2"]),
                        _cds(CompoundLocation([_fl(800, 1000), _fl(0, 50)]), gene="rrnL", ftype="rRNA")])
    rows = _gff_rows(an.write_gff(gb, tmp_path / "x.gff"))
    region = [r for r in rows if r[2] == "region"]
    assert region and "Is_circular=true" in region[0][8]
    genes = {re.search(r"Name=(\w+)", r[8]).group(1): r for r in rows if r[2] == "gene"}
    assert (genes["COX1"][3], genes["COX1"][4]) == ("901", "1200")                    # crosses the origin: end = L + x
    assert (genes["rrnL"][3], genes["rrnL"][4]) == ("801", "1050")
    cds = [r for r in rows if r[2] == "CDS"]
    cox = [r for r in cds if "Name=COX1" in r[8]]
    assert len(cox) == 2 and len({re.search(r"ID=([^;]+)", r[8]).group(1) for r in cox}) == 1      # one ID for both parts
    assert [r[7] for r in cox] == ["0", "2"]                                                  # 100 nt first: next phase 2
    nd1 = [r for r in cds if "Name=ND1" in r[8]][0]
    assert nd1[7] == "1"                                                                      # codon_start=2
    pid = re.search(r"Parent=([^;]+)", nd1[8]).group(1)
    assert any(r[2] == "gene" and f"ID={pid};" in r[8] + ";" for r in rows)
    rr = [r for r in rows if r[2] == "rRNA"]
    assert sorted((int(r[3]), int(r[4])) for r in rr) == [(801, 1000), (1001, 1050)]         # post-origin piece written as +L, inside its parent


def test_gff3_linear_has_no_region_row(tmp_path):
    gb = _gb(tmp_path, [_cds(_fl(10, 400))], topology="linear")
    assert not [r for r in _gff_rows(an.write_gff(gb, tmp_path / "y.gff")) if r[2] == "region"]


# ---------------------------------------------------------------- c: tbl
def test_tbl_join_qualifiers_partial(tmp_path):
    gb = _gb(tmp_path, [
        _cds(CompoundLocation([_fl(0, 100), _fl(199, 300)]), gene="ND2", transl_except=["(pos:1..3,aa:Met)"], note=["a note"]),
        _cds(FeatureLocation(300, AfterPosition(600), strand=-1), gene="ND5"),
        _cds(CompoundLocation([_fl(699, 800, -1), _fl(499, 600, -1)]), gene="ND1")], topology="linear")
    txt = an.write_tbl(gb, tmp_path / "t.tbl").read_text()
    lines = txt.splitlines()
    i = lines.index("1\t100\tCDS")
    assert lines[i + 1] == "200\t300"                                                            # second part: two columns only
    assert "\t\t\ttransl_except\t(pos:1..3,aa:Met)" in txt and "\t\t\tnote\ta note" in txt
    assert "<600\t301\tCDS" in txt                                                            # minus strand, 5' incomplete
    assert "800\t700\tCDS" in lines and "600\t500" in lines                                   # minus join: high -> low per part
    assert not any("/translation" in l or "\ttranslation\t" in l for l in lines)
    assert not lines[0].startswith("#")


def test_tbl_fast_header(tmp_path):
    gb = _gb(tmp_path, [_cds(_fl(10, 400))], topology="linear")
    assert an.write_tbl(gb, tmp_path / "f.tbl", fast=True).read_text().startswith("# [mtasm fast annotation")


# ---------------------------------------------------------------- d: internal stops
def _hit(gene, s, e, st=1, q=0.9):
    return GeneHit(gene, "n", s, e, st, 100.0, q, "diamond")


def test_internal_stop_not_x(tmp_path):
    seq = "C" * 6 + "ATG" + "AAA" + "TAA" + "AAA" + "GGG" + "TAA" + "C" * 40
    gb = tmp_path / "s.gb"
    meta = an._build_gb("s", seq, [_hit("COX1", 6, 24)], "linear", P, XP, gb)
    txt = gb.read_text()
    g = an.genes_from_gb(gb, meta)[0]
    assert "internal_stop" in g["flags"] and g["aa"] == ""
    f = [f for f in SeqIO.read(str(gb), "genbank").features if f.type == "CDS"][0]
    assert "translation" not in f.qualifiers and any("internal stop codon" in n for n in f.qualifiers["note"])


def test_internal_stop_excluded_from_aa_fasta(tmp_path):
    seq = "C" * 6 + "ATG" + "AAA" + "TAA" + "AAA" + "GGG" + "TAA" + "C" * 40
    gb = tmp_path / "s.gb"
    meta = an._build_gb("s", seq, [_hit("COX1", 6, 24)], "linear", P, XP, gb)
    genes = an.genes_from_gb(gb, meta)
    gff = an.write_gff(gb, tmp_path / "s.gff")
    u = {"name": "u", "seq": seq, "annot": (gb, gff, genes), "depth": 10, "reason": "", "circular": False, "kind": "contig",
         "orig_id": "s", "gc_text": "-"}
    mf.write_mtgenes(tmp_path / "o", "pre", [u], P, XP)
    mg = tmp_path / "o" / "mtgenes"
    assert "COX1" in (mg / "pre_final_genes_NT.fasta").read_text()
    assert (mg / "pre_final_genes_AA.fasta").read_text() == ""
    hdr = (mg / "genes" / "COX1.fasta").read_text().splitlines()[0]
    assert "parts=" in hdr and "flags=internal_stop" in hdr
    rows = [l.split("\t") for l in (mg / "gene_sources.tsv").read_text().splitlines()]
    assert rows[0][-2:] == ["parts", "flags"] and rows[1][-1] == "internal_stop"
    assert rows[0][:9] == ["gene", "unit", "contig", "start", "end", "strand", "partial", "qcov", "decision"]


# ---------------------------------------------------------------- e: origin-crossing in fast mode
def _wrap_seq():
    return COX[100:] + "C" * 700 + COX[:100]                  # gene = 900..1000 + 0..200 (+ strand)


def test_origin_merge_circular_plus(tmp_path):
    gb = tmp_path / "w.gb"
    seq = _wrap_seq()
    assert len(seq) == L
    meta = an._build_gb("w", seq, [_hit("COX1", 900, 1000), _hit("COX1", 0, 200)], "circular", P, XP, gb)
    gs = an.genes_from_gb(gb, meta)
    assert len(gs) == 1
    g = gs[0]
    assert (g["start"], g["end"], g["parts"], g["partial"]) == (901, 200, "join(901..1000,1..200)", "no")
    assert g["nt"] == COX and g["aa"] == "M" + "A" * 98 and g["flags"] == []


def test_origin_merge_bridges_gap(tmp_path):
    """Hits that stop short of the record ends: the join covers the bases around the origin (no frame shift) and GFF3 children stay in the parent."""
    gb = tmp_path / "b.gb"
    meta = an._build_gb("b", _wrap_seq(), [_hit("COX1", 905, 995), _hit("COX1", 3, 200)], "circular", P, XP, gb)
    g = an.genes_from_gb(gb, meta)[0]
    assert g["parts"].startswith("join(906..1000,1..") and len(g["nt"]) % 3 == 0
    rows = _gff_rows(an.write_gff(gb, tmp_path / "b.gff"))
    par = [r for r in rows if r[2] == "gene"][0]
    for r in (r for r in rows if r[2] == "CDS"):
        assert int(par[3]) <= int(r[3]) <= int(r[4]) <= int(par[4])


def test_origin_merge_circular_minus(tmp_path):
    gb = tmp_path / "m.gb"
    seq = str(Seq(_wrap_seq()).reverse_complement())
    meta = an._build_gb("m", seq, [_hit("COX1", 0, 100, -1), _hit("COX1", 800, 1000, -1)], "circular", P, XP, gb)
    gs = an.genes_from_gb(gb, meta)
    assert len(gs) == 1 and gs[0]["strand"] == "-"
    assert (gs[0]["start"], gs[0]["end"]) == (801, 100) and gs[0]["nt"] == COX


def test_origin_not_merged_when_linear(tmp_path):
    gb = tmp_path / "l.gb"
    meta = an._build_gb("l", _wrap_seq(), [_hit("COX1", 900, 1000), _hit("COX1", 0, 200)], "linear", P, XP, gb)
    assert len(an.genes_from_gb(gb, meta)) == 2


def test_origin_frame_conflict_flag(tmp_path):
    bad = COX[:150] + "TAA" + COX[153:]                       # in-frame stop inside the ORF
    seq = bad[100:] + "C" * 700 + bad[:100]
    gb = tmp_path / "c.gb"
    meta = an._build_gb("c", seq, [_hit("COX1", 900, 1000), _hit("COX1", 0, 200)], "circular", P, XP, gb)
    g = an.genes_from_gb(gb, meta)[0]
    assert "frame_conflict_at_origin" in g["flags"] and "internal_stop" in g["flags"]


# ---------------------------------------------------------------- f: two copies of one gene keep their own qcov
def test_two_copies_keep_own_qcov(tmp_path):
    gb = tmp_path / "q.gb"
    seq = "C" * 20 + COX + "C" * 100 + COX + "C" * 20
    meta = an._build_gb("q", seq, [_hit("COX1", 20, 320, q=0.95), _hit("COX1", 420, 720, q=0.5)], "linear", P, XP, gb)
    gs = an.genes_from_gb(gb, meta)
    assert [g["qcov"] for g in gs] == [0.95, 0.5]


# ---------------------------------------------------------------- engine selection
def test_clade_only_when_given():
    assert an.clade_for(None, XP) is None and an.clade_for("Kinorhyncha", XP) is None
    assert an.clade_for("Annelida", XP) == "Annelida-segmented-worms"


def test_auto_without_mitom_uses_fast_and_warns(tmp_path, monkeypatch, capsys):
    from mtasm.io.fastx import write_fasta
    seq = _wrap_seq()
    fa = tmp_path / "u.fasta"
    write_fasta(fa, [("u", seq)])
    monkeypatch.setattr(an.tools, "find", lambda n: None)
    monkeypatch.setattr(an, "_fast", lambda fasta, outdir, p, xp, topo: (
        (lambda gb: (gb, an._build_gb("u", seq, [_hit("COX1", 900, 1000), _hit("COX1", 0, 200)], topo, p, xp, gb)))(outdir / "u.gb")))
    a = an.annotate(fa, "auto", outdir=tmp_path / "o", p=P)
    assert (a.requested, a.mode) == ("auto", "fast") and "mitom not found" in a.note
    assert "INFO" in capsys.readouterr().err
    assert a.tbl.read_text().startswith("# [mtasm fast annotation")
    st = stt.build({"stages": {}}, {"status": "complete", "kind": "circles", "reasons": [], "replicons": []},
                   [{"name": "u", **a.info(), "wall": 0.1}], {}, XP)
    assert any(w.startswith("annotation_degraded: u") for w in st["warnings"]) and st["fallbacks"] == []


def test_explicit_mitom_missing_is_an_error(monkeypatch):
    from mtasm import pipeline
    monkeypatch.setattr(pipeline.tools, "find", lambda n: None)
    assert "mitom not found" in pipeline.mitom_required("mitom")
    assert pipeline.mitom_required("auto") is None and pipeline.mitom_required("fast") is None
