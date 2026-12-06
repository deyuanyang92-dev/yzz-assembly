"""S9: export (annot fast / mitom fallback, mtgenes in MitoFinder layout, status.json, mtasm export). DESIGN 8, 11 S9."""
import json
import os
import shutil
from pathlib import Path
import pytest
from Bio import SeqIO
from mtasm.cli import main
from mtasm.config import Params, ExportParams
from mtasm.export import annot as an, mitofinder as mf, status as stt, writer
from mtasm.io.fastx import read_fastx

REAL = Path(__file__).resolve().parents[2] / "runs" / "s9" / "ERR8575393.s11" / "out"
real = pytest.mark.skipif(not (REAL / "work" / "core" / "result.json").exists(), reason="runs/s9 result missing")
P = Params(taxon="Annelida", threads=2)


def mitofinder_extract(gb, name):
    """Literal port of mitofinder's gene extraction (python2 source L1360-1450, no --merge): returns [(header, nt, aa)]."""
    recs = []
    rec = SeqIO.read(str(gb), "genbank")
    dgen, out = {}, []

    def fname(f):
        if "gene" in f.qualifiers:
            n = f.qualifiers["gene"][0]
        else:
            n = f.qualifiers["product"][0]
        return "".join(n.split()).split("_")[0]
    for f in rec.features:
        if f.type.lower() == "cds" or f.type == "rRNA":
            n = fname(f)
            dgen[n] = dgen.get(n, 0) + 1
    for f in rec.features:
        if f.type.lower() == "cds" or f.type == "rRNA":
            n = fname(f)
            out.append((f"{name}@{n}", str(f.extract(rec).seq), (f.qualifiers.get("translation") or [""])[0]))
    return out


@pytest.fixture(scope="module")
def circle_fa(tmp_path_factory):
    d = tmp_path_factory.mktemp("s9")
    r = next(iter(read_fastx(str(REAL / "mt_circles" / "ERR8575393_mt_circle_1.fasta"))))
    from mtasm.io.fastx import write_fasta
    write_fasta(d / "ERR8575393_mt_circle_1.fasta", [("ERR8575393_mt_circle_1", r.seq)])
    return d / "ERR8575393_mt_circle_1.fasta", r.seq


@real
def test_fast_annotate_real(circle_fa):
    fa, seq = circle_fa
    a = an.annotate(fa, "fast", outdir=fa.parent / "o", p=P)
    gb, gff, genes = a
    assert a.mode == "fast" and a.requested == "fast" and not a.note
    rec = SeqIO.read(str(gb), "genbank")                    # Bio.SeqIO reads it back
    assert str(rec.seq) == seq and len(genes) == 15
    assert {g["gene"] for g in genes} == set(P.pcg_names) | set(P.rrna_names)
    assert all(g["partial"] == "no" for g in genes)                  # circular record: nothing is partial
    cox1 = [g for g in genes if g["gene"] == "COX1"][0]
    assert cox1["start"] == 1 and cox1["aa"].startswith("M") and len(cox1["nt"]) % 3 == 0
    assert gff.read_text().startswith("##gff-version 3") and "\tCDS\t" in gff.read_text()


@real
def test_mitom_missing_falls_back(circle_fa, monkeypatch):
    fa, _ = circle_fa
    monkeypatch.setenv("MTASM_MITOM", "/bin/false")
    a = an.annotate(fa, "mitom", outdir=fa.parent / "o2", p=P)
    assert a.requested == "mitom" and a.mode == "fast" and "fell back to fast" in a.note and len(a[2]) == 15
    assert a.info()["used"] == "fast"


def test_clade_map():
    xp = ExportParams()
    assert an.clade_for("Annelida", xp) == "Annelida-segmented-worms"
    assert an.clade_for("cellular organisms; Mollusca", xp) == "Mollusca"
    assert an.clade_for(None, xp) is None and an.clade_for("Kinorhyncha", xp) is None          # P0-7: not given -> mitom auto


def _unit(name, kind, genes, depth=10.0, reason="", seq="ACGT" * 50):
    a = an.AnnotResult(Path("/dev/null"), Path("/dev/null"), genes, "fast", "fast")
    return {"name": name, "seq": seq, "annot": a, "depth": depth, "reason": reason, "circular": kind == "circle", "kind": kind,
            "orig_id": "c0", "gc_text": "pcg1/13,rrna0/2"}


def _g(gene, partial="no", nt="ATGAAATAA", qcov=None, contig="x", aa="MK"):
    return {"gene": gene, "type": "CDS", "contig": contig, "start": 1, "end": len(nt), "strand": "+", "partial": partial,
            "nt": nt, "aa": aa, "qcov": qcov}


def test_select_genes_rules():
    u1 = _unit("u1", "contig", [_g("COX1", "no", "ATG" * 5, 0.9), _g("ND1", "3prime"), _g("ND2", "5prime")], depth=5)
    u2 = _unit("u2", "contig", [_g("COX1", "no", "ATG" * 4, 0.95), _g("ND1", "5prime"), _g("ND3")], depth=9)
    w, allc = mf.select_genes([u1, u2])
    lab = {c["label"]: c for c in w}
    assert lab["COX1"]["unit"] == "u2"                                   # higher qcov among complete copies
    assert "ND1_part1" in lab and "ND1_part2" in lab and "ND1" not in lab   # only partial copies: kept apart, never joined
    assert lab["ND2"]["partial"] == "5prime" and "ND3" in lab
    assert [c["decision"] for c in allc if c["gene"] == "COX1"].count("dropped_redundant") == 1


def test_write_mtgenes_layout(tmp_path):
    xp = ExportParams()
    gb = tmp_path / "x.gb"
    gb.write_text("x")
    gf = tmp_path / "x.gff"
    gf.write_text("x")
    def u(name, kind, genes, reason):
        a = an.AnnotResult(gb, gf, genes, "fast", "fast")
        x = _unit(name, kind, genes, reason=reason)
        x["annot"] = a
        return x
    units = [u("pre_mtDNA_contig_1", "contig", [_g("COX1", "5prime")], "broken"),
             u("pre_mtDNA_contig_2", "contig", [_g("COX2")], "circ_unverified"),
             u("pre_mt_linear", "linear", [_g("ND1")], "linear_molecule")]
    info = mf.write_mtgenes(tmp_path, "pre", units, P, xp)
    mg = tmp_path / "mtgenes"
    for n in ("pre_mtDNA_contig_1", "pre_mtDNA_contig_2"):
        for e in (".fasta", ".gb", ".gff"):
            assert (mg / (n + e)).exists()
    assert (mg / "linear" / "pre_mt_linear.fasta").exists() and not (mg / "pre_mtDNA_contig.fasta").exists()
    assert (mg / "pre_mtDNA_contig_1.fasta").read_text().startswith(">pre_mtDNA_contig_1 reason=broken")
    nt = (mg / "pre_final_genes_NT.fasta").read_text().split()
    assert nt[0::2] == [">pre@COX1", ">pre@COX2", ">pre@ND1"]
    assert "partial=5prime" in (mg / "genes" / "COX1.fasta").read_text().split("\n")[0]
    inf = (mg / "pre.infos").read_text()
    assert inf.count("Initial contig name") == 3 and "Not found (broken)" in inf and "Circularization: Not found (linear_molecule)" in inf
    assert info["genes"] == ["COX1", "COX2", "ND1"]


def test_status_exit_codes_and_keys():
    xp = ExportParams()
    for s in ("complete", "complete_with_partial", "partial", "foreign_only", "numt_only", "not_found", "resource_limit"):
        assert stt.exit_code(s, xp) == 0
    assert stt.exit_code("error", xp) == 3
    res = {"status": "not_found", "kind": "none", "reasons": ["no_hit"], "replicons": [], "n_unresolved": 0}
    st = stt.build({"stages": {}, "param_hash": "h"}, res, [], {}, xp)
    for k in stt.REQUIRED_KEYS + ("exit_code", "replicons", "annotation", "fallbacks", "outputs"):
        assert k in st
    assert st["exit_code"] == 0 and "warnings" not in st


def _copy_run(tmp_path):
    d = tmp_path / "run"
    shutil.copytree(REAL, d)
    return d


@real
def test_export_old_status_gets_provenance(tmp_path):
    """P0-8: a status.json from before provenance (no mtasm_version / code_hash) still exports; export versions are recorded."""
    d = _copy_run(tmp_path)
    sj = d / "status.json"
    st = json.loads(sj.read_text())
    for k in ("mtasm_version", "code_hash", "code_hashes", "db"):
        st.pop(k, None)
    sj.write_text(json.dumps(st))
    assert main(["export", str(d), "--annotate", "fast"]) == 0
    new = json.loads(sj.read_text())
    assert new["export_mtasm_version"] and new["export_code_hash"]


@real
def test_export_cli_real_fast(tmp_path):
    d = _copy_run(tmp_path)
    for old in ("mtgenes", "mt_circles"):
        shutil.rmtree(d / old, ignore_errors=True)
    assert main(["export", str(d), "--annotate", "fast"]) == 0
    mg = d / "mtgenes"
    nt = (mg / "ERR8575393_final_genes_NT.fasta").read_text().split("\n")
    assert all(h.startswith(">ERR8575393@") for h in nt[0::2] if h)
    assert len(list((mg / "genes").glob("*.fasta"))) == 15
    gb = d / "mt_circles" / "ERR8575393_mt_circle_1.gb"
    rec = SeqIO.read(str(gb), "genbank")                                  # Bio.SeqIO round trip
    assert len(rec.seq) == 15571 and (d / "mt_circles" / "ERR8575393_mt_circle_1.tbl").exists()
    # MitoFinder extract rule on our .gb == our NT / AA FASTA
    exp = mitofinder_extract(gb, "ERR8575393")
    seqs = [x for x in nt if x]
    got = list(zip(seqs[0::2], seqs[1::2]))
    assert dict((h[1:], s) for h, s in got) == dict((h, n) for h, n, _ in exp) and len(got) == len(exp) == 15   # file order is COX1.. rrnS, gb order is positional
    aa = [x for x in (mg / "ERR8575393_final_genes_AA.fasta").read_text().split("\n") if x]
    assert dict(zip(aa[0::2], aa[1::2])) == {">" + h: a for h, _, a in exp if a}
    st = json.loads((d / "status.json").read_text())
    assert st["status"] == "complete" and st["exit_code"] == 0 and st["annotation"][0]["used"] == "fast"
    for k in stt.REQUIRED_KEYS:
        assert k in st
    assert "reasons" in st and st["replicons"][0]["E1"] and (d / "summary.txt").exists()


@real
def test_export_partial_and_circle_together(tmp_path, circle_fa):
    """complete_with_partial: circle genes in mt_circles, mtgenes built from the partial contig only; cut gene is partial."""
    fa, seq = circle_fa
    a = an.annotate(fa, "fast", outdir=tmp_path / "pre", p=P)
    nd5 = [g for g in a[2] if g["gene"] == "ND5"][0]
    cut = (nd5["start"] + nd5["end"]) // 2
    base = json.loads((REAL / "work" / "core" / "result.json").read_text())
    c = base["replicons"][0]
    part = dict(c, id="p0", verdict="partial", reason="broken", seq=seq[:cut], length=cut, circular="no")
    res = dict(base, status="complete_with_partial", kind="circles+genes", replicons=[c, part])
    out = tmp_path / "o"
    out.mkdir()
    st = writer.export_run(out, "pp", P, res, {"stages": {}, "param_hash": "h"}, None, "fast")
    assert st["n_circles"] == 1 and st["n_partial"] == 1
    assert (out / "mtgenes" / "pp_mtDNA_contig.gb").exists() and (out / "mt_circles" / "pp_mt_circle_1.gb").exists()
    gs = (out / "mtgenes" / "gene_sources.tsv").read_text().split("\n")
    nd5r = [l.split("\t") for l in gs if l.startswith("ND5")]
    assert nd5r and nd5r[0][6] in ("3prime", "both")
    pre = SeqIO.read(str(out / "mtgenes" / "pp_mtDNA_contig.gb"), "genbank")
    assert len(pre.seq) == cut and str(out) and "topology" in pre.annotations
    assert pre.annotations["topology"] == "linear"


@real
@pytest.mark.slow
def test_mitom_real(circle_fa):
    """The real Mitom engine on a real circle (about 35 s): gb readable, 15 genes, extract rule == NT, no fallback."""
    if an.tools.find("mitom") is None:
        pytest.skip("mitom missing")
    fa, seq = circle_fa
    a = an.annotate(fa, "mitom", outdir=fa.parent / "om", p=P)
    assert a.mode == "mitom" and not a.seq_changed, a.note
    rec = SeqIO.read(str(a[0]), "genbank")
    assert str(rec.seq).upper() == seq.upper()
    names = {g["gene"] for g in a[2]}
    assert names == set(P.pcg_names) | set(P.rrna_names)
    exp = mitofinder_extract(a[0], "x")
    assert [(n.split("@")[1], s) for n, s, _ in exp] == [(g["gene"], g["nt"]) for g in a[2]]
