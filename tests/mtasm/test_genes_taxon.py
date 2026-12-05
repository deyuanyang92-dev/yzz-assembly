import os
import json
from pathlib import Path
from mtasm import config
from mtasm.core import genes, taxon

B = Path(os.environ.get("MTASM_BENCH", "hifimt_bench"))
TRUTH_FA = B / "data/truth/ERR12760787.truth.fa"
TRUTH_GB = B / "data/truth/ERR12760787.truth.annot/05.curated/OZ026631.1.gbf"
P = config.Params(threads=4, taxon="Annelida")

# Per-gene START tolerance (REVIEW 2(1)); end always +-gene_coord_tol.
# COX3 / ND4: curated CDS lacks the N-terminus (frameshift / stop in the reference), diamond gives the full-length protein
# evidence start (6722 / 13354) and must start at or before the curated start. ND4L: local-alignment start 33 bp off.
# rrnL: nhmmer core starts 52 bp inside the curated rRNA.
PROT_START = {"COX3": 6722, "ND4": 13354}
START_TOL = {"ND4L": 60, "rrnL": 80}

def truth_genes():
    from Bio import SeqIO
    rec = next(SeqIO.parse(str(TRUTH_GB), "genbank"))
    out = {}
    for f in rec.features:
        if f.type in ("CDS", "rRNA") and "gene" in f.qualifiers:
            out[f.qualifiers["gene"][0]] = (int(f.location.start), int(f.location.end), f.location.strand or 1)
    return out

def test_canon_names():
    assert genes.canon_gene("cob") == "CYTB" and genes.canon_gene("nad4l") == "ND4L"
    assert genes.canon_gene("ND4L") == "ND4L" and genes.canon_gene("COI") == "COX1"
    assert genes.canon_gene("16S") == "rrnL" and genes.canon_gene("foo") is None

def test_locate_truth_13pcg_2rrna(tmp_path):
    hits = genes.locate_genes(TRUTH_FA, P, tmp_path)
    tg = truth_genes()
    assert len(tg) == 15
    names = [h.gene for h in hits]
    for g, (s, e, st) in tg.items():
        c = [h for h in hits if h.gene == g]
        assert len(c) == 1, (g, names)
        h = c[0]
        assert h.strand == st, g
        assert abs(h.end - e) <= P.gene_coord_tol, (g, "end", h.end, e)
        if g in PROT_START:
            assert abs(h.start - PROT_START[g]) <= P.gene_coord_tol, (g, "start", h.start, PROT_START[g])
            assert h.start <= s, (g, h.start, s)
        else:
            assert abs(h.start - s) <= START_TOL.get(g, P.gene_coord_tol), (g, "start", h.start, s)
    summ = genes.summarize(hits, P)
    assert summ["pcg"] == "13/13" and summ["rrna"] == "2/2" and summ["missing"] == [] and summ["dup"] == []

def _check_coords(fixtures_dir, name, hits):
    truth = json.loads((fixtures_dir / name / "truth.json").read_text())["molecules"][0]["genes"]
    for tg in truth:
        c = [h for h in hits if h.gene == tg["gene"]]
        assert len(c) == 1, (name, tg["gene"], [h.gene for h in hits])
        h = c[0]
        assert h.strand == tg["strand"], tg["gene"]
        assert abs(h.end - tg["end"]) <= P.gene_coord_tol, (tg["gene"], "end", h.end, tg["end"])
        assert abs(h.start - tg["start"]) <= START_TOL.get(tg["gene"], P.gene_coord_tol), (tg["gene"], "start", h.start, tg["start"])

def test_locate_on_fixtures(fixtures_dir, tmp_path):
    # (a) full set: 13/13 with coordinates; ND4L next to ND4 is recovered by the masked rescue round
    ha = genes.locate_genes(fixtures_dir / "a/molecules.fa", P, tmp_path / "a")
    a = genes.summarize(ha, P)
    assert a["pcg"] == "13/13" and a["missing"] == [] and a["rrna"] == "2/2" and a["dup"] == []
    _check_coords(fixtures_dir, "a", ha)
    # (i) ATP8 and ND4L dropped: rescue must not invent them (gene count is evidence only, never a gate)
    i = genes.summarize(genes.locate_genes(fixtures_dir / "i/molecules.fa", P, tmp_path / "i"), P)
    assert i["pcg"] == "11/13" and i["missing"] == ["ATP8", "ND4L"] and i["dup"] == []

def test_rescue_switch(fixtures_dir, tmp_path):
    p0 = config.Params(threads=4, taxon="Annelida", pcg_rescue_masked=False)
    s = genes.summarize(genes.locate_pcg(fixtures_dir / "a/molecules.fa", p0, tmp_path / "off") , p0)
    on = genes.summarize(genes.locate_pcg(fixtures_dir / "a/molecules.fa", P, tmp_path / "on"), P)
    # with the corrected full-length fixtures ND4L is no longer hidden even without the rescue round;
    # the switch must therefore only ever add genes, never remove or duplicate
    assert set(s["missing"]) >= set(on["missing"]) and on["dup"] == [] and s["dup"] == []

def test_thresholds_in_config():
    assert config.Params().rrna_order_tol == 10 and config.Params().taxon_in_frac == 0.5
    assert config.Params().pcg_rescue_masked is True

def test_taxon_in_frac_used(fixtures_dir, tmp_path):
    pq = config.Params(threads=4, taxon_in_frac=1.01)      # impossible majority -> 'out'
    v = taxon.taxon_vote(fixtures_dir / "a/molecules.fa", "Annelida", pq, tmp_path / "q")
    assert v["mt"].verdict == "out"

def test_taxon_in_out_neutral(fixtures_dir, tmp_path):
    va = taxon.taxon_vote(fixtures_dir / "a/molecules.fa", "Annelida", P, tmp_path / "a")
    assert va["mt"].verdict == "in"
    vd = taxon.taxon_vote(fixtures_dir / "d/molecules.fa", "Annelida", P, tmp_path / "d")
    assert vd["foreign"].verdict == "out"
    assert vd["foreign"].best_taxon != "Annelida"
    # zero hits: random sequence -> neutral (not foreign)
    import random
    r = random.Random(5)
    fa = tmp_path / "rand.fa"
    fa.write_text(">rnd\n" + "".join(r.choices("ACGT", k=6000)) + "\n")
    vr = taxon.taxon_vote(fa, "Annelida", P, tmp_path / "r")
    assert "rnd" not in vr
    assert taxon.vote_of(vr, "rnd").verdict == "neutral"
    # no taxon requested -> neutral everywhere
    vn = taxon.taxon_vote(fixtures_dir / "d/molecules.fa", None, P, tmp_path / "n")
    assert vn["foreign"].verdict == "neutral"
