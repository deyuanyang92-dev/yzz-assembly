"""R1-B foreign_extra (docs/PLAN_beat_himt_20261209.md 7.3): pure F1-F3 rule, relaxed redundancy (c3), apply() on a Decision with a fake probe
(Pione-like and multi-chromosome negative cases), tool-backed ForeignProbe on synthetic sequences, export, CLI switch.

Data gaps (stated in the T14 report): the real negative controls (Pediculus minicircles, Hydra linear mt) and the Patella + polychaete
spike-in need template data that is not in this checkout; the synthetic control below (diverged paralog by back-translation) stands in,
and the real Pione ERR11641088 acceptance is a run, not a unit test."""
import random
from dataclasses import replace
from types import SimpleNamespace

import pytest

from mtasm import tools
from mtasm.config import STAGE_FIELDS, Params
from mtasm.core import decide as dc
from mtasm.core import foreign as fx
from mtasm.export import status as stt
from mtasm.model import GeneHit, PathCand, Replicon

P = Params()
PCGS = ["COX1", "COX2", "COX3", "CYTB", "ND1", "ND2"]


def _rand(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _rep(rid, seq, genes, depth, verdict="partial", reason="linear_molecule"):
    hits = [GeneHit(g, rid, s, e, 1, 100.0, 1.0, "fake") for g, s, e in genes]
    return Replicon(id=rid, best=PathCand(id=rid, seq=seq, length=len(seq), genes=hits), verdict=verdict, reason=reason, depth=depth)


def _ev(f1=0.0, ident=(0.5, 0.55), best=None, gc_x=30.0, gc_m=45.0, dr=0.2, inf=None, names=("COX1", "COX2")):
    pcg = [{"gene": g, "best": (best or {}).get(g, g), "ident": i} for g, i in zip(names, ident)]
    return {"f1_cov": f1, "pcg": pcg, "gc_x": gc_x, "gc_m": gc_m, "depth_ratio": dr, "in_frac": inf}


# ------------------------------------------------------------------------------------------------ pure rule
def test_rule_positive_and_each_leg():
    ok, d = fx.foreign_extra(_ev(), P)
    assert ok and d["failed"] == [] and d["F3a_gc"] and d["F3b_depth"] and not d["F3c_taxon"]
    assert fx.foreign_extra(_ev(f1=0.05), P)[1]["failed"] == ["F1"]                   # boundary: < 0.05 required
    assert fx.foreign_extra(_ev(f1=0.049), P)[0]
    assert fx.foreign_extra(_ev(ident=(0.7, 0.8)), P)[1]["failed"] == ["F2"]          # median 0.75 >= 0.70
    assert fx.foreign_extra(_ev(ident=(0.5,), names=("COX1",)), P)[1]["failed"] == ["F2"]          # one PCG only
    ok, d = fx.foreign_extra(_ev(gc_x=44.0, dr=0.9, inf=None), P)                     # no F3 hint at all
    assert not ok and d["failed"] == ["F3"]
    assert fx.foreign_extra(_ev(gc_x=44.0, dr=0.9, inf=0.1), P)[0]                    # taxon vote alone is enough
    assert fx.foreign_extra(_ev(gc_x=36.9, dr=0.9, gc_m=45.0), P)[0] and not fx.foreign_extra(_ev(gc_x=37.1, dr=0.9), P)[0]


def test_rule_f2_veto_and_unknowns():
    ok, d = fx.foreign_extra(_ev(best={"COX2": "ND1"}), P)            # best hit is another gene
    assert not ok and d["F2_veto"] == ["COX2"]
    ok, d = fx.foreign_extra(_ev(ident=(0.5, None)), P)               # no hit for a gene of X (e.g. missing in main ring): veto
    assert not ok and "COX2" in d["F2_veto"]
    ev = _ev(); ev["f1_cov"] = None
    assert not fx.foreign_extra(ev, P)[0]                             # unknown evidence never makes foreign
    ev = _ev(); ev["pcg"] = []
    assert not fx.foreign_extra(ev, P)[0]


def test_redundant_into_tiers():
    ri = fx.redundant_into
    # tier 1: reads, depth(Z) > 0, depth(Y) == 0 -> identity 0.85
    assert ri(0.99, 0.90, 0.0, 30.0, True, P)                          # positive: dy = 0, ident 0.90
    assert ri(0.99, 0.9506, 0.0, 5.0, True, P) and not ri(0.99, 0.84, 0.0, 30.0, True, P)
    # tier 2: depth(Y) > 0 -> identity 0.98 and dy <= dz
    assert ri(0.99, 0.985, 3.0, 30.0, True, P)                         # positive
    assert not ri(0.99, 0.96, 3.0, 30.0, True, P)                      # negative: dy = 3, ident 0.96 -> kept (real variant)
    assert not ri(0.99, 0.99, 40.0, 30.0, True, P)                     # deeper than the container: independent
    # tier 3: no reads -> identity 0.98
    assert ri(0.99, 0.985, 0.0, 0.0, False, P)                         # positive
    assert not ri(0.99, 0.96, 0.0, 0.0, False, P)                      # negative: no reads, ident 0.96 -> kept
    assert not ri(0.99, 0.96, 0.0, 0.0, True, P)                       # reads but depth(Z) == 0 too: no depth evidence, same as tier 3
    assert not ri(0.94, 0.99, 0.0, 30.0, True, P) and not ri(0.94, 0.99, 0.0, 0.0, False, P)   # cover below 0.95
    assert P.redundant_zero_identity == 0.85 and P.redundant_ext_identity == 0.98


# ------------------------------------------------------------------------------------------------ apply() with a fake probe
class FakeProbe:
    """evidence() / contained() answers keyed by replicon id."""

    def __init__(self, ev=None, cont=None):
        self.ev, self.cont, self.asked = ev or {}, cont or {}, []

    def evidence(self, x, mains):
        self.asked.append(x.id)
        return self.ev[x.id]

    def contained(self, y, z):
        return self.cont.get((y.id, z.id), (0.0, 0.0))


def test_apply_c3_tier_by_has_reads():
    main, c0, c1, c3 = _pione_like()
    cont = {("c3", "c2"): (1.0, 0.96)}
    d = _decision(main, c3)
    fx.apply(d, P, FakeProbe(cont=cont), True)                          # depth(c3) = 0, reads: 0.96 >= 0.85 -> redundant
    assert d.mt_partial == [] and d.excluded[0].reason == "redundant"
    main, c0, c1, c3 = _pione_like()
    d = _decision(main, c3)
    fx.apply(d, P, FakeProbe(cont=cont), False)                         # no reads: 0.96 < 0.98 -> kept
    assert [r.id for r in d.mt_partial] == ["c3"] and d.excluded == []


def _pione_like():
    main = _rep("c2", _rand(19505, 1), [(g, 100 * i, 100 * i + 300) for i, g in enumerate(PCGS)], 37.0, verdict="circle", reason="")
    c0 = _rep("c0", _rand(5965, 2), [("COX1", 10, 400), ("COX2", 500, 900)], 5.0)
    c1 = _rep("c1", _rand(5840, 3), [("COX1", 10, 400), ("COX2", 500, 900)], 4.0)
    c3 = _rep("c3", _rand(1230, 4), [], 0.0)
    return main, c0, c1, c3


def _decision(main, *rest):
    return dc.Decision(status="complete", mt_circles=[main], mt_partial=list(rest))


def test_apply_pione_like():
    main, c0, c1, c3 = _pione_like()
    probe = FakeProbe(ev={"c0": _ev(), "c1": _ev(dr=0.1)}, cont={("c3", "c0"): (0.99, 0.99), ("c3", "c1"): (0.99, 0.99)})
    d = _decision(main, c0, c1, c3)
    fx.apply(d, P, probe)
    assert [r.id for r in d.mt_circles] == ["c2"] and d.mt_partial == []
    by = {r.id: r for r in d.excluded}
    assert by["c0"].reason == by["c1"].reason == "foreign_mt" and by["c0"].role == "foreign" and by["c0"].verdict == "excluded"
    assert by["c3"].reason == "foreign_mt" and by["c3"].foreign["contained_in"] in ("c0", "c1")   # inherits the foreign fate
    assert probe.asked == ["c0", "c1"]                                  # c3 has no PCG: never probed


def test_apply_c3_inside_main_is_redundant():
    main, c0, c1, c3 = _pione_like()
    d = _decision(main, c3)
    fx.apply(d, P, FakeProbe(cont={("c3", "c2"): (1.0, 0.99)}))
    assert d.mt_partial == [] and d.excluded[0].reason == "redundant" and d.excluded[0].role == "redundant"


def test_apply_second_chromosome_is_kept():
    """A partial with a gene the main ring lacks (multi-chromosome mt) is never foreign (F2 veto)."""
    main, c0, _, _ = _pione_like()
    probe = FakeProbe(ev={"c0": _ev(ident=(0.5, None))})
    d = _decision(main, c0)
    fx.apply(d, P, probe)
    assert [r.id for r in d.mt_partial] == ["c0"] and d.excluded == [] and c0.reason == "linear_molecule"
    assert c0.foreign["F2_veto"] == ["COX2"]                            # evidence is kept for diagnosis


def test_apply_without_complete_ring_or_probe_is_noop():
    main, c0, _, c3 = _pione_like()
    d = dc.Decision(mt_partial=[c0, c3])
    fx.apply(d, P, FakeProbe(ev={"c0": _ev()}))
    assert len(d.mt_partial) == 2 and d.excluded == []                   # no main ring: nothing is foreign
    d = _decision(main, c0)
    fx.apply(d, P, None)
    fx.apply(d, replace(P, foreign_extra=False), FakeProbe(ev={"c0": _ev()}))
    assert [r.id for r in d.mt_partial] == ["c0"]


def test_apply_extra_ring_tested_and_main_split():
    main = _rep("c2", _rand(16000, 5), [(g, 100 * i, 100 * i + 300) for i, g in enumerate(PCGS)], 40.0, verdict="circle", reason="")
    main2 = _rep("c9", _rand(16000, 6), [("COX1", 0, 300)], 30.0, verdict="circle", reason="")       # 0.75 x max: also a main ring
    ring = _rep("c4", _rand(9000, 7), [("COX1", 0, 300), ("COX2", 400, 700)], 3.0, verdict="circle", reason="")
    d = dc.Decision(status="complete", mt_circles=[main, main2, ring])
    probe = FakeProbe(ev={"c4": _ev()})
    fx.apply(d, P, probe)
    assert probe.asked == ["c4"] and [r.id for r in d.mt_circles] == ["c2", "c9"] and d.excluded[0].reason == "foreign_mt"


def test_protein_frameshift_alignment_longest_stopfree_stretch():
    rng = random.Random(3)
    aa = "".join(rng.choice("ACDEFGHIKLNPQRSTVY") for _ in range(120))
    cds = _backtranslate(aa, rng)
    h = GeneHit("COX1", "x", 0, len(cds), 1, 100.0, 1.0, "fake")
    assert fx._protein(cds, h, 1) == aa                                       # in-frame hit: plain translation
    fs = cds[:180] + "A" + cds[180:]                                          # one inserted base: alignment length % 3 == 1
    h2 = GeneHit("COX1", "x", 0, len(fs), 1, 100.0, 1.0, "fake")
    p = fx._protein(fs, h2, 1)
    assert len(p) >= 55 and (aa[:55] in p or aa[-55:] in p)                    # the longest stop-free stretch (one side of the indel) survives
    rc = str(__import__("Bio.Seq", fromlist=["Seq"]).Seq(cds).reverse_complement())
    assert fx._protein(rc, GeneHit("COX1", "x", 0, len(rc), -1, 100.0, 1.0, "fake"), 1) == aa


# ------------------------------------------------------------------------------------------------ tool-backed probe (synthetic)
def _backtranslate(aa, rng):
    from Bio.Data import CodonTable
    t = CodonTable.unambiguous_dna_by_id[1].forward_table
    by: dict = {}
    for cod, a in t.items():
        by.setdefault(a, []).append(cod)
    return "".join(rng.choice(by[a]) for a in aa)


def _diverged(aa, ident, rng):
    letters = [a for a in "ACDEFGHIKLNPQRSTVY"]
    return "".join(a if rng.random() < ident else rng.choice(letters) for a in aa)


def _gene_replicon(rid, aas, rng, depth, verdict, gap=60):
    seq, genes = "", []
    for g, aa in aas:
        s = _backtranslate(aa, rng)
        genes.append((g, len(seq), len(seq) + len(s)))
        seq += s + _rand(gap, rng.randrange(10**6))
    return _rep(rid, seq, genes, depth, verdict=verdict, reason="" if verdict == "circle" else "linear_molecule")


needs_tools = pytest.mark.skipif(not (tools.find("minimap2") and tools.find("diamond")), reason="minimap2 / diamond not on PATH")


@needs_tools
def test_probe_synthetic_positive_and_negative(tmp_path):
    rng = random.Random(42)
    letters = "ACDEFGHIKLNPQRSTVY"
    aas = [(g, "M" + "".join(rng.choice(letters) for _ in range(300))) for g in PCGS]
    main = _gene_replicon("m", aas, rng, 40.0, "circle")
    paralog = _gene_replicon("x", [(g, _diverged(a, 0.5, rng)) for g, a in aas[:3]], rng, 4.0, "partial")     # ~50% aa, unrelated nt
    sibling = _gene_replicon("s", [(g, _diverged(a, 0.95, rng)) for g, a in aas[:3]], rng, 4.0, "partial")      # 95% aa: same organism lineage
    other = _gene_replicon("o", [("ND5", "M" + "".join(rng.choice(letters) for _ in range(300))), aas[0]], rng, 4.0, "partial")  # carries ND5, main lacks it
    probe = fx.ForeignProbe(P, tmp_path)
    ev = probe.evidence(paralog, [main])
    assert ev["f1_cov"] < 0.05 and [x["best"] for x in ev["pcg"]] == ["COX1", "COX2", "COX3"] and all(0.3 < x["ident"] < 0.7 for x in ev["pcg"])
    ok, d = fx.foreign_extra({**ev, "gc_m": 45.0, "gc_x": 30.0}, P)
    assert ok, d
    assert not fx.foreign_extra({**probe.evidence(sibling, [main]), "gc_m": 45.0, "gc_x": 30.0}, P)[0]       # too similar (F1 / F2 fail)
    ev_o = probe.evidence(other, [main])
    assert not fx.foreign_extra({**ev_o, "gc_m": 45.0, "gc_x": 30.0, "depth_ratio": 0.1}, P)[0]           # gene the main ring lacks vetoes


@needs_tools
def test_probe_contained(tmp_path):
    z = _rep("z", _rand(8000, 9), [], 30.0)
    y = _rep("y", z.best.seq[1000:2200], [], 0.0)
    u = _rep("u", _rand(1200, 10), [], 0.0)
    probe = fx.ForeignProbe(P, tmp_path)
    cov, ident = probe.contained(y, z)
    assert cov >= 0.95 and ident >= 0.95 and fx.redundant_into(cov, ident, 0.0, 30.0, True, P)
    assert probe.contained(u, z)[0] < 0.5


# ------------------------------------------------------------------------------------------------ export / hashes / CLI
def test_candidates_detail_column(tmp_path):
    main, c0, _, _ = _pione_like()
    ok, detail = fx.foreign_extra(_ev(), P)
    reps = []
    for r, f, role, reason, verdict in ((main, {}, "mt", "", "circle"), (c0, {**detail, "contained_in": "c1", "cover": 0.99, "identity": 0.98}, "foreign", "foreign_mt", "excluded")):
        reps.append({"id": r.id, "role": role, "verdict": verdict, "reason": reason, "length": r.best.length, "depth": r.depth, "rel_copy": 1.0,
                     "circular": "yes", "method": "graph", "span_reads": 5, "repcheck": "ok", "gene_completeness": {}, "variants": [], "foreign": f})
    stt.write_tables(tmp_path, reps)
    rows = [l.rstrip("\n").split("\t") for l in open(tmp_path / "candidates.tsv")]
    assert rows[0][-1] == "detail" and rows[1][-1] == "-" and "F2_median_aa=0.525" in rows[2][-1] and "contained_in=c1" in rows[2][-1]


def test_writer_foreign_fasta_and_switch(tmp_path):
    from mtasm.export import writer
    src = open(writer.__file__).read()
    assert "extras/foreign_mt.fasta" in src and 'reason") == "foreign_mt"' in src


def test_switch_default_and_stage_hash():
    assert P.foreign_extra is True
    for f in ("foreign_extra", "foreign_f1_max", "foreign_aa_max", "redundant_ext_cov", "foreign_gc_diff"):
        assert f in STAGE_FIELDS["core"] and f not in STAGE_FIELDS["seed"]
    assert replace(P, foreign_extra=False).stage_hash("core") != P.stage_hash("core")
    assert replace(P, foreign_extra=False).stage_hash("seed") == P.stage_hash("seed")


def test_cli_flag():
    from mtasm import cli
    src = open(cli.__file__).read()
    assert "--foreign-extra" in src and "--no-foreign-extra" in src and "p.foreign_extra = args.foreign_extra" in src


# ------------------------------------------------------------------------------------------------ R3 9.2 additions
@needs_tools
def test_probe_frameshift_blastx_full_length_identity(tmp_path):
    """A 1 bp insertion in the X gene: blastx --frameshift 15 aligns the full length (identity per site, same-named gene)."""
    rng = random.Random(11)
    letters = "ACDEFGHIKLNPQRSTVY"
    aas = [(g, "M" + "".join(rng.choice(letters) for _ in range(300))) for g in PCGS]
    main = _gene_replicon("m", aas, rng, 40.0, "circle")
    xa = [(g, _diverged(a, 0.6, rng)) for g, a in aas[:3]]
    x = _gene_replicon("x", xa, rng, 4.0, "partial")
    g0 = x.best.genes[0]
    cut = g0.start + 450
    fs = x.best.seq[:cut] + "A" + x.best.seq[cut:]                       # one inserted base inside gene 1
    shift = lambda h: h if h.start < cut else GeneHit(h.gene, h.node, h.start + 1, h.end + 1, h.strand, h.score, h.qcov, h.source)
    genes = [GeneHit(h.gene, h.node, h.start, h.end + 1, h.strand, h.score, h.qcov, h.source) if h is g0 else shift(h) for h in x.best.genes]
    xf = Replicon(id="xf", best=PathCand(id="xf", seq=fs, length=len(fs), genes=genes), verdict="partial", reason="linear_molecule", depth=4.0)
    probe = fx.ForeignProbe(P, tmp_path)
    ev = probe.evidence(xf, [main])
    assert ev["f1_cov"] < 0.05
    by = {e["gene"]: e for e in ev["pcg"]}
    assert set(by) == {"COX1", "COX2", "COX3"} and all(e["best"] == e["gene"] for e in by.values())
    assert 0.4 < by["COX1"]["ident"] < 0.8                                # full-length identity of the frameshifted gene (not one fragment)
    assert fx.foreign_extra({**ev, "gc_m": 45.0, "gc_x": 30.0}, P)[0]


@needs_tools
def test_probe_f1_shortcircuit(tmp_path):
    """Nucleotide copy of the main ring -> F1 fails and blastx is skipped (the pident >= 80 filter itself is exercised by the real runs)."""
    rng = random.Random(5)
    letters = "ACDEFGHIKLNPQRSTVY"
    aas = [(g, "M" + "".join(rng.choice(letters) for _ in range(300))) for g in PCGS]
    main = _gene_replicon("m", aas, rng, 40.0, "circle")
    copy = _rep("c", main.best.seq[:3000], [("COX1", 0, 300), ("COX2", 400, 700)], 4.0)
    probe = fx.ForeignProbe(P, tmp_path)
    ev = probe.evidence(copy, [main])
    assert ev["f1_cov"] > 0.9 and ev.get("skipped") == "F1" and ev["pcg"] == []
    ok, d = fx.foreign_extra(ev, P)
    assert not ok and d["failed"] == ["F1"]                               # F2 / F3 not reported as failed when skipped
    assert P.foreign_f1_min_pid == 80.0 and "foreign_f1_min_pid" in STAGE_FIELDS["core"]


def test_rule_f2_distinct_genes_and_sites():
    ev = _ev(ident=(0.5, 0.55), names=("COX1", "COX1"))                  # two sites of the same gene: one distinct gene
    assert fx.foreign_extra(ev, P)[1]["failed"] == ["F2"]
    ev = _ev(); ev["pcg"].append({"gene": "ND4", "best": "ND4", "ident": 0.5})   # site outside every annotated interval: counts, never vetoes
    ok, d = fx.foreign_extra(ev, P)
    assert ok and d["F2_n_pcg"] == 3


def test_apply_entry_gate_one_annotated_pcg():
    """H2: a partial with one annotated PCG in the draft is still probed (blastx may find more genes)."""
    main, _, _, _ = _pione_like()
    one = _rep("c1", _rand(5840, 3), [("COX1", 10, 400)], 4.0)
    probe = FakeProbe(ev={"c1": {**_ev(), "pcg": _ev()["pcg"] + [{"gene": "ND4", "best": "ND4", "ident": 0.5}]}})
    d = _decision(main, one)
    fx.apply(d, P, probe)
    assert probe.asked == ["c1"] and d.excluded[0].reason == "foreign_mt"
    d = _decision(main, _rep("c5", _rand(3000, 4), [], 4.0))
    probe = FakeProbe()
    fx.apply(d, P, probe)
    assert probe.asked == []                                              # 0 annotated PCG: not probed


def test_pcg_entries_veto_and_unannotated_sites():
    probe = fx.ForeignProbe(P, "/tmp/unused_foreign_probe_entries")
    x = _rep("x", _rand(4000, 1), [("COX1", 100, 1000), ("COX2", 1200, 2000), ("ND1", 2500, 3200)], 4.0)
    sites = [{"gene": "COX1", "ident": 0.5, "start": 110, "end": 990, "bits": 300.0},
             {"gene": "ND4", "ident": 0.5, "start": 1210, "end": 1990, "bits": 200.0},         # COX2 interval holds an ND4 site: mismatch
             {"gene": "CYTB", "ident": 0.6, "start": 3300, "end": 3900, "bits": 100.0}]        # outside every annotated interval
    ents = {(e["gene"], e["best"]): e for e in probe._pcg_entries(x, sites)}
    assert ("COX1", "COX1") in ents and ("COX2", "ND4") in ents and ("ND1", None) in ents and ("CYTB", "CYTB") in ents
    ok, d = fx.foreign_extra({**_ev(), "pcg": list(ents.values())}, P)
    assert not ok and set(d["F2_veto"]) == {"COX2", "ND1"}


def test_evidence_text_and_writer_polished_flag():
    from mtasm.export import writer
    assert "polished=no" in open(writer.__file__).read()
