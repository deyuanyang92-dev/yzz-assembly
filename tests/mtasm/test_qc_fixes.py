"""REVIEW_asmqc12 fixes (HIGH-1/2, MED-1/1b/2/3/4/5/6): polish regression, global overlap recheck, rescue, taxon normalisation,
fused-record guard, dbcheck, mt_conflict, MED-5 rule, best/worst top status, taxon hint. diamond is never called (monkeypatched)."""
import hashlib
import os
import random
import shutil
from types import SimpleNamespace as NS

import pytest

from mtasm.config import Params, preset
from mtasm.core import polish
from mtasm.qc import dbcheck, geneqc, refcmp, run as qcrun, structqc, verdict
from mtasm.qc.params import QcParams

PCGS = ["ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6"]
QP = QcParams()
P = preset("HIFI")
MOLL = ["Metazoa", "Mollusca", "Gastropoda"]
OCT = ["Metazoa", "Cnidaria", "Octocorallia"]
HAS_MM = shutil.which("minimap2") is not None or os.path.exists(refcmp._mm())


def rnd(n, seed=1):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def H(q, g, lineage, pident=80.0, acc="NC_1.1", s=100, ln=600, sfrac=1.0, bits=300.0, rescued=False, slen=0):
    return geneqc.GHit(q, g, acc, pident, s, s + ln, 1, sfrac, bits, lineage, 5, 0, False, slen, rescued)


def hits(q, genes, lineage, pident=80.0, acc="NC_1.1", start=100, step=1000, rescued=False):
    return [H(q, g, lineage, pident, acc, start + i * step, rescued=rescued) for i, g in enumerate(genes)]


def ev(name, length, hs, taxon, seq=None):
    g = geneqc.analyze(hs, length, taxon, P, QP, None)
    s = structqc.analyze(seq if seq is not None else rnd(length, 7), P, QP)
    return verdict.SeqEv("t", name, length, "circular", g, s)


def row(q, gene, s, e, slen=200, sub=(1, 200), pident=80, bits=300, acc="NC_1.1", lin="Metazoa;Mollusca"):
    return [q, f"{acc}|{gene}|5|{lin}", str(pident), "200", str(s), str(e), str(sub[0]), str(sub[1]), str(slen), "1e-50", str(bits), "", ""]


# ---- LOW (Q1): polish._round regression (fixed seed; REVIEW equiv.py case)
@pytest.mark.skipif(not HAS_MM, reason="minimap2")
def test_polish_round_regression(tmp_path):
    r = random.Random(7)
    truth = "".join(r.choice("ACGT") for _ in range(12000))
    truth = truth[:3000] + "A" * 9 + truth[3000:6000] + "T" * 7 + truth[6000:]
    asm = list(truth)
    for i in sorted(r.sample(range(100, len(truth) - 100), 25), reverse=True):
        t = r.choice(["sub", "del", "ins"])
        if t == "sub":
            asm[i] = "ACGT"[("ACGT".index(asm[i]) + 1) % 4]
        elif t == "del":
            del asm[i]
        else:
            asm.insert(i, r.choice("ACGT"))
    asm[3002:3003] = []
    asm = "".join(asm)

    def mut(s, e=0.003):
        o = []
        for c in s:
            x = r.random()
            if x < e / 3:
                continue
            elif x < 2 * e / 3:
                o.append(r.choice("ACGT")); o.append(c)
            elif x < e:
                o.append(r.choice("ACGT"))
            else:
                o.append(c)
        return "".join(o)

    fq = tmp_path / "reads.fq"
    t2 = truth + truth
    with open(fq, "w") as f:
        for j in range(80):
            s = r.randint(0, len(truth) - 1)
            l = r.randint(3000, 9000)
            x = mut(t2[s:s + l])
            if r.random() < .5:
                x = x[::-1].translate(str.maketrans("ACGT", "TGCA"))
            f.write(f"@r{j}\n{x}\n+\n{'I' * len(x)}\n")
    p = Params()
    seq, st = polish._round(asm, str(fq), p)
    assert st == {"sub": 9, "del": 12, "ins": 5, "changes": 26, "mean_depth": 40.8}
    assert hashlib.md5(seq.encode()).hexdigest() == "1313aa1638c3a375726a11a9552695a9"
    fixed, info = polish.polish(asm, str(fq), p)
    assert fixed == truth and info["rounds"] == 2


# ---- HIGH-2: global recheck of an end overlap with a 12 bp homopolymer indel
def _hp_overlap_seq():
    core = rnd(15000, 11)
    head = core[:2800]
    tail = head[:1400] + "A" * 12 + head[1400:]                 # 12 bp homopolymer insertion inside the repeated end
    return core + tail


@pytest.mark.skipif(not HAS_MM, reason="minimap2")
def test_global_overlap_homopolymer_indel():
    seq = _hp_overlap_seq()
    s = structqc.analyze(seq, P, QP)
    assert s.overlap_method == "global" and not s.concatemer
    assert abs(s.overlap - 2812) <= 15 and abs(s.trimmed_length - 15000) <= 15
    assert s.overlap_identity >= 0.98
    off = structqc.analyze(seq, P, QcParams(overlap_recheck=False))
    assert off.overlap is None                                   # the window method alone misses it (the defect)


@pytest.mark.skipif(not HAS_MM, reason="minimap2")
def test_global_overlap_clean_circle_none():
    s = structqc.analyze(rnd(15000, 12), P, QP)
    assert s.overlap is None and s.trimmed_length is None


# ---- MED-1 / MED-1b / MED-2: rescue
def _fa(tmp_path, n=15000):
    fa = tmp_path / "c.fa"
    fa.write_text(">a\n" + rnd(n, 5) + "\n")
    return fa


def test_rescue_low_qcov_first_round_hit(tmp_path, monkeypatch):
    fa = _fa(tmp_path)
    calls = []

    def fake(fasta, p, db, wd):
        calls.append(str(fasta))
        if len(calls) == 1:
            rows = [row("a", g, 100 + i * 1000, 700 + i * 1000) for i, g in enumerate(PCGS[:10])]
            rows.append(row("a", "ND4L", 12100, 12160, sub=(1, 20)))           # sfrac 0.1: not accepted
            return rows
        return [row("a", "ND4L", 12100, 12400, bits=150)]

    monkeypatch.setattr(geneqc, "run_diamond_rows", fake)
    out = geneqc.run(str(fa), {"a": 15000}, "Mollusca", P, QP, tmp_path, tmp_path)
    g = out["a"]
    assert len(calls) == 2 and "ND4L" in g.pcg and g.rescued == ["ND4L"] and g.n_primary == 10
    masked = "".join((tmp_path / "qc_masked.fa").read_text().split("\n")[1:])
    assert set(masked[12099:12160]) != {"N"}                    # the sub-threshold hit is not masked (MED-1b)
    assert set(masked[99:700]) == {"N"}                         # accepted genes are masked


def test_rescue_skipped_below_three_pcgs(tmp_path, monkeypatch):
    fa = _fa(tmp_path)
    calls = []

    def fake(fasta, p, db, wd):
        calls.append(1)
        return [row("a", g, 100 + i * 1000, 700 + i * 1000) for i, g in enumerate(["COX1", "COX2"])]

    monkeypatch.setattr(geneqc, "run_diamond_rows", fake)
    out = geneqc.run(str(fa), {"a": 15000}, "Mollusca", P, QP, tmp_path, tmp_path)
    assert len(calls) == 1 and len(out["a"].pcg) == 2


def test_rescued_hits_do_not_vote_or_lift_numt():
    hs = hits("a", ["COX1", "COX2"], MOLL) + hits("a", ["ND1", "ND5", "CYTB"], OCT, start=5000, rescued=True)
    g = geneqc.analyze(hs, 15000, "Mollusca", P, QP, None)
    assert len(g.pcg) == 5 and g.n_primary == 2 and g.rescued == ["CYTB", "ND1", "ND5"]
    e = verdict.SeqEv("t", "a", 15000, "circular", g, structqc.analyze(rnd(15000, 7), P, QP))
    assert verdict.class_of(e, P, QP) == "numt_like"            # 2 first-round PCGs
    hs2 = hits("a", ["COX1", "COX2", "COX3", "ATP6"], MOLL) + hits("a", ["ND1", "ND5", "CYTB"], OCT, start=6000, rescued=True)
    g2 = geneqc.analyze(hs2, 15000, "Mollusca", P, QP, None)
    assert g2.n_vote_genes == 4 and g2.in_frac == 1.0 and not g2.foreign


# ---- MED-4: foreign after numt; sparse taxon normalisation
def test_foreign_checked_after_numt():
    e = ev("x", 15000, hits("x", ["COX1", "COX2"], OCT), "Mollusca")
    assert verdict.class_of(e, P, QP) == "numt_like"
    e2 = ev("y", 15000, hits("y", ["COX1", "COX2", "COX3", "ND1", "ND5"], OCT, pident=50.0), "Mollusca")
    assert verdict.class_of(e2, P, QP) == "numt_like"            # low-identity, incomplete: NUMT-like whatever it votes for
    e3 = ev("z", 15000, hits("z", PCGS, OCT), "Mollusca")
    assert verdict.class_of(e3, P, QP) == "foreign"


def test_normalise_taxon_sparse():
    idx = ({}, {"clionaidae", "heteroscleromorpha", "porifera", "metazoa"}, {},
           {"clionaidae": 1, "heteroscleromorpha": 7, "porifera": 20, "metazoa": 900},
           {"clionaidae": ["Metazoa", "Porifera", "Heteroscleromorpha"]})
    assert geneqc.normalise_taxon("Clionaidae", idx, 5) == ("Heteroscleromorpha", "Clionaidae")
    assert geneqc.normalise_taxon("Porifera", idx, 5) == ("Porifera", None)
    assert geneqc.normalise_taxon("Annelida", idx, 5) == ("Annelida", None)      # absent: left alone (taxon_absent_in_db)
    assert geneqc.normalise_taxon("Clionaidae", idx, 1) == ("Clionaidae", None)  # off
    assert geneqc.normalise_taxon("Clionaidae", idx[:2], 5) == ("Clionaidae", None)
    assert geneqc.normalise_taxon(None, idx, 5) == (None, None)


def test_load_db_index_counts(tmp_path):
    faa = tmp_path / "metasm.faa"
    recs = []
    for i in range(6):
        lin = "Metazoa;Porifera;Heteroscleromorpha;" + ("Clionaidae" if i == 0 else "Suberitidae")
        recs.append(f">NC_{i}.1|cox1|4|{lin}\n" + "M" * (500 + i) + "\n")
        recs.append(f">NC_{i}.1|cox2|4|{lin}\n" + "M" * 230 + "\n")
    faa.write_text("".join(recs))
    geneqc.load_db_index.cache_clear()
    idx = geneqc.load_db_index(str(faa))
    assert idx[0]["NC_0.1"] == frozenset({"COX1", "COX2"})
    assert idx[2]["COX2"] == 230 and idx[3]["clionaidae"] == 1 and idx[3]["porifera"] == 6
    assert idx[4]["clionaidae"] == ["Metazoa", "Porifera", "Heteroscleromorpha"]
    assert geneqc.normalise_taxon("Clionaidae", idx, 5) == ("Heteroscleromorpha", "Clionaidae")


# ---- HIGH-1: dbcheck and the qc-time fused-record guard
def test_dbcheck_flags_fused_not_homologous(tmp_path):
    recs = [("F|cox1|5|x", "M" * 1000), ("A|cox1|5|x", "M" * 510), ("B|cox1|5|x", "M" * 512), ("C|cox2|5|x", "M" * 230),
            ("D|cox2|5|x", "M" * 228), ("E|nad2|5|x", "M" * 340), ("G|nad4|5|x", "M" * 450)]
    rows = [("F|cox1|5|x", "A|cox1|5|x", 1, 510), ("F|cox1|5|x", "C|cox2|5|x", 760, 990),
            ("A|cox1|5|x", "B|cox1|5|x", 1, 510), ("C|cox2|5|x", "D|cox2|5|x", 1, 228),
            ("E|nad2|5|x", "G|nad4|5|x", 100, 300)]                     # nad2/nad4 homology, no same-gene cover, 201 aa
    fl = dbcheck.flag_records(recs, rows + [("E|nad2|5|x", "E2|nad2|5|x", 1, 340)])
    assert {d["record"] for d in fl} == {"F|cox1|5|x", "E|nad2|5|x"}            # E2 not yet a record: nad2 looks fused
    recs.append(("E2|nad2|5|x", "M" * 338))
    fl = dbcheck.flag_records(recs, rows + [("E|nad2|5|x", "E2|nad2|5|x", 1, 340)])
    assert [d["record"] for d in fl] == ["F|cox1|5|x"]                     # homologous family covered by same-gene hits
    d = fl[0]
    assert d["extra_aa"] == 231 and d["other_genes"] == "COX2" and d["same_cov_frac"] == 0.51
    faa = tmp_path / "l.faa"
    faa.write_text("".join(f">{h}\n{s[:60]}\n{s[60:]}\n" for h, s in recs))
    out = tmp_path / "clean.faa"
    assert dbcheck.write_clean(faa, out, {"F|cox1|"}) == 1
    left = dbcheck.read_faa(out)
    assert len(left) == len(recs) - 1 and all(not h.startswith("F|") for h, _ in left) and left[0][1] == "M" * 510


def test_dbcheck_mutual_masking_long_factor():
    recs = [("F1|cox1|5|x", "M" * 1005), ("F2|cox1|5|x", "M" * 799), ("A|cox1|5|x", "M" * 510), ("B|cox1|5|x", "M" * 512),
            ("A2|cox1|5|x", "M" * 511), ("A3|cox1|5|x", "M" * 513), ("C|cox2|5|x", "M" * 230), ("D|cox2|5|x", "M" * 228)]
    rows = [("F1|cox1|5|x", "F2|cox1|5|x", 1, 794), ("F1|cox1|5|x", "A|cox1|5|x", 1, 510), ("F1|cox1|5|x", "C|cox2|5|x", 560, 790),
            ("F2|cox1|5|x", "F1|cox1|5|x", 1, 799), ("F2|cox1|5|x", "A|cox1|5|x", 1, 510), ("F2|cox1|5|x", "C|cox2|5|x", 560, 790)]
    assert dbcheck.flag_records(recs, rows) == []                                # known limit: the pair masks itself
    assert {d["record"] for d in dbcheck.flag_records(recs, rows, long_factor=1.5)} == {"F1|cox1|5|x", "F2|cox1|5|x"}


def test_fused_guard_splits(tmp_path, monkeypatch):
    fa = _fa(tmp_path)
    regs = []

    def fake(fasta, p, db, wd):
        rows = [row("a", g, 100 + i * 1000, 700 + i * 1000, slen=300) for i, g in enumerate(PCGS) if g not in ("COX1", "COX2")]
        # fused cox1+cox2 record (1005 aa) hides COX2 at 14000-14600 under -k 1
        rows.append(row("a", "cox1", 12500, 14600, slen=1005, sub=(1, 700), pident=60, bits=900, acc="NC_062036.1"))
        return rows

    def region(fasta, p, db, wd, k):
        regs.append((str(fasta), k))
        off = 12500 - 1 - QP.overlap_recheck_pad
        return [row("fz0", "cox1", 12500 - off, 14030 - off, slen=511, sub=(1, 511), pident=97, bits=800, acc="PX1.1"),
                row("fz0", "cox2", 14000 - off, 14600 - off, slen=230, sub=(1, 200), pident=90, bits=300, acc="PX1.1"),
                row("fz0", "cox1", 12500 - off, 14600 - off, slen=1005, sub=(1, 700), pident=60, bits=900, acc="NC_062036.1")]

    idx = ({}, {"metazoa", "mollusca"}, {**{g: 300 for g in PCGS}, "COX1": 511, "COX2": 230})
    monkeypatch.setattr(geneqc, "run_diamond_rows", fake)
    monkeypatch.setattr(geneqc, "run_region_rows", region)
    monkeypatch.setattr(geneqc, "db_index", lambda db: idx)
    out = geneqc.run(str(fa), {"a": 15000}, "Mollusca", P, QcParams(rescue_masked=False), tmp_path, tmp_path)
    g = out["a"]
    assert regs and regs[0][1] == QP.fused_k
    assert "COX2" in g.pcg and len(g.pcg) == 13 and g.rescued == []
    assert g.cox1_pident == 97.0
    assert g.fused_split and g.fused_split[0]["acc"] == "NC_062036.1" and g.fused_split[0]["replaced_by"] == ["COX1:PX1.1", "COX2:PX1.1"]


def test_fused_guard_keeps_long_record_without_second_gene(tmp_path, monkeypatch):
    fa = _fa(tmp_path)
    monkeypatch.setattr(geneqc, "run_diamond_rows",
                        lambda f, p, db, wd: [row("a", g, 100 + i * 1000, 700 + i * 1000, slen=300) for i, g in enumerate(PCGS)
                                              if g != "ATP8"] + [row("a", "atp8", 12500, 12700, slen=90, sub=(1, 60))])
    monkeypatch.setattr(geneqc, "run_region_rows", lambda f, p, db, wd, k: [row("fz0", "atp8", 201, 401, slen=90, sub=(1, 60))])
    monkeypatch.setattr(geneqc, "db_index", lambda db: ({}, set(), {**{g: 300 for g in PCGS}, "ATP8": 50}))
    g = geneqc.run(str(fa), {"a": 15000}, None, P, QcParams(rescue_masked=False), tmp_path, tmp_path)["a"]
    assert g.fused_split == [] and "ATP8" in g.pcg                   # long sponge-like atp8: suspect, but nothing to split


# ---- MED-3: mt_conflict vs numt_like
def test_mt_conflict_vs_partial_copy():
    main = ev("m", 15000, hits("m", PCGS, MOLL, pident=90.0), "Mollusca")
    other = ev("o", 15000, hits("o", PCGS[:10], MOLL, pident=75.0), "Mollusca")
    part = ev("p", 15000, hits("p", PCGS[:4], MOLL, pident=75.0, step=3000), "Mollusca")
    other.main_identity = 0.81
    res = verdict.judge_run([main, other, part], P, QP, "Mollusca")
    assert main.cls == "mt_main" and other.cls == "mt_conflict" and part.cls == "numt_like"
    r = [x for x in res["reasons"] if x.code == "conflicting_mt_candidate"]
    assert r and r[0].value[0]["seq"] == "o" and r[0].value[0]["identity_to_main"] == 0.81
    assert "o" not in res["recommended"]
    other.redundant_of_main = True
    verdict.judge_run([main, other, part], P, QP, "Mollusca")
    assert other.cls == "redundant"


# ---- MED-5: core-missing rule
def _codes(genes):
    e = ev("m", 15000, hits("m", genes, MOLL, step=1100), "Mollusca")
    verdict.judge_run([e], P, QP, "Mollusca")
    return {r.code: r for r in e.reasons}, e.status


def test_pcg_missing_core_rule():
    c, st = _codes([g for g in PCGS if g not in ("COX2", "COX3", "ATP6", "ND2", "ND6", "ATP8")])        # 7/13
    assert "pcg_missing" in c and st == "suspect_incomplete"
    assert c["pcg_missing"].value["missing"] == ["ATP6", "ATP8", "COX2", "COX3", "ND2", "ND6"]
    c, st = _codes([g for g in PCGS if g not in ("CYTB", "ND4")])                                       # 11/13, 2 core
    assert "pcg_missing" not in c and c["genes_missing"].value == {"pcg_frac": 0.846, "missing": ["CYTB", "ND4"]}
    c, st = _codes([g for g in PCGS if g not in ("ATP8", "ND4L", "ND6")])                               # 10/13, 1 core
    assert "pcg_missing" not in c and "genes_missing" in c
    c, st = _codes([g for g in PCGS if g not in ("COX2", "COX3", "ND6")])                               # 10/13, 3 core
    assert "pcg_missing" in c and st == "suspect_incomplete"


# ---- MED-6: top-level status best / worst
def test_top_status_best_worst(tmp_path, monkeypatch):
    a = tmp_path / "a.fa"
    a.write_text(">m\n" + rnd(15000, 7) + "\n")
    b = tmp_path / "b.fa"
    b.write_text(">x\nACGTACGTAC\n")

    def fake_run(fasta, lengths, taxon, p, qp, wd, db):
        return {q: (geneqc.analyze(hits(q, PCGS, MOLL), L, taxon, p, qp, None) if L > 1000 else geneqc.SeqGenes()) for q, L in lengths.items()}

    monkeypatch.setattr(geneqc, "run", fake_run)
    monkeypatch.setattr(geneqc, "db_index", lambda db: None)
    files = [(str(a), "good"), (str(b), "empty")]
    doc, rc = qcrun.run_qc(files, tmp_path / "o1", taxon="Mollusca", db=str(tmp_path))
    assert doc["status_worst"] == "no_output" and doc["status_best"] == doc["status"] == doc["runs"]["good"]["status"]
    assert rc == verdict.EXIT[doc["status_best"]] and doc["exit_by"] == "best"
    doc2, rc2 = qcrun.run_qc(files, tmp_path / "o2", taxon="Mollusca", db=str(tmp_path), exit_by="worst")
    assert doc2["status"] == "no_output" and rc2 == verdict.EXIT["no_output"]
    tsv = (tmp_path / "o2" / "qc" / "qc.tsv").read_text()
    assert "#status\tno_output\tbest=" in tsv
    with pytest.raises(ValueError):
        qcrun.run_qc(files, tmp_path / "o3", exit_by="median")


# ---- MED-4 hint
def test_taxon_hint():
    def fe(cls, grp="Octocorallia", pid=92.0):
        return NS(cls=cls, genes=NS(best_group=grp, median_pident=pid))
    runs = {"a": (None, [fe("foreign"), fe("numt_like", "Other", 50.0)]), "b": (None, [fe("foreign", pid=91.0)])}
    h = qcrun._taxon_hint(runs, "Annelida", QP)
    assert len(h) == 1 and h[0].code == "taxon_mismatch_or_contamination" and h[0].value["best_group"] == "Octocorallia"
    assert h[0].value["n_seqs"] == 2
    assert qcrun._taxon_hint(runs, None, QP) == []
    runs["c"] = (None, [fe("mt_main")])
    assert qcrun._taxon_hint(runs, "Annelida", QP) == []                    # one tool found an in-taxon mt
    runs.pop("c")
    runs["b"] = (None, [fe("foreign", "Hexacorallia")])
    assert qcrun._taxon_hint(runs, "Annelida", QP) == []                    # groups disagree
    assert qcrun._taxon_hint({"a": (None, [fe("foreign", pid=70.0)])}, "Annelida", QP) == []
