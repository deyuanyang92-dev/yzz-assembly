"""mtasm qc steps 1-2 (DESIGN_asmqc 10): pure functions, structure, gene vote, verdict, CLI smoke. No diamond needed (hits are built by hand)."""
import random
import shutil
import pytest

from mtasm.config import Params, preset
from mtasm.core import decide, polish
from mtasm.qc import geneqc, inputs, readqc, refcmp, structqc, verdict
from mtasm.qc.params import QcParams

PCGS = ["ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6"]
QP = QcParams()
P = preset("HIFI")


def rnd(n, seed=1):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def hits(q, genes, lineage, pident=80.0, acc="NC_1.1", start=100, step=1000):
    out = []
    for i, g in enumerate(genes):
        s = start + i * step
        out.append(geneqc.GHit(q, g, acc, pident, s, s + 600, 1, 1.0, 300.0, lineage, 5, 0, False))
    return out


def ev(name, length, hs, taxon, declared="circular", seq=None):
    g = geneqc.analyze(hs, length, taxon, P, QP, None)
    s = structqc.analyze(seq if seq is not None else rnd(length, 7), P, QP)
    return verdict.SeqEv("t", name, length, declared, g, s)


def clean(*evs, depth=30.0):
    """Steps 3-4: reads_checked=True means every graded sequence carries a ReadEv; a clean one (deep, junction spanned)."""
    for e in evs:
        e.reads = readqc.ReadEv(topology_declared=e.declared, band="normal", depth_median=depth, depth_min=int(depth) // 2,
                                span_reads=10, topology_reads="circular")
        e.depth = depth
    return evs[0]


MOLL = ["Metazoa", "Mollusca", "Gastropoda"]
OCT = ["Metazoa", "Cnidaria", "Octocorallia"]


# ---- step 1: refactors keep behaviour
def test_numt_like_rules():
    p = Params()
    assert decide.numt_like(0.9, 0, 0.05, p, 15000) is False            # dense genes
    assert decide.numt_like(0.1, 12000, 0.05, p, 15000) is True          # sparse, long flank, low depth
    assert decide.numt_like(0.1, 12000, 0.9, p, 15000) is False          # depth veto
    assert decide.numt_like(0.1, 12000, None, p, 15000) is False         # strict: unknown depth never qualifies


def test_vote_edits_empty():
    assert polish.vote_edits("ACGT" * 100, [], Params()) == []


# ---- refcmp
@pytest.mark.skipif(shutil.which("minimap2") is None and not __import__("os").path.exists(refcmp._mm()), reason="minimap2")
def test_refcmp_rotation_revcomp(tmp_path):
    s = rnd(6000, 3)
    rot = s[2500:] + s[:2500]
    rc = rot[::-1].translate(str.maketrans("ACGT", "TGCA"))
    r = refcmp.compare(rc, s, str(tmp_path))
    assert r["nt_identity"] > 0.99 and r["len_delta"] == 0 and r["ref_cov"] > 0.99


# ---- structure
def test_overlap_untrimmed():
    b = rnd(15000, 11)
    e = structqc.analyze(b + b[:251], P, QP)
    assert e.overlap and e.overlap >= 250 and e.trimmed_length == 15000 and not e.concatemer


def test_concatemer():
    b = rnd(9000, 12)
    assert structqc.analyze(b + b, P, QP).concatemer


def test_clean_circle_is_clean():
    e = structqc.analyze(rnd(15000, 13), P, QP)
    assert not e.concatemer and not e.overlap


# ---- gene vote
def test_foreign_vote():
    e = ev("a", 17000, hits("a", PCGS, OCT), "Annelida")
    assert e.genes.foreign
    r = verdict.judge_run([e], P, QP, "Annelida")
    assert r["status"] == "suspect_foreign"


def test_single_gene_misvote_not_foreign():
    hs = hits("a", PCGS[:10], MOLL) + hits("a", ["ND6"], OCT, start=20000)[:0] + hits("a", ["ND6"], OCT, start=11000)
    e = ev("a", 15000, hs, "Mollusca")
    assert not e.genes.foreign


def test_taxon_unchecked_and_pass_cap():
    e = ev("a", 15000, hits("a", PCGS, MOLL), None)
    r = verdict.judge_run([e], P, QP, None)
    codes = {x.code for x in r["reasons"]}
    assert "taxon_unchecked" in codes and "read_qc_unchecked" in codes
    assert r["status"] == "unverified"            # no reads: never pass


def test_frameshift_warning_only():
    hs = hits("a", PCGS, MOLL)
    hs[2].stops = 1
    e = clean(ev("a", 15000, hs, "Mollusca"))
    r = verdict.judge_run([e], P, QP, "Mollusca", reads_checked=True)
    assert r["status"] == "pass_with_warnings"
    assert "frameshift_or_stop" in {x.code for x in r["reasons"]}


def test_pcg_missing_incomplete():
    e = clean(ev("a", 15000, hits("a", PCGS[:5], MOLL), "Mollusca"))
    r = verdict.judge_run([e], P, QP, "Mollusca", reads_checked=True)
    assert r["status"] == "suspect_incomplete"


def test_pass_with_reads_flag():
    e = ev("a", 15000, hits("a", PCGS, MOLL), "Mollusca")
    assert verdict.judge_run([e], P, QP, "Mollusca", reads_checked=True)["status"] == "unverified"     # flag without a ReadEv: unchecked
    clean(e)
    assert verdict.judge_run([e], P, QP, "Mollusca", reads_checked=True)["status"] == "pass"


# ---- aggregation / classes
def test_extra_numt_like_dominant():
    main = ev("m", 15000, hits("m", PCGS, MOLL), "Mollusca")
    n1 = ev("n1", 60000, hits("n1", PCGS[:3], MOLL, pident=70.0), "Mollusca")
    n2 = ev("n2", 60000, hits("n2", PCGS[:3], MOLL, pident=70.0), "Mollusca")
    clean(main)
    clean(n1, n2, depth=1.0)                                      # NUMT depth ratio needs read depth (strict numt_like)
    r = verdict.judge_run([main, n1, n2], P, QP, "Mollusca", reads_checked=True)
    codes = {x.code for x in r["reasons"]}
    assert "extra_sequences" in codes and "extra_sequences_dominant" in codes
    assert r["recommended"] == ["m"] and r["status"] == "pass_with_warnings"


def test_no_output():
    assert verdict.judge_run([], P, QP, None)["status"] == "no_output"
    short = ev("s", 500, [], None)
    assert verdict.judge_run([short], P, QP, None)["status"] == "no_output"
    assert verdict.EXIT["no_output"] == 4 and verdict.EXIT["unverified"] == 2 and verdict.EXIT["pass"] == 0


def test_verdict_priority_lists_both():
    b = rnd(15000, 21)
    e = ev("a", 15251, hits("a", PCGS, OCT), "Annelida", seq=b + b[:251])
    r = verdict.judge_run([e], P, QP, "Annelida")
    assert r["status"] == "suspect_foreign"
    assert {"foreign", "overlap_untrimmed"} <= {x.code for x in e.reasons}


def test_ref_never_gates():
    e = ev("a", 15000, hits("a", PCGS, MOLL), "Mollusca")
    e.ref = {"ref_cov": 0.3, "cand_cov": 0.3, "nt_identity": 0.5, "len_delta": -9000, "max_unaligned": 8000}
    clean(e)
    r = verdict.judge_run([e], P, QP, "Mollusca", reads_checked=True)
    assert r["status"] in ("pass", "pass_with_warnings")


# ---- inputs
def test_parse_topology():
    assert inputs.parse_topology("x circular=yes") == "circular"
    assert inputs.parse_topology("x topology=circular") == "circular"
    assert inputs.parse_topology("x linear") == "linear"
    assert inputs.parse_topology("x circular=no") == "linear"
    assert inputs.parse_topology("x", "/a/final_mitogenome.fasta") == "circular"
    assert inputs.parse_topology("x") == "unknown"


# ---- masked rescue + CLI smoke (diamond monkeypatched)
def test_rescue_adds_only_missing(tmp_path, monkeypatch):
    fa = tmp_path / "c.fa"
    fa.write_text(">a\n" + rnd(15000, 5) + "\n")
    calls = []

    def fake(fasta, p, db, wd):
        calls.append(str(fasta))
        gn = PCGS[:10] if len(calls) == 1 else PCGS[10:11] + ["COX1"]
        return [[ "a", f"NC_1.1|{g}|5|Metazoa;Mollusca", "80", "200", str(100 + i * 1000), str(700 + i * 1000), "1", "200", "200", "1e-50", "300", "", ""]
                for i, g in enumerate(gn)]

    monkeypatch.setattr(geneqc, "run_diamond_rows", fake)
    out = geneqc.run(str(fa), {"a": 15000}, "Mollusca", P, QP, tmp_path, tmp_path)
    assert len(calls) == 2 and len(out["a"].pcg) == 11
    assert out["a"].dup == []


def test_cli_no_db(tmp_path, capsys):
    from mtasm import cli
    fa = tmp_path / "x.fa"
    fa.write_text(">a\nACGT\n")
    try:
        rc = cli.main(["qc", "--fasta", str(fa), "--db", str(tmp_path / "nodb"), "-o", str(tmp_path / "o")])
    except SystemExit as e:
        rc = e.code
    assert rc not in (0, None)
