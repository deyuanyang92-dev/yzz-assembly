"""mtasm qc steps 3-4 (DESIGN_asmqc 3, 5, 6.3, 10): read evidence (readqc) on synthetic alignments, verdict with reads, the
>=2-class fail rule, run summary, sub-stage resume and the pipeline qc hook. Diamond is never called (geneqc.run is faked)."""
import random
import shutil

import pytest

from mtasm.config import preset
from mtasm.core import circ
from mtasm.export import qchook
from mtasm.io.paf import Paf
from mtasm.qc import geneqc, readqc, structqc, verdict
from mtasm.qc import run as qcrun
from mtasm.qc.params import QcParams

PCGS = ["ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6"]
QP = QcParams()
P = preset("HIFI")
MOLL = ["Metazoa", "Mollusca", "Gastropoda"]
PAD = 3000


def rnd(n, seed=1):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def hits(q, genes, lineage, pident=80.0, start=100, step=1000):
    return [geneqc.GHit(q, g, "NC_1.1", pident, start + i * step, start + i * step + 600, 1, 1.0, 300.0, lineage, 5, 0, False)
            for i, g in enumerate(genes)]


def aln(name, tstart, cs_ops, L, lead=0, trail=0):
    """One read alignment on ext_seq(seq, PAD). cs_ops: list of ('=', n) | ('+', seq) | ('-', seq)."""
    t, q, cs = tstart, 0, ""
    for op, a in cs_ops:
        if op == "=":
            t, q, cs = t + a, q + a, cs + f":{a}"
        elif op == "+":
            q, cs = q + len(a), cs + "+" + a.lower()
        else:
            t, cs = t + len(a), cs + "-" + a.lower()
    alen = max(t - tstart, q)
    return Paf(name, q + lead + trail, lead, lead + q, "+", "s", L + PAD, tstart, t, alen, alen, 60, {"cs": cs})


def tiled(L, n=40, rl=4000, seed=3, circular=True, skip=None):
    """n exact reads tiled around a circle (wrap reads go into the ext copy); skip(start) -> True drops a read."""
    r = random.Random(seed)
    out = []
    for i in range(n):
        s = r.randrange(0, L if circular else L - rl)
        if skip and skip(s):
            continue
        out.append(aln(f"r{i}", s, [("=", rl)], L))
    return out


def judge(seq, pafs, declared="circular", genes=None):
    L = len(seq)
    g = geneqc.analyze(genes if genes is not None else hits("q", PCGS, MOLL), L, "Mollusca", P, QP, None)
    e = verdict.SeqEv("t", "s", L, declared, g, structqc.analyze(seq, P, QP))
    e.reads = readqc.analyze(seq, declared, pafs, L + PAD, g.hits, P, QP)
    e.depth = e.reads.depth_median
    res = verdict.judge_run([e], P, QP, "Mollusca", reads_checked=True)
    return res, e


def codes(res):
    return {r.code for r in res["reasons"]}


# ---- readqc: indels
def test_indel_cluster_insertion():
    L, seq = 15000, rnd(15000, 11)
    ins = rnd(443, 5)
    pafs = tiled(L, 60, skip=lambda s: s <= 4808 < s + 4000)
    pafs += [aln(f"i{k}", 4808 - 2000 - 10 * k, [("=", 2000 + 10 * k), ("+", ins), ("=", 2000)], L) for k in range(10)]
    res, e = judge(seq, pafs)
    c = [x for x in e.reads.indel_clusters if x["call"] == "misassembly"]
    assert c and c[0]["kind"] == "ins" and c[0]["len"] == 443 and abs(c[0]["pos"] - 4809) <= 10
    assert e.reads.corrected_length == L + 443
    assert "indel_cluster" in codes(res) and res["status"] == "suspect_misassembly"
    assert res["summary"]["corrected_length"] == L + 443


def test_indel_cluster_repeat_exempt():
    unit = "ACGTTGCAGGATCCAT"                     # 16-bp tandem repeat, 30 copies
    seq = rnd(7000, 2) + unit * 30 + rnd(7520, 3)
    L = len(seq)
    pos = 7000 + 16 * 10
    pafs = tiled(L, 90, skip=lambda s: s <= pos < s + 4000)
    pafs += [aln(f"v{k}", pos - 2000, [("=", 2000), ("-", unit * 2), ("=", 2000)], L) for k in range(8)]     # -32 bp
    pafs += [aln(f"w{k}", pos - 1900 - k, [("=", 4000)], L) for k in range(6)]                           # reference allele
    res, e = judge(seq, pafs)
    c = [x for x in e.reads.indel_clusters if x["kind"] == "del"]
    assert c and c[0]["tandem"] and c[0]["call"] == "repeat_length_variable"
    assert "repeat_length_variable" in codes(res) and "indel_cluster" not in codes(res)


def test_indel_low_depth_skipped():
    L, seq = 15000, rnd(15000, 11)
    pafs = [aln(f"r{i}", (i * 3700) % L, [("=", 4000)], L) for i in range(4)]       # ~1x
    pafs += [aln(f"i{k}", 2000, [("=", 2000), ("+", rnd(443, 5)), ("=", 2000)], L) for k in range(2)]
    res, e = judge(seq, pafs)
    assert e.reads.band == "none" and e.reads.indel_clusters == []
    assert "unchecked_low_depth" in codes(res) and res["status"] == "unverified"


# ---- readqc: junction / linear ends / gaps / breakpoints
def test_junction_unsupported():
    L, seq = 15000, rnd(15000, 11)
    pafs = [aln(f"r{i}", 50 + (i * 337) % (L - 4100), [("=", 4000)], L) for i in range(60)]       # nothing crosses L
    res, e = judge(seq, pafs)
    assert e.reads.span_reads == 0 and "circular_unsupported" in codes(res)
    assert res["status"] == "suspect_incomplete"                  # DESIGN 3.4: circular_unsupported -> suspect_incomplete
    ok, e2 = judge(seq, tiled(L, 60))
    assert e2.reads.span_reads >= 2 and "circular_unsupported" not in codes(ok)


def test_linear_itr_accepted():
    L, rl = 15000, 3000
    core = rnd(L - 2 * 600, 21)
    itr = rnd(600, 22)
    rc = itr[::-1].translate(str.maketrans("ACGT", "TGCA"))
    seq = itr + core + rc
    pafs = [aln(f"l{i}", 0, [("=", rl)], L) for i in range(8)] + [aln(f"r{i}", L - rl, [("=", rl)], L) for i in range(8)]
    pafs += [aln(f"m{i}", 300 + (i * 211) % (L - rl - 600), [("=", rl)], L) for i in range(60)]
    res, e = judge(seq, pafs, declared="linear")
    assert e.reads.topology_reads == "linear_molecule"
    cs = codes(res)
    assert ("linear_topology" in cs) or ("linear_no_itr" in cs)
    assert res["status"] == "pass_with_warnings"


def test_linear_broken():
    L, seq = 15000, rnd(15000, 31)
    pafs = [aln(f"m{i}", 200 + (i * 211) % (L - 4400), [("=", 4000)], L) for i in range(60)]
    pafs += [aln(f"x{i}", 2000 + i, [("=", 3000)], L, lead=1500) for i in range(6)]            # unrelated filler
    pafs += [aln(f"b{i}", L - 2500 + i * 5, [("=", 2500)], L, trail=2000) for i in range(6)]     # run off the right end
    res, e = judge(seq, pafs, declared="linear")
    assert e.reads.linear["call"] == "linear_broken" and "right" in e.reads.linear["broken_ends"]
    assert "linear_broken" in codes(res) and res["status"] == "suspect_incomplete"


def test_zero_gap():
    L, seq = 15000, rnd(15000, 11)
    pafs = tiled(L, 80, skip=lambda s: (s <= 7000 < s + 4000) or (s <= 7200 < s + 4000) or (s < 7200 and s + 4000 > 7000))
    res, e = judge(seq, pafs)
    assert e.reads.zero_gaps and "zero_cov_gap" in codes(res)
    assert res["status"] == "suspect_incomplete"


def test_breakpoint():
    L, seq = 15000, rnd(15000, 11)
    pafs = tiled(L, 90)
    pafs += [aln(f"c{i}", 9000 + i * 3, [("=", 2000)], L, trail=1500) for i in range(12)]          # chimeric join at ~11000
    res, e = judge(seq, pafs)
    assert any(b["side"] == "R" and abs(b["pos"] - 11000) <= 40 for b in e.reads.breakpoints)
    assert "breakpoint" in codes(res) and res["status"] == "suspect_misassembly"


def test_frameshift_with_reads():
    L, seq = 15000, rnd(15000, 11)
    hs = hits("q", PCGS, MOLL)
    cox1 = next(h for h in hs if h.gene == "COX1")
    x = cox1.qstart + 100                                         # 1-based inside COX1
    pafs = [aln(f"d{i}", x - 1 - 2000 + i * 7, [("=", 2000 - i * 7), ("-", seq[x - 1]), ("=", 2000)], L) for i in range(30)]
    pafs += tiled(L, 30, skip=lambda s: s <= x < s + 4000)
    res, e = judge(seq, pafs, genes=hs)
    assert any(f["gene"] == "COX1" and f["delta"] == -1 for f in e.reads.frame_edits)
    assert "consensus_frameshift" in codes(res)


def test_frameshift_compensating_edits_grouped():
    """+1 +1 +1 within frame_group bp in one PCG restores the frame: no consensus_frameshift; the same edits spread far apart are flagged."""
    L, seq = 15000, rnd(15000, 11)
    hs = hits("q", PCGS, MOLL)
    cox1 = next(h for h in hs if h.gene == "COX1")

    def run(offs):
        x = cox1.qstart + 100
        ops, prev = [("=", 2000)], 0
        for o in offs:
            if o > prev:
                ops.append(("=", o - prev))
            ops.append(("+", "A"))
            prev = o
        ops.append(("=", 2000))
        pafs = [aln(f"i{i}", x - 1 - 2000, ops, L) for i in range(30)]
        pafs += tiled(L, 30, skip=lambda s: s <= x + max(offs) and x < s + 4000)
        return judge(seq, pafs, genes=hs)

    res, e = run([0, 3, 20])
    assert e.reads.frame_edits == [] and "consensus_frameshift" not in codes(res)
    res, e = run([0, 200, 400])
    assert len(e.reads.frame_edits) == 3 and "consensus_frameshift" in codes(res)


def test_uncrossed_join():
    """Reads end (unclipped) on both sides of an internal point, none crosses it: two molecule ends joined -> uncrossed_join; a clean
    circle has none."""
    L, seq = 15000, rnd(15000, 11)
    j = 6000
    pafs = [a for a in tiled(L, 90) if not (a.tstart < j - 50 and a.tend > j + 50) and not (a.tend > L and a.tend - L > j - 50)]
    pafs += [aln(f"l{i}", j - 3000 + i * 10, [("=", 3000 - i * 10)], L) for i in range(8)]      # end exactly at j
    pafs += [aln(f"r{i}", j, [("=", 2500 + i * 10)], L) for i in range(8)]                       # start exactly at j
    res, e = judge(seq, pafs)
    assert any(abs(u["pos"] - j) <= 5 for u in e.reads.uncrossed), e.reads.uncrossed
    assert "uncrossed_join" in codes(res) and res["status"] == "suspect_misassembly"
    res, e = judge(seq, tiled(L, 90))
    assert e.reads.uncrossed == [] and "uncrossed_join" not in codes(res)
    # same uncrossed point but read ends scattered (a dip, not two molecule ends): not reported
    pafs = [a for a in tiled(L, 90) if not (a.tstart < j - 50 and a.tend > j + 50) and not (a.tend > L and a.tend - L > j - 50)]
    pafs += [aln(f"l{i}", j - 3000, [("=", 3000 - i * 30)], L) for i in range(8)]
    pafs += [aln(f"r{i}", j + i * 30, [("=", 2500)], L) for i in range(8)]
    res, e = judge(seq, pafs)
    assert e.reads.uncrossed == [] and "uncrossed_join" not in codes(res)


# ---- verdict
def test_no_reads_cap():
    L, seq = 15000, rnd(15000, 11)
    g = geneqc.analyze(hits("q", PCGS, MOLL), L, "Mollusca", P, QP, None)
    e = verdict.SeqEv("t", "s", L, "circular", g, structqc.analyze(seq, P, QP))
    res = verdict.judge_run([e], P, QP, "Mollusca", reads_checked=False)
    assert "read_qc_unchecked" in codes(res) and res["status"] == "unverified"
    ok, _ = judge(seq, tiled(L, 60))
    assert ok["status"] == "pass" and ok["summary"]["main"] == "s" and ok["summary"]["main_depth"] >= 10


def test_verdict_priority_fail_rule():
    """Fatal reasons from >=2 evidence classes (here T: pcg_missing + R: zero_cov_gap) -> fail; one class only -> suspect."""
    L, seq = 15000, rnd(15000, 11)
    few = hits("q", PCGS[:9], MOLL)                               # 4 PCGs missing (T, incomplete)
    pafs = tiled(L, 80, skip=lambda s: s < 7200 and s + 4000 > 7000)
    res, e = judge(seq, pafs, genes=few)
    cs = codes(res)
    assert "pcg_missing" in cs and "zero_cov_gap" in cs and "multiple_fatal" in cs and res["status"] == "fail"
    one, _ = judge(seq, tiled(L, 80), genes=few)
    assert one["status"] == "suspect_incomplete" and "multiple_fatal" not in codes(one)


# ---- run level: real minimap2 + sample + resume
def _fake_genes(monkeypatch):
    def fake_run(fasta, lengths, taxon, p, qp, wd, db):
        return {q: (geneqc.analyze(hits(q, PCGS, MOLL), L, taxon, p, qp, None) if L > 1000 else geneqc.SeqGenes()) for q, L in lengths.items()}
    monkeypatch.setattr(geneqc, "run", fake_run)
    monkeypatch.setattr(geneqc, "db_index", lambda db: None)


def _reads(path, seq, n=120, rl=4000, seed=9):
    r = random.Random(seed)
    L = len(seq)
    dbl = seq + seq
    with open(path, "w") as fh:
        for i in range(n):
            s = r.randrange(L)
            fh.write(f">r{i}\n{dbl[s:s + rl]}\n")


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 needed")
def test_run_aggregation_and_resume(tmp_path, monkeypatch):
    _fake_genes(monkeypatch)
    seq = rnd(15000, 11)
    good = tmp_path / "good.fa"
    good.write_text(">g circular=yes\n" + seq + "\n")
    bad = tmp_path / "bad.fa"                                      # 443-bp insertion not in the reads
    bad.write_text(">b circular=yes\n" + seq[:4808] + rnd(443, 5) + seq[4808:] + "\n")
    rd = tmp_path / "reads.fa"
    _reads(rd, seq)
    files = [(str(good), "good"), (str(bad), "bad")]
    doc, rc = qcrun.run_qc(files, tmp_path / "o", taxon="Mollusca", db=str(tmp_path), reads=[str(rd)], threads=2)
    assert doc["reads"]["checked"] and doc["reads"]["median_depth_main"]["good"] >= 20
    assert doc["runs"]["good"]["status"] == "pass", doc["runs"]["good"]
    rb = doc["runs"]["bad"]
    assert rb["status"] == "suspect_misassembly" and {"indel_cluster"} <= {x["code"] for x in rb["reasons"]}
    assert rb["summary"]["corrected_length"] == 15000
    assert doc["status_best"] == "pass" and doc["status_worst"] == "suspect_misassembly" and rc == 0
    assert all(v == "computed" for v in doc["resume"]["stages"].values())
    assert not (tmp_path / "o" / "qc" / "stages" / "sample" / "buckets").exists()
    tsv = (tmp_path / "o" / "qc" / "qc.tsv").read_text()
    assert "del443@" in tsv                                       # assembly carries 443 bp the reads lack
    # resume: every stage reused, same verdict; a changed QcParams group recomputes only its stages
    doc2, _ = qcrun.run_qc(files, tmp_path / "o", taxon="Mollusca", db=str(tmp_path), reads=[str(rd)], threads=2, resume=True)
    assert set(doc2["resume"]["stages"].values()) == {"reused"}
    assert {l: r["status"] for l, r in doc2["runs"].items()} == {l: r["status"] for l, r in doc["runs"].items()}
    qp = QcParams(overlap_min=60)
    doc3, _ = qcrun.run_qc(files, tmp_path / "o", taxon="Mollusca", db=str(tmp_path), reads=[str(rd)], threads=2, resume=True, qp=qp)
    st = doc3["resume"]["stages"]
    assert st["struct"] == "computed" and st["genes"] == "reused" and st["map_good_A_L0"] == "reused"
    # no reads: capped at unverified
    doc4, rc4 = qcrun.run_qc(files[:1], tmp_path / "o4", taxon="Mollusca", db=str(tmp_path))
    assert doc4["status"] == "unverified" and rc4 == 2 and not doc4["reads"]["checked"]


def test_qchook_records(tmp_path, monkeypatch):
    seq = rnd(15000, 11)
    res = {"replicons": [{"verdict": "circle", "seq": seq, "reason": "", "id": "c1"},
                         {"verdict": "partial", "seq": rnd(3000, 4), "reason": "linear_molecule", "id": "c2"},
                         {"verdict": "partial", "seq": rnd(2000, 6), "reason": "end_unresolved", "id": "c3"}]}
    recs = qchook.replicon_records(res, "X")
    assert [h for h, _ in recs] == ["X_mt_circle_1 circular=yes", "X_mtDNA_contig", "X_mt_linear circular=no"]
    seen = {}

    def fake_run_qc(files, outdir, **kw):
        seen.update(kw)
        return {"status": "pass", "runs": {"X": {"reasons": [], "summary": {"main": "X_mt_circle_1"}}}, "reads": {"checked": True}}, 0

    monkeypatch.setattr(qcrun, "run_qc", fake_run_qc)
    st = {"status": "complete", "evidence": {}}
    (tmp_path / "in.fq").write_text("@r\nACGT\n+\nIIII\n")
    qchook.run(tmp_path, "X", P, res, st, reads=[str(tmp_path / "in.fq"), str(tmp_path / "gone.fq")])
    assert st["qc_status"] == "pass" and st["status"] == "complete" and st["evidence"]["qc"]["main"] == "X_mt_circle_1"
    assert seen["reads"] == [str(tmp_path / "in.fq")]             # missing read file dropped (warning), no crash

    def boom(*a, **k):
        raise RuntimeError("x")

    monkeypatch.setattr(qcrun, "run_qc", boom)
    st2 = {"status": "complete", "evidence": {}}
    qchook.run(tmp_path, "X", P, res, st2)
    assert st2["qc_status"] == "error" and st2["status"] == "complete"
    st3 = {"evidence": {}}
    qchook.run(tmp_path, "X", P, {"replicons": []}, st3)
    assert st3["qc_status"] == "no_output"


def test_low_depth_checks_not_silent():
    """H1 (REVIEW_asmqc34): at 5 <= median < 10 a junction with no spanning read, a zero-coverage gap and a two-molecule-end join are
    never a silent pass: each gives an unverified *_unchecked_depth reason and qc records skipped_checks."""
    L, seq = 15000, rnd(15000, 11)
    # 7x, no read crosses the junction
    res, e = judge(seq, [aln(f"r{i}", 50 + (i * 337) % (L - 4100), [("=", 4000)], L) for i in range(24)])
    assert 5 <= e.depth < 10 and e.reads.span_reads == 0
    assert res["status"] == "unverified" and "circular_unchecked_depth" in codes(res)
    assert any("circular_unsupported" in s for s in e.reads.skipped_checks)
    # 6x, 7000-7200 not covered
    res, e = judge(seq, tiled(L, 30, skip=lambda s: (s < 7200 and s + 4000 > 7000)))
    assert 5 <= e.depth < 10 and e.reads.span_reads >= 2 and e.reads.zero_gaps == []
    assert res["status"] == "unverified" and codes(res) == {"gap_unchecked_depth"}
    assert any(s.startswith("zero_cov_gap") for s in e.reads.skipped_checks)
    # 6x, two molecule ends joined at 6000: 4 reads end there, 4 start there, none crosses
    j = 6000
    base = [a for a in tiled(L, 30) if not (a.tstart < j - 50 and a.tend > j + 50) and not (a.tend > L and a.tend - L > j - 50)]
    pafs = base + [aln(f"l{i}", j - 3000 + i * 10, [("=", 3000 - i * 10)], L) for i in range(4)] + \
        [aln(f"r{i}", j, [("=", 2500 + i * 10)], L) for i in range(4)]
    res, e = judge(seq, pafs)
    assert 5 <= e.depth < 10 and res["status"] == "unverified" and codes(res) == {"join_unchecked_depth"}
    # 7x with reads through the junction: judged normally, no unchecked_depth reason for it
    res, e = judge(seq, tiled(L, 26, seed=5))
    assert 5 <= e.depth < 10 and e.reads.span_reads >= 2
    assert not codes(res) & {"circular_unchecked_depth", "join_unchecked_depth", "circular_unsupported"}
    # >= 10x: unchanged (fatal codes, no unchecked_depth)
    res, e = judge(seq, [aln(f"r{i}", 50 + (i * 337) % (L - 4100), [("=", 4000)], L) for i in range(30)])
    assert e.depth >= 10 and "circular_unsupported" in codes(res) and not codes(res) & set(verdict.UNCHECKED_DEPTH)


def test_qc_after_run_and_unstaged(tmp_path, monkeypatch):
    """M1 / M2 (REVIEW_asmqc34): qc runs after the pipeline from the CLI on the user's read files; pipeline.py never calls it, and no
    cached pipeline stage depends on qc code (qc/* is unstaged)."""
    import json
    from pathlib import Path
    from mtasm import provenance
    root = Path(provenance.PKG)
    src = (root / "pipeline.py").read_text()
    assert "qchook" not in src and "qc=" not in src
    files = provenance._all_files(root)
    for f in files:
        if not provenance._unstaged(f):
            assert not any(x.startswith("qc/") for x in provenance._imports(root, f, set(files))), f
    assert all(not f.startswith("qc/") for fs in provenance.stage_code_files().values() for f in fs)
    seen = {}

    def fake_run_qc(files, outdir, **kw):
        seen.update(kw)
        return {"status": "unverified", "runs": {"X": {"reasons": [], "summary": {}}}, "reads": {"checked": True, "source": kw["reads"]}}, 2

    monkeypatch.setattr(qcrun, "run_qc", fake_run_qc)
    assert qchook.after_run(tmp_path, P, reads=[]) is None                       # not a run dir
    (tmp_path / "work" / "core").mkdir(parents=True)
    (tmp_path / "work" / "core" / "result.json").write_text(json.dumps({"replicons": [{"verdict": "circle", "seq": rnd(15000, 1),
                                                                                        "reason": "", "id": "c1"}]}))
    (tmp_path / "status.json").write_text(json.dumps({"status": "error", "prefix": "X", "evidence": {}}))
    assert qchook.after_run(tmp_path, P, reads=[]) is None                       # failed run: no qc
    (tmp_path / "status.json").write_text(json.dumps({"status": "complete", "prefix": "X", "evidence": {}, "export": {}}))
    rd = tmp_path / "raw.fq"
    rd.write_text("@r\\nACGT\\n+\\nIIII\\n")
    ev = qchook.after_run(tmp_path, P, reads=[str(rd)], resume=True)
    st = json.loads((tmp_path / "status.json").read_text())
    assert ev["status"] == "unverified" and st["qc_status"] == "unverified" and st["status"] == "complete"
    assert seen["reads"] == [str(rd)] and seen["resume"] is True and st["evidence"]["qc"]["reads_source"] == [str(rd)]
