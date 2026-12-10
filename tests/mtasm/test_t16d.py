"""t16d low-coverage fixes LC1-LC5 (rootcause/lowcov/FIX_SPEC_t16d.txt): F1 block, F2 read-walking, F3 flye --meta source,
F4 exhausted sample (no E3, automatic weak retry), F5 per-site indel support and consensus_frameshift."""
import json
import random
import shutil
from dataclasses import replace
from types import SimpleNamespace

import pytest

from mtasm import pipeline as pl
from mtasm.config import Params
from mtasm.core import arbitrate as arb, circ
from mtasm.model import PathCand
from mtasm.reads import recruit as rc, sample as smp, seed as sd

P = Params()
need_mm2 = pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not found")


def _paf(**kw):
    d = dict(qname="r", qlen=10000, qstart=0, qend=10000, strand="+", tname="u", tlen=17000, tstart=5000, tend=15000,
             nmatch=9900, alen=10000, mapq=60, tags={"dv": 0.01})
    d.update(kw)
    return SimpleNamespace(**d, identity=d["nmatch"] / d["alen"], qcov=(d["qend"] - d["qstart"]) / d["qlen"])


def _rand(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


# ------------------------------------------------------------------------------------------------ F1 (LC1)
def test_f1_block_is_min_of_query_and_target_span():
    # the PAF alen (chaining estimate) says 1080, but only 240 bp of the bait are covered: reject
    a = _paf(qstart=0, qend=1100, qlen=1100, tstart=0, tend=240, tlen=17000, alen=1080, nmatch=1070)
    assert not rc.passes(a, 17000, P)
    b = _paf(qstart=0, qend=1300, qlen=1300, tstart=0, tend=1300, tlen=17000, alen=1300, nmatch=1290)
    assert rc.passes(b, 17000, P)


# ------------------------------------------------------------------------------------------------ F2 (LC2)
def test_want_walk_trigger():
    q = Params()
    assert not rc._want_walk(None, 1000, 30.0, 30.0, replace(q, recruit_walk_rounds=0))       # off
    assert not rc._want_walk(None, 1000, 30.0, 30.0, q)                                        # nobait: no bait but deep -> no walk
    assert rc._want_walk(None, 1000, 50.0, 3.0, q) is True                                     # no bait, shallow locally
    assert rc._want_walk(None, 1000, 5.0, 5.0, q) is True
    s = replace(q, recruit_walk_trigger="spec")                                                 # legacy t16d OR rule
    assert rc._want_walk(None, 1000, 30.0, 30.0, s)
    assert rc._want_walk(None, 1000, 50.0, 3.0, s) is True


def test_want_walk_nobait_needs_no_next_bait(tmp_path, monkeypatch):
    # integ_r1: under "nobait" a non-empty next sDBG bait never triggers walking, even if it does not grow
    q = replace(Params(), recruit_walk_trigger="nobait")
    nxt = tmp_path / "n.fa"
    nxt.write_text(">n\nACGT\n")
    monkeypatch.setattr(rc, "seed_nonredundant", lambda f: 900)
    assert not rc._want_walk(str(nxt), 1000, 3.0, 3.0, q)                                      # bait exists (<= 1.2x), shallow
    assert rc._want_walk(str(nxt), 1000, 3.0, 3.0, replace(q, recruit_walk_trigger="spec"))


def test_want_walk_short_stuck_fragment(tmp_path, monkeypatch):
    # integ_r1 default "short": a stagnant bait walks only while the largest bait so far is < recruit_walk_short_bp
    q = Params()
    assert q.recruit_walk_trigger == "short" and q.recruit_walk_short_bp == 8000
    nxt = tmp_path / "n.fa"
    nxt.write_text(">n\nACGT\n")
    size = {"v": 1428}
    monkeypatch.setattr(rc, "seed_nonredundant", lambda f: size["v"])
    assert rc._want_walk(str(nxt), 1327, 16.8, 3.0, q)                     # spike 3x: 1.3 kb bait stuck -> walk
    assert rc._want_walk(str(nxt), 1327, 30.0, 30.0, q)                    # deep too: depth is irrelevant for a stuck fragment
    size["v"] = 15235
    assert not rc._want_walk(str(nxt), 13552, 6.6, 6.0, q)                 # ERR14209174: near-full 13.5 kb bait -> no walk
    size["v"] = 14224
    assert not rc._want_walk(str(nxt), 13052, 70.0, 77.0, q)               # ERR13725951_4g
    size["v"] = 6000
    assert not rc._want_walk(str(nxt), 6863, 11.4, 7.0, q, best=9228)      # q22 5x round 2: an earlier bait was >= 8 kb
    size["v"] = 4000
    assert not rc._want_walk(str(nxt), 2000, 5.0, 5.0, q)                  # growing (> 1.2x) -> keep the sDBG bait
    assert not rc._want_walk(None, 1000, 30.0, 30.0, q)                    # no bait but deep -> no walk (clause a)


@need_mm2
def test_walk_runaway_guard_keeps_previous_round(tmp_path):
    g = _rand(20000, 11)
    reads = [("r0", g[0:5000]), ("r1", g[3000:8000]), ("r2", g[6000:11000])]
    fq = tmp_path / "reads.fq"
    fq.write_text("".join(f"@{n}\n{s}\n+\n{'I' * len(s)}\n" for n, s in reads))
    bait = tmp_path / "bait.fa"
    bait.write_text(f">s\n{g[:2000]}\n")
    q = replace(Params(), threads=2, recruit_walk_max_bp=1)
    res = rc.recruit(str(fq), str(bait), q, tmp_path / "w", check=lambda f: (False, None))
    names = {l[1:].strip() for i, l in enumerate(open(res.rec_fq)) if i % 4 == 0}
    assert names == {"r0"} and res.n_reads == 1 and res.walk_rounds == 0
    assert res.round_log[-1].get("walk_stop") == "runaway"


@need_mm2
def test_f2_walk_recruits_chain_and_growth_path_unchanged(tmp_path):
    g = _rand(20000, 11)
    seed = g[:2000]
    reads = [("r0", g[0:5000]), ("r1", g[3000:8000]), ("r2", g[6000:11000]), ("x", _rand(5000, 99))]
    fq = tmp_path / "reads.fq"
    fq.write_text("".join(f"@{n}\n{s}\n+\n{'I' * len(s)}\n" for n, s in reads))
    bait = tmp_path / "bait.fa"
    bait.write_text(f">s\n{seed}\n")
    q = replace(Params(), threads=2)
    res = rc.recruit(str(fq), str(bait), q, tmp_path / "w", check=lambda f: (False, None))
    names = {l[1:].strip() for i, l in enumerate(open(res.rec_fq)) if i % 4 == 0}
    assert names == {"r0", "r1", "r2"}
    assert 1 <= res.walk_rounds <= 2 and any(r.get("walk") for r in res.round_log)
    # normal growth: the next sDBG bait grows > 1.2 x and the depth is high -> no walking, rounds follow the sDBG baits
    big = tmp_path / "big.fa"
    big.write_text(f">b\n{g[:12000]}\n")
    calls = []

    def check(f):
        calls.append(f)
        return False, (str(big) if len(calls) == 1 else None)
    q2 = replace(q, recruit_walk_depth=0.0)
    res2 = rc.recruit(str(fq), str(bait), q2, tmp_path / "w2", check=check)
    assert res2.walk_rounds == 0 and not any(r.get("walk") for r in res2.round_log[:1])
    assert res2.round_log[1]["bait_bp"] == 12000                                                 # second round used the sDBG bait


# ------------------------------------------------------------------------------------------------ F3 (LC3)
def test_f3_flye_meta_source_only_at_low_depth(tmp_path, monkeypatch):
    seen = []
    ring = _rand(3000, 5)

    def fake_run_flye(rec_fq, p, wd, extra=()):
        seen.append(tuple(extra))
        wd.mkdir(parents=True, exist_ok=True)
        (wd / "assembly.fasta").write_text(f">contig_1\n{ring}\n")
        (wd / "assembly_info.txt").write_text("#seq_name\tlength\tcov.\tcirc.\n"
                                              f"contig_1\t3000\t5\t{'Y' if extra else 'N'}\n")
    from mtasm.asm import flye as fl
    monkeypatch.setattr(fl, "run_flye", fake_run_flye)
    from mtasm import tools as tl
    monkeypatch.setattr(tl, "find", lambda name: "/bin/" + name)
    q = replace(Params(), arb_sources="flye", screen_min=1000)
    out, missing = arb.gather([], "r.fq", None, q, tmp_path / "a")
    assert [c.source for c in out] == ["flye"] and seen == [()]
    seen.clear()
    out, missing = arb.gather([], "r.fq", None, q, tmp_path / "b", low_depth=True)
    assert sorted(c.source for c in out) == ["flye", "flyem"] and seen == [(), arb.FLYE_META_ARGS]
    fm = [c for c in out if c.source == "flyem"][0]
    assert fm.kind == "overlap" and "--min-overlap" in arb.FLYE_META_ARGS and "--meta" in arb.FLYE_META_ARGS


# ------------------------------------------------------------------------------------------------ F4 (LC4)
def _fake_sample(frac):
    def fake(paths, outdir, p, max_bases=None, force=False, salt=smp.DEFAULT_SALT):
        lim = p.max_input_bases if max_bases is None else max_bases
        return {"est_bases": 10_000_000, "exact": True, "limit": lim, "seed": p.seed, "salt": salt, "frac": frac,
                "path": str(paths[0]), "sampled": True}
    return fake


def test_f4_exhausted_sample_no_e3_and_weak_retry(tmp_path, monkeypatch):
    assert pl._next_limit(Params(), {"limit": 1_000_000_000, "frac": 0.998}) == 0
    assert pl._next_limit(Params(), {"limit": 1_000_000_000, "frac": 0.5}) > 0
    fq = tmp_path / "r.fq"
    fq.write_text("".join(f"@r{i}\n{'ACGT' * 15}\n+\n{'I' * 60}\n" for i in range(20)))
    n = {"esc": 0, "seen": []}
    monkeypatch.setattr(smp, "sample", _fake_sample(0.998))

    def fake_seed(reads, p, wd, mode="syncasm", final=True, fallback=True):
        n["seen"].append((final, fallback, p.seed_foreign_retry))
        r = sd.SeedResult()
        r.status = "foreign_only"
        return r
    monkeypatch.setattr(sd, "seed", fake_seed)
    orig = pl._escalate_seed

    def counted(*a, **k):
        n["esc"] += 1
        return orig(*a, **k)
    monkeypatch.setattr(pl, "_escalate_seed", counted)
    assert Params().seed_foreign_retry is False                                                    # global default unchanged
    pl.run_reads([str(fq)], tmp_path / "out", Params(taxon="Annelida"), annotate="fast")
    assert n["esc"] == 0 and n["seen"] == [(True, True, True)]
    # a real sample (frac < 0.95): the base round is not final and gets no automatic retry
    n.update(esc=0, seen=[])
    monkeypatch.setattr(smp, "sample", _fake_sample(0.4))
    pl.run_reads([str(fq)], tmp_path / "out2", Params(taxon="Annelida"), annotate="fast")
    assert n["seen"][0] == (False, True, False) and n["esc"] == 1


def test_f4_seed_calls_weak_retry_when_flagged(tmp_path, monkeypatch):
    """seed.py: foreign_only strong seeds + seed_foreign_retry -> _weak_after_foreign is called."""
    import inspect
    src = inspect.getsource(sd)
    assert "if not (p.seed_foreign_retry and retry):" in src and "_weak_after_foreign(" in src


# ------------------------------------------------------------------------------------------------ F5 (LC5)
def test_f5_rank_indel_bad_after_demote_before_frame():
    a = arb.Metric(id="a", source="seed", length=1, circular=True, kind="overlap", pcg=13, frame_warn=["ND2", "ND5"])
    b = arb.Metric(id="b", source="flye", length=1, circular=True, kind="overlap", pcg=13, frame_warn=["ND2"], indel_bad=1)
    assert arb.rank_key(a, P) > arb.rank_key(b, P)                       # unsupported indel outranks one more frame warning
    c = arb.Metric(id="c", source="flye", length=1, circular=True, kind="overlap", pcg=12, frame_warn=[])
    assert arb.rank_key(b, P) > arb.rank_key(c, P)                       # PCG count still first
    d = replace(a, demote=1)
    assert arb.rank_key(b, P) > arb.rank_key(d, P)                       # demote before indel_bad


def test_f5_consensus_frameshift():
    rows = [{"frame_warn": ["ND2", "ND5"]}, {"frame_warn": ["ND2"]}, {"frame_warn": ["ND2", "COX1"], "veto": []},
            {"frame_warn": [], "veto": ["junk"]}]
    assert arb.consensus_frameshift(rows) == ["ND2"]
    assert arb.consensus_frameshift([{"frame_warn": ["ND2"]}, {"frame_warn": []}]) == []
    assert arb.consensus_frameshift([{"legacy_sdbg_only": True}]) == []


def test_f5_site_window_homopolymer():
    x = "ACGT" + "CCCCC" + "TGCA"
    lo, hi = arb._site_window(x, 9, "+", "C")              # +C at the end of the C run -> whole run +- 2
    assert lo <= 2 and hi >= 11
    lo2, hi2 = arb._site_window(x, 5, "-", "C")
    assert lo2 <= 2 and hi2 >= 11


def test_f5_support_counts():
    reads = [(0, 100, []), (0, 100, [(50, 50)]), (40, 100, []), (60, 100, [])]
    assert arb._support(reads, 45, 55, 100, False) == (3, 2)           # read 4 does not span
    circ_reads = [(150, 250, [])]                                       # ext coordinates (L = 100)
    assert arb._support(circ_reads, 45, 55, 100, True) == (0, 0)
    assert arb._support(circ_reads, 60, 70, 100, True) == (1, 1)       # 160..170 in ext


@need_mm2
def test_f5_unsupported_insertion_penalised(tmp_path):
    g = _rand(6000, 21)
    i = g.find("CCC", 2500)
    good = g
    bad = g[:i] + "C" + g[i:]                                           # +C in a homopolymer
    q = replace(Params(), threads=2)
    rng = random.Random(3)
    reads = []
    for k in range(20):
        s = rng.randint(0, 2000)
        reads.append((f"r{k}", g[s:s + 4000]))
    ms = []
    for cid, seq in (("good1", good), ("good2", good), ("bad", bad)):
        pf = circ.map_reads({cid: seq}, reads, q, workdir=tmp_path)[cid]
        m = arb.Metric(id=cid, source="flye", length=len(seq), circular=False, kind="linear", seq=seq, pcg=13)
        m._reads = arb._read_indels(pf)
        ms.append(m)
    sites = arb.indel_support(ms, q, tmp_path / "ind")
    by = {m.id: m for m in ms}
    assert by["bad"].indel_bad >= 1 and by["good1"].indel_bad == 0 and by["good2"].indel_bad == 0
    assert sites["bad"][0]["op"] == "-" or sites["bad"][0]["op"] == "+"
    order = sorted(ms, key=lambda m: arb.rank_key(m, q), reverse=True)
    assert order[-1].id == "bad"


# ------------------------------------------------------------------------------------------------ LC3b (low-depth consistency)
def test_lc3b_end_overhang_reads_consistent_only_in_low_depth_mode(tmp_path, monkeypatch):
    """A read running off the end of a linear (partial) candidate is not a misjoin: counted consistent when end_ok."""
    L = 13000
    pafs = [_paf(qname="in", qlen=8000, qstart=0, qend=8000, tlen=L, tstart=2000, tend=10000),        # contained
            _paf(qname="left", qlen=9000, qstart=4000, qend=9000, tlen=L, tstart=0, tend=5000),        # runs off left end
            _paf(qname="right", qlen=9000, qstart=0, qend=5000, tlen=L, tstart=8000, tend=13000),      # runs off right end
            _paf(qname="mid", qlen=9000, qstart=0, qend=4000, tlen=L, tstart=4000, tend=8000)]         # clipped inside
    monkeypatch.setattr(arb.pl, "polish", lambda seq, *_a, **_k: (seq, {}))
    monkeypatch.setattr(arb.circ, "_reads_list", lambda r: [])
    monkeypatch.setattr(arb.circ, "map_reads", lambda refs, *_a, **_k: {"c": pafs})
    monkeypatch.setattr(arb.pl, "vote_edits_cov", lambda *_a, **_k: ([],))
    monkeypatch.setattr(arb, "_read_indels", lambda pf: [])
    c = PathCand(id="x", source="flyem", seq="A" * L, length=L, kind="linear")
    m0 = arb.evaluate(c, [], P, tmp_path / "a")
    m1 = arb.evaluate(c, [], P, tmp_path / "b", end_ok=True)
    assert m0.consist == pytest.approx(0.25) and "inconsistent" in arb.veto(m0, P)
    assert m1.consist == pytest.approx(0.75)            # the interior clip still counts against the candidate


def _lc5_metrics(tmp_path, cands, reads, q):
    ms = []
    for cid, seq in cands:
        pf = circ.map_reads({cid: seq}, reads, q, workdir=tmp_path)[cid]
        m = arb.Metric(id=cid, source="flye", length=len(seq), circular=False, kind="linear", seq=seq, pcg=13)
        m._reads = arb._read_indels(pf)
        ms.append(m)
    return ms


@need_mm2
def test_lc5_noisy_site_no_candidate_penalised(tmp_path):
    """Reads split three ways at a homopolymer (as in a read-noisy AT repeat): no version is supported, nobody is bad."""
    g = _rand(6000, 21)
    i = g.find("CCC", 2500)
    alts = [g, g[:i] + "C" + g[i:], g[:i] + g[i + 1:]]
    q = replace(Params(), threads=2)
    rng = random.Random(5)
    reads = []
    for k in range(21):
        s = rng.randint(0, 2000)
        reads.append((f"r{k}", alts[k % 3][s:s + 4000]))
    ms = _lc5_metrics(tmp_path, [("a", alts[0]), ("b", alts[1])], reads, q)
    arb.indel_support(ms, q, tmp_path / "ind")
    assert [m.indel_bad for m in ms] == [0, 0]


@need_mm2
def test_lc5_unsupported_insertion_penalised_against_revcomp_alternative(tmp_path):
    from mtasm.io.fastx import revcomp
    g = _rand(6000, 21)
    i = g.find("CCC", 2500)
    q = replace(Params(), threads=2)
    rng = random.Random(3)
    reads = [(f"r{k}", g[s:s + 4000]) for k, s in enumerate(rng.randint(0, 2000) for _ in range(20))]
    ms = _lc5_metrics(tmp_path, [("good", revcomp(g)), ("bad", g[:i] + "C" + g[i:])], reads, q)
    sites = arb.indel_support(ms, q, tmp_path / "ind")
    by = {m.id: m for m in ms}
    assert by["bad"].indel_bad >= 1 and by["good"].indel_bad == 0
    assert sites["bad"][0]["alt"] == "good" and sites["bad"][0]["alt_agree"] >= 0.5 * sites["bad"][0]["alt_span"]


# ------------------------------------------------------------------------------------------------ integ_r1 indel_cds
def test_cds_frameshift_site():
    iv = [(1988, 3692)]
    assert arb.cds_frameshift(2337, "G", iv)                    # 1 bp inside a PCG: frame-breaking
    assert not arb.cds_frameshift(2337, "GTA", iv)              # in-frame codon indel
    assert not arb.cds_frameshift(6607, "TATAT", iv)            # outside every PCG (non-coding STR)
    assert not arb.cds_frameshift(2337, "G", None)


def test_rank_cds_indel_before_noncoding_indel():
    # q22 10x (integ_r1): seed has an unsupported +C in ND5, flye an unsupported TATAT in a non-coding STR, both indel_bad 1
    base = dict(veto=[], pcg=13, demote=0, indel_bad=1, frame_warn=["ND2", "ND5"], span=6, consist=1.0, edits_kb=0.0)
    seed = dict(base, id="arb1_seed_x", source="seed", indel_cds=1)
    flye = dict(base, id="arb2_flye_y", source="flye", indel_cds=0, span=12)
    q = Params()
    assert max([seed, flye], key=lambda m: arb.rank_key(m, q))["source"] == "flye"
    old = replace(q, arb_indel_cds_first=False)                  # t16d ranking: the source order breaks the tie
    assert max([seed, flye], key=lambda m: arb.rank_key(m, old))["source"] == "seed"
