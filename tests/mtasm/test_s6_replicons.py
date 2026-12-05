"""S6: circularity evidence, replicons, heterogeneity, linear classes, repeat check (DESIGN 5.5 / 5.6, 10.1)."""
import random
from functools import lru_cache
from dataclasses import replace
import pytest
from mtasm.config import Params
from mtasm.core import circ, paths
from mtasm.core.model import PathCand
from mtasm.core.repcheck import repeat_check
from mtasm.io.fastx import read_fastx
from mtasm.sdbg.graph import assemble
from mtasm.sdbg.thread import thread_assembly

P = Params()
_DIR = {}


def _rand(n, seed=7):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _reads(fx, n):
    return [r.seq for r in read_fastx(fx / n / "reads.fq")]


def _mol(fx, n):
    return [(r.name, r.seq) for r in read_fastx(fx / n / "molecules.fa")]


def _truth_depth(fx, n):
    """Realised per-molecule depth from the read headers (mol=<id>)."""
    L = {k: len(s) for k, s in _mol(fx, n)}
    c = {}
    for r in read_fastx(fx / n / "reads.fq"):
        m = r.desc.split()[0].split("=")[1] if r.desc else ""
        c[m] = c.get(m, 0) + len(r.seq)
    return {k: c.get(k, 0) / L[k] for k in L}


_CACHE = {}


def _run(fx, n, p=P):
    """sDBG + threading + replicons on a fixture (cached for the default Params)."""
    key = (str(fx), n, p.hash())
    if key not in _CACHE:
        reads = _reads(fx, n)
        res = thread_assembly(assemble(reads, p), p)
        cands, unres = paths.candidates_from_sdbg(res, p)
        _CACHE[key] = (paths.replicons(cands, reads, p, unresolved=unres), cands)
    return _CACHE[key]


# ------------------------------------------------------------------------------------------------ circ unit
@pytest.mark.parametrize("copies", [1.59, 1.71, 2.0])
def test_tandem_period(copies):
    mono = _rand(5000)
    seq = (mono * 3)[: int(5000 * copies)]
    t = circ.tandem_cut(seq, P)
    assert t is not None and abs(t.period - 5000) <= 20
    cut, method, _ = circ.circularize(seq, P)
    assert method == "tandem" and abs(len(cut) - 5000) <= 20


def test_tandem_mutations():
    seq = (_rand(5000) * 2)[:6500]                       # 1.3 copies
    assert circ.tandem_cut(seq, P) is not None
    assert circ.tandem_cut(seq, replace(P, tandem_min_copies=1.5)) is None    # mutation: copies threshold bites
    assert circ.tandem_cut(_rand(6500, 9), P) is None                         # unrelated sequence


def test_terminal_overlap_and_mutation():
    core = _rand(6000)
    seq = core + core[:200]
    cut, method, _ = circ.circularize(seq, P)
    assert method == "overlap" and abs(len(cut) - 6000) <= 5
    assert circ.terminal_overlap(core + core[:30], P) is None                 # below overlap_min
    assert circ.terminal_overlap(seq, replace(P, overlap_min=300)) is None    # mutation: overlap_min bites
    assert circ.terminal_overlap(core + _rand(200, 3), P) is None


def test_low_complexity_overlap_rejected():
    core = _rand(6000)
    seq = "AC" * 100 + core + "AC" * 100
    assert circ.terminal_overlap(seq, P) is None
    assert circ.is_low_complexity("AC" * 100, P) and not circ.is_low_complexity(_rand(200), P)


def test_span_rotation_invariant(fixtures_dir):
    name, seq = _mol(fixtures_dir, "a")[0]
    reads = _reads(fixtures_dir, "a")
    pad = circ.pad_for(circ._reads_list(reads), P)
    out = []
    for rot in (0, 7311):
        s = seq[rot:] + seq[:rot]
        ext = circ.ext_seq(s, pad)
        pf = circ.map_reads({"x": ext}, reads, P)["x"]
        ev = circ.circ_evidence(s, pf, P, e1="graph", ext_len=len(ext))
        out.append(ev)
    assert all(e.circular == "yes" and not e.conflict for e in out)
    assert min(e.span_reads for e in out) >= 10
    assert abs(out[0].span_reads - out[1].span_reads) <= 0.3 * max(e.span_reads for e in out)


# ------------------------------------------------------------------------------------------------ replicons
def test_fixture_a(fixtures_dir):
    rs, _ = _run(fixtures_dir, "a")
    assert len(rs.replicons) == 1 and not rs.unassigned
    r = rs.replicons[0]
    assert r.verdict == "circle" and abs(r.best.length - len(_mol(fixtures_dir, "a")[0][1])) <= 60
    assert r.circ.circular == "yes" and r.circ.span_reads >= 10 and r.best.uniq_genes >= 13


def test_fixture_b_selects_resolved(fixtures_dir):
    rs, cands = _run(fixtures_dir, "b")
    truth = len(_mol(fixtures_dir, "b")[0][1])
    assert len(rs.replicons) == 1
    r = rs.replicons[0]
    assert abs(r.best.length - truth) <= 60 and r.best.kind == "resolved" and r.verdict == "circle"
    assert r.repcheck == "ok" and r.best.repeats


def test_fixture_c_tandem_contig(fixtures_dir):
    name, mt = _mol(fixtures_dir, "c")[0]
    contig = next(read_fastx(fixtures_dir / "c" / "contigs.fa")).seq
    cands = paths.candidates_from_contigs([("tandem", contig, 30.0)], P)
    assert len(cands) == 1 and cands[0].kind == "tandem" and abs(cands[0].length - len(mt)) <= 20
    rs = paths.replicons(cands, _reads(fixtures_dir, "c"), P)
    r = rs.replicons[0]
    assert r.verdict == "circle" and r.circ.method in ("tandem", "graph") and r.circ.span_reads >= 10
    # R6: 1.2 copies (< tandem_min_copies) is a ~3 kb terminal overlap, no longer capped at 999 bp: trimmed to one monomer
    short = paths.candidates_from_contigs([("t", contig[: int(len(mt) * 1.2)])], P)
    assert short[0].kind == "overlap" and abs(short[0].length - len(mt)) <= 20
    # mutation: less than one copy has no self overlap and stays linear
    part = paths.candidates_from_contigs([("t", contig[: int(len(mt) * 0.9)])], P)
    assert part[0].kind == "linear"


def test_select_best_tiebreak():
    a = PathCand(id="a", length=100, walk_support=1, uniq_genes=10)
    b = PathCand(id="b", length=100, walk_support=2, uniq_genes=5)
    assert paths.select_best([a, b]).id == "b"
    c = PathCand(id="c", length=100, walk_support=2, uniq_genes=5, dup_genes=1)
    assert paths.select_best([c, b]).id == "b"
    d = PathCand(id="d", length=100, walk_support=2, uniq_genes=8, dup_genes=0)
    assert paths.select_best([d, b]).id == "d"
    assert paths.select_best([]) is None


def test_fixture_f_three_rings_plus_minicircle(fixtures_dir):
    rs, _ = _run(fixtures_dir, "f")
    mols = _mol(fixtures_dir, "f")
    td = _truth_depth(fixtures_dir, "f")
    assert len(rs.replicons) == 4 and not rs.unassigned
    roles = sorted(r.role for r in rs.replicons)
    assert roles == ["minicircle", "mt", "mt", "mt"]
    assert all(r.verdict == "circle" for r in rs.replicons)
    dmax = max(td[k] for k in ("circ1", "circ2", "circ3"))
    for name, seq in mols:
        m = [r for r in rs.replicons if abs(r.best.length - len(seq)) <= 40]
        assert len(m) == 1, name
        assert abs(m[0].rel_copy - td[name] / dmax) <= 0.15 * td[name] / dmax, (name, m[0].rel_copy, td[name] / dmax)
    mini = next(r for r in rs.replicons if r.role == "minicircle")
    assert mini.best.uniq_genes == 0 and mini.shared_with


def test_fixture_f_minicircle_rule_mutation(fixtures_dir):
    """Shared length above the real 1200 bp control region: the gene-less ring can no longer be a minicircle."""
    p = replace(P, minicircle_shared_len=1500)
    rs, _ = _run(fixtures_dir, "f", p)
    assert len(rs.unassigned) == 1 and rs.unassigned[0].reason == "unassigned_circle"


def test_fixture_j_unassigned(fixtures_dir):
    rs, _ = _run(fixtures_dir, "j")
    assert len(rs.replicons) == 1 and len(rs.unassigned) == 1
    u = rs.unassigned[0]
    assert u.role == "unassigned_circle" and u.verdict == "excluded" and u.best.uniq_genes == 0


# ------------------------------------------------------------------------------------------------ hetero
def _ring(seq):
    return PathCand(id="m", seq=seq, length=len(seq), kind="ring", source="sdbg")


def test_hetero_fixture_g(fixtures_dir):
    import simulate
    truth = simulate.fixture("g", 1)["molecules"][0]["variants"]
    seq = _mol(fixtures_dir, "g")[0][1]
    rs = paths.replicons([_ring(seq)], _reads(fixtures_dir, "g"), P)
    r = rs.replicons[0]
    assert r.verdict == "circle" and r.best.seq == seq             # main ring unchanged (majority allele = reference)
    snv = [v for v in r.variants if v["type"] == "SNV"]
    assert sorted(v["pos"] for v in snv) == truth["snv_pos"]
    assert all(abs(v["freq"] - 0.20) <= 0.07 for v in snv)
    dels = [v for v in r.variants if v["type"] == "DEL"]
    assert len(dels) == 1 and abs(dels[0]["pos"] - truth["del"][0]) <= 15 and abs(dels[0]["len"] - 300) <= 15
    assert len(r.isoforms) == 1 and abs(len(r.isoforms[0].seq) - (len(seq) - 300)) <= 15
    # mutations: thresholds bite
    r2 = paths.replicons([_ring(seq)], _reads(fixtures_dir, "g"), replace(P, het_min=0.3)).replicons[0]
    assert not [v for v in r2.variants if v["type"] == "SNV"]
    r3 = paths.replicons([_ring(seq)], _reads(fixtures_dir, "g"), replace(P, sv_isoform_freq=0.5)).replicons[0]
    assert not r3.isoforms


def test_sv_015_variant_not_isoform(fixtures_dir):
    """S6-1: sv_isoform_freq stays 0.20; a 0.15 deletion is reported in variants but is not an isoform."""
    seq = _mol(fixtures_dir, "g")[0][1]
    r = paths.replicons([_ring(seq)], _reads(fixtures_dir, "g"), replace(P, sv_isoform_freq=0.30)).replicons[0]
    assert [v for v in r.variants if v["type"] == "DEL"] and not r.isoforms
    assert Params().sv_isoform_freq == 0.20


def test_majority_allele_flip(fixtures_dir):
    """Assembled sequence carries the minority base at a SNV: it is corrected to the majority and the other allele reported."""
    seq = _mol(fixtures_dir, "g")[0][1]
    pos = 2000
    wrong = seq[:pos] + ("A" if seq[pos] != "A" else "C") + seq[pos + 1:]
    r = paths.replicons([_ring(wrong)], _reads(fixtures_dir, "g"), P).replicons[0]
    assert r.best.seq[pos] == seq[pos]
    assert not any(v["pos"] == pos and v["type"] == "SNV" for v in r.variants)    # the majority allele is the reference


# ------------------------------------------------------------------------------------------------ linear
def test_fixture_h_linear_not_ring(fixtures_dir):
    name, seq = _mol(fixtures_dir, "h")[0]
    cands = paths.candidates_from_contigs([("lin", seq, 30.0)], P)
    # the 200 bp TIR is a terminal overlap, but the molecule is linear: reads do not span the junction
    rs = paths.replicons(cands, _reads(fixtures_dir, "h"), P)
    allr = rs.replicons + rs.linears
    assert len(allr) == 1
    r = allr[0]
    assert r.verdict != "circle" and r.circ.circular != "yes"
    if cands[0].kind == "linear":
        assert r.reason == "linear_molecule"
    # sDBG route
    rs2, _ = _run(fixtures_dir, "h")
    assert all(r.verdict != "circle" for r in rs2.replicons)
    assert any(r.reason == "linear_molecule" for r in rs2.linears)


def test_linear_mutation_end_pileup(fixtures_dir):
    rs, _ = _run(fixtures_dir, "h")
    assert any(r.reason == "linear_molecule" for r in rs.linears)
    p = replace(P, end_pileup_min=10_000)
    reads = _reads(fixtures_dir, "h")
    res = thread_assembly(assemble(reads, p), p)
    cands, _u = paths.candidates_from_sdbg(res, p)
    rs2 = paths.replicons(cands, reads, p)
    assert not any(r.reason == "linear_molecule" for r in rs2.linears)


def test_fixture_e_broken_and_no_reads(fixtures_dir):
    import simulate
    fx = simulate.fixture("e", 1)
    s, gap = fx["molecules"][0]["seq"], fx["notes"]["gap"]
    lin = s[gap[1]:] + s[:gap[0]]
    cands = paths.candidates_from_contigs([("e", lin)], P)
    rs = paths.replicons(cands, _reads(fixtures_dir, "e"), P)
    assert len(rs.linears) == 1 and rs.linears[0].reason == "broken" and rs.linears[0].verdict == "partial"
    rs0 = paths.replicons(paths.candidates_from_contigs([("e", lin)], P), None, P)
    assert rs0.linears[0].reason == "linear_or_broken"


# ------------------------------------------------------------------------------------------------ repcheck
def test_repcheck_unit_statuses():
    assert repeat_check(1000, [], None, P).status == "none"
    assert repeat_check(1000, [(100, 300)], None, P).status == "unchecked"
    assert repeat_check(1000, [(100, 300)], [], P).status == "unresolved"


def test_repcheck_fixture_b_conflict(fixtures_dir):
    rs, cands = _run(fixtures_dir, "b")
    c = next(c for c in cands if c.kind == "resolved")
    reads = _reads(fixtures_dir, "b")
    assert rs.replicons[0].repcheck == "ok"
    # shorten the first repeat copy by 100 bp (as if the assembler collapsed 100 bp) and re-run the check
    (s0, e0) = c.repeats[0]
    cut = s0 + 800
    seq = c.seq[:cut] + c.seq[cut + 100:]
    reps = []
    for (s, e) in c.repeats:
        if s <= cut < e:
            e -= 100
        elif s > cut:
            s, e = s - 100, e - 100
        reps.append((s, e))
    bad = PathCand(id="bad", seq=seq, length=len(seq), kind="resolved", repeats=reps, source="sdbg")
    r = paths.replicons([bad], reads, P, genes={"bad": c.genes}).replicons[0]
    assert r.repcheck == "conflict" and r.verdict == "partial" and r.reason == "repeat_conflict"
    # mutations: thresholds above the 100 bp error make it pass
    r2 = paths.replicons([bad], reads, replace(P, repcheck_abs=300, repcheck_rel=0.5), genes={"bad": c.genes}).replicons[0]
    assert r2.repcheck == "ok"
