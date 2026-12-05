"""S4 review fixes (REVIEW_mtasm_S4_opus.md M1-M4): defaults, low-copy protection, mutation-style unit tests."""
import random
from dataclasses import replace
import pytest
from mtasm.config import Params, preset
from mtasm.io.fastx import read_fastx, revcomp
from mtasm.sdbg.graph import assemble, build_sdbg
from mtasm.sdbg.spell import spell_unitig


def _circle_reads(rng, genome, n, rl=3000, extra=()):
    L = len(genome)
    out = []
    for _ in range(n):
        st = rng.randrange(L)
        r = (genome * 3)[st:st + rl]
        out.append(r if rng.random() < .5 else revcomp(r))
    return out + list(extra)


def _rand(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def _main(comps):
    # the mt component is the deepest one (5x nuclear background survives min_count at rel_min=0.05; mtid removes it, S5)
    return max(comps, key=lambda c: (max(c.sdbg.uts[u].depth for u in c.uids), c.total_len))


def _cyc(comps, lo, hi):
    return [c for c in comps if c.cyclic and lo <= c.total_len <= hi]


# ---------------------------------------------------------------- M1 defaults
def test_m1_defaults():
    p = Params()
    assert p.sync_delta == 0.10 and tuple(p.sdbg_ell) == (8, 16, 32)
    q = preset("HIFI_SPARSE")
    assert q.sync_delta == 0.25 and tuple(q.sdbg_ell) == (24, 48, 96)


# ---------------------------------------------------------------- M2 depth units
def test_m2_depth_from_graph_in_tuple_units():
    """The caller's (read) depth must not set min_count: it is ~1/P(tuple error-free) higher than tuple counts."""
    rng = random.Random(3)
    g = _rand(rng, 6000)
    reads = _circle_reads(rng, g, 80)
    p = Params(sdbg_ell=(8,))
    a = build_sdbg(reads, p)
    b = build_sdbg(reads, p, depth=500.0)       # absurd hint: would delete the genome if used as D
    assert b.min_count == a.min_count
    assert b.depth_est == a.depth_est
    assert 10 < a.depth_est < 80
    c = _main(assemble(reads, p, depth=500.0))
    assert c.cyclic


def test_m2_depth_top_is_in_bp():
    p = Params()
    n_top = max(p.sdbg_depth_top_min, round(p.sdbg_depth_top_bp * 2 / (p.sync_k - p.sync_s + 1) * p.sync_delta))
    assert 90 <= n_top <= 120
    rng = random.Random(4)
    reads = _circle_reads(rng, _rand(rng, 6000), 60)
    g = build_sdbg(reads, Params(sdbg_ell=(8,)))
    assert g.depth_top_n == max(30, round(8000 * 2 / 15 * 0.10))


# ---------------------------------------------------------------- M3 low-copy protection
def _two_rings(depth_ratio, rng):
    shared, x, y = _rand(rng, 1500), _rand(rng, 4000), _rand(rng, 3000)
    A, B = shared + x, shared + y
    nA = 70
    reads = _circle_reads(rng, A, nA) + _circle_reads(rng, B, max(2, round(nA * depth_ratio * len(B) / len(A))), rl=3000)
    return A, B, y, reads


def _kmers(s, k=31):
    ks = {s[i:i + k] for i in range(len(s) - k + 1)}
    return ks | {revcomp(x) for x in ks}


@pytest.mark.parametrize("ratio", [0.10, 0.18])
def test_m3_low_copy_ring_kept(ratio):
    rng = random.Random(11)
    A, B, y, reads = _two_rings(ratio, rng)
    comps = assemble(reads, Params())
    seqs = [spell_unitig(c.sdbg, u) or "" for c in comps for u in c.uids]
    covered = set()
    ky = _kmers(y)
    for s in seqs:
        covered |= {s[i:i + 31] for i in range(len(s) - 31 + 1)} & ky
    assert len(covered) / len(ky) > 0.45, "low-copy ring was deleted or cut away"
    # the shared region + both unique arms must stay in ONE component (not cut into linear shards)
    c = max(comps, key=lambda c: c.total_len)
    assert c.total_len >= len(y) + 1500 + 4000 - 200


def test_m3_rel_min_is_low():
    assert Params().rel_min <= 0.05


def test_m3_bubble_equal_length_removed_and_recorded():
    """SNV at ~12% of reads: equal-length bubble, weak < 0.2 strong -> removed; with bubble_rel=0 it stays."""
    rng = random.Random(21)
    g = _rand(rng, 6000)
    h = list(g)
    for pos in range(300, 5800, 400):      # 14 SNVs: enough that some hit a syncmer (sparse sketch)
        h[pos] = "A" if g[pos] != "A" else "C"
    h = "".join(h)
    reads = _circle_reads(rng, g, 70) + _circle_reads(rng, h, 9)
    p = Params(sdbg_ell=(8,))
    c = _main(assemble(reads, p))
    assert c.cyclic and c.n_unitigs == 1
    assert c.sdbg.removed_branches and c.sdbg.removed_branches[0]["kind"] == "bubble"
    c0 = _main(assemble(reads, replace(p, bubble_collapse_homologous=False, bubble_rel=0.0)))
    assert not (c0.cyclic and c0.n_unitigs == 1)


def test_m3_bubble_unequal_length_kept():
    """A 300 bp deletion haplotype (weak, 10%) is NOT a bubble of similar length: it must not be silently dropped."""
    rng = random.Random(22)
    g = _rand(rng, 6000)
    h = g[:3000] + g[3300:]
    reads = _circle_reads(rng, g, 70) + _circle_reads(rng, h, 8)
    c = _main(assemble(reads, Params(sdbg_ell=(8,))))
    assert not c.sdbg.removed_branches
    assert c.branches >= 1


# ---------------------------------------------------------------- M4 mutation-style unit tests
def test_m4_tip_removed():
    rng = random.Random(31)
    g = _rand(rng, 6000)
    tail = _rand(rng, 300)
    spurs = []
    for _ in range(5):
        st = 2000
        spurs.append(g[st:st + 1500] + tail)         # chimeric read ending in a shared random tail: low-count tip
    reads = _circle_reads(rng, g, 100) + spurs
    p = Params(sdbg_ell=(8,))
    c = _main(assemble(reads, p))
    assert c.cyclic and c.n_unitigs == 1
    for bad in (replace(p, tip_rel=0.0), replace(p, sdbg_rounds=0)):
        cb = _main(assemble(reads, bad))
        assert not (cb.cyclic and cb.n_unitigs == 1), "test cannot fail: tip removal switched off still gives the cycle"


def test_m4_simplify_needed_on_fixture_a(fixtures_dir):
    reads = [r.seq for r in read_fastx(fixtures_dir / "a" / "reads.fq")]
    mt = next(read_fastx(fixtures_dir / "a" / "molecules.fa")).seq
    ok = _main(assemble(reads, Params()))
    assert ok.cyclic and abs(ok.total_len - len(mt)) <= 0.01 * len(mt)
    off = _main(assemble(reads, Params(sdbg_rounds=0)))
    assert not (off.cyclic and abs(off.total_len - len(mt)) <= 0.01 * len(mt))


def test_m4_multiscale_needed():
    """A 700 bp exact direct repeat: ell=8 (about 0.6 kb) branches, the multi-scale refinement (ell=16) resolves it."""
    rng = random.Random(41)
    rep = _rand(rng, 700)
    g = _rand(rng, 1500) + rep + _rand(rng, 1800) + rep + _rand(rng, 1500)
    reads = _circle_reads(rng, g, 120, rl=3500)
    one = _main(assemble(reads, Params(sdbg_ell=(8,))))
    assert one.branches >= 1 and not one.cyclic
    ms = _main(assemble(reads, Params()))
    assert ms.cyclic and ms.n_unitigs == 1 and abs(ms.total_len - len(g)) <= 0.01 * len(g)
    assert ms.ell > 8


def _f_reads_mols(fixtures_dir):
    reads = [r.seq for r in read_fastx(fixtures_dir / "f" / "reads.fq")]
    mols = {m.name: len(m.seq) for m in read_fastx(fixtures_dir / "f" / "molecules.fa")}
    return reads, mols


def test_m4_fixture_f_four_rings_over_scales(fixtures_dir):
    """Each of the 4 rings (shared 1.2 kb control region) is a cycle (+-1%) at some ell of (8,16,32), with the default delta."""
    reads, mols = _f_reads_mols(fixtures_dir)
    p = Params()
    comps = []
    for ell in p.sdbg_ell:
        comps += build_sdbg(reads, p, ell=ell).components()
    for name, L in mols.items():
        assert _cyc(comps, 0.99 * L, 1.01 * L), f"{name} ({L} bp) is not a cycle at any ell"


def _rings(comps, L, tol=0.01):
    return [c for c in comps if c.cyclic and (1 - tol) * L <= c.total_len <= (1 + tol) * L]


def test_m4_fixture_f_four_rings_assemble(fixtures_dir):
    """F1: per-scale harvest. Each molecule gives exactly one ring (+-1%), all in one family (shared control region)."""
    reads, mols = _f_reads_mols(fixtures_dir)
    comps = assemble(reads, Params())
    fam = set()
    for name, L in mols.items():
        rs = _rings(comps, L)
        assert len(rs) == 1, f"{name} ({L} bp): {len(rs)} rings, cyclic lens {[c.total_len for c in comps if c.cyclic]}"
        fam.add(rs[0].family)
    assert len(fam) == 1, f"rings not in one family: {fam}"


def test_f1_harvest_switch_needed(fixtures_dir):
    reads, mols = _f_reads_mols(fixtures_dir)
    comps = assemble(reads, replace(Params(), sdbg_harvest=False))
    assert not all(len(_rings(comps, L)) == 1 for L in mols.values()), "test cannot fail: old behaviour also gives 4 rings"


def test_f1_fixture_j_plasmid_single_ring(fixtures_dir):
    reads = [r.seq for r in read_fastx(fixtures_dir / "j" / "reads.fq")]
    mols = {m.name: len(m.seq) for m in read_fastx(fixtures_dir / "j" / "molecules.fa")}
    comps = assemble(reads, Params())
    assert len(_rings(comps, mols["plasmid"])) == 1
    assert len(_rings(comps, mols["mt"])) == 1


# ---------------------------------------------------------------- F2 homology condition of the bubble rule
def _equal_arm_rings(rng, ratio=0.14):     # 0.10 (report) leaves the weak arm unlinked at l=8 (junction tuples < min_count): no bubble forms
    shared, x, y = _rand(rng, 1500), _rand(rng, 4000), _rand(rng, 4000)
    A, B = shared + x, shared + y
    reads = _circle_reads(rng, A, 70) + _circle_reads(rng, B, max(2, round(70 * ratio)))
    return y, reads


def _covered(comps, y):
    ky = {y[i:i + 31] for i in range(len(y) - 30)}      # single strand of the truth arm
    cov = set()
    for c in comps:
        for u in c.uids:
            s = spell_unitig(c.sdbg, u) or ""
            cov |= (_kmers(s) if s else set()) & ky
    return len(cov) / len(ky)


def _all_removed(comps):
    return [r for c in comps for r in c.removed_branches]


def test_f2_equal_length_nonhomologous_arm_kept():
    rng = random.Random(51)
    y, reads = _equal_arm_rings(rng)
    comps = assemble(reads, Params())
    assert not _all_removed(comps)
    assert _covered(comps, y) >= 0.95
    bad = assemble(reads, replace(Params(), bubble_min_shared=0.0))
    assert _all_removed(bad) or _covered(bad, y) < 0.95, "test cannot fail: homology condition off still keeps the arm"


# ---------------------------------------------------------------- F3 removed_branches follow the output component
def test_f3_removed_branches_reach_output_component():
    rng = random.Random(21)
    g = _rand(rng, 6000)
    h = list(g)
    for pos in range(300, 5800, 400):
        h[pos] = "A" if g[pos] != "A" else "C"
    reads = _circle_reads(rng, g, 70) + _circle_reads(rng, "".join(h), 9)
    c = _main(assemble(reads, Params()))
    assert c.removed_branches and c.removed_branches[0]["kind"] == "bubble"


# ---------------------------------------------------------------- S9 review A: homologous arms collapse at any depth ratio
def _snv_haplotype(rng, n_major=70, n_minor=26):
    g = _rand(rng, 6000)
    h = list(g)
    sites = list(range(300, 5800, 400))
    for pos in sites:
        h[pos] = "A" if g[pos] != "A" else "C"
    return g, sites, _circle_reads(rng, g, n_major) + _circle_reads(rng, "".join(h), n_minor)


def test_snv_haplotype_collapsed_and_reported():
    """A 27% SNV haplotype (arm depth ratio ~0.4) is one molecule: one ring, and the SNVs reach variants (freq 0.15-0.40)."""
    from mtasm.core import paths
    from mtasm.core.model import GeneHit
    from mtasm.sdbg import thread as th
    rng = random.Random(61)
    g, sites, reads = _snv_haplotype(rng)
    p = Params(sdbg_ell=(8,))
    comps = assemble(reads, p)
    rings = [c for c in comps if c.cyclic and c.n_unitigs == 1 and c.total_len > 5000]
    assert len(rings) == 1 and _all_removed(comps) and _all_removed(comps)[0]["reason"] == "homologous_collapse"
    old = assemble(reads, replace(p, bubble_collapse_homologous=False))
    assert not _all_removed(old), "mutation: the old ratio gate keeps this arm (the test would not fail without the rule)"
    cands, _ = paths.candidates_from_sdbg(th.thread_assembly(comps, p), p)
    c = max(cands, key=lambda x: x.length)
    rs = paths.replicons(cands, reads, p, genes={c.id: [GeneHit("COX1", c.id, 0, 300, 1, 100.0, 1.0, "fake")]})
    v = [x for r in rs.replicons for x in r.variants if x["type"] == "SNV"]
    assert len(v) >= 0.9 * len(sites) and all(0.15 <= x["freq"] <= 0.40 for x in v), [x["freq"] for x in v]


@pytest.mark.parametrize("n_minor", [10, 20, 31])      # arm depth ratio ~0.14 / 0.29 / 0.45
def test_indel_bubble_ratio_independent(n_minor):
    rng = random.Random(77)
    g = _rand(rng, 6000)
    h = g[:3000] + g[3003:]                              # 3 bp deletion haplotype (length-compatible indel arm)
    reads = _circle_reads(rng, g, 70) + _circle_reads(rng, h, n_minor)
    p = Params(sdbg_ell=(8,))
    c = _main(assemble(reads, p))
    assert c.cyclic and c.n_unitigs == 1 and c.removed_branches
    if n_minor >= 20:                                   # mutation: the old fixed ratio gate (0.2) keeps the arm
        c0 = _main(assemble(reads, replace(p, bubble_collapse_homologous=False)))
        assert not (c0.cyclic and c0.n_unitigs == 1)
