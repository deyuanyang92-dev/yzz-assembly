"""Repeat span (DESIGN_repeat_span_opus.md): lowcx masking, deserts, median spanning-read fill, repeat_unspanned downgrade.
Unit tests run always; the simulation tests (random 17 kb base + synthetic repeat, sim.py of the design) are marked slow."""
import random
import numpy as np
import pytest
from mtasm.config import Params, STAGE_OWN_FIELDS
from mtasm.sdbg import bridge
from mtasm.sdbg.syncmer import sketch_many

_COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(_COMP)[::-1]


def rnd_seq(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def at_repeat(n, rnd):
    """Littorina-like mixed (GTAT)n / (AT)n / (ATAC)n blocks (sim.py kind 'at'); returns the block list."""
    u, L = [], 0
    while L < n:
        m = rnd.choice(["GTAT"] * 3 + ["AT"] * 2 + ["ATAC"]) * rnd.randint(4, 20)
        u.append(m)
        L += len(m)
    return u


def mini_repeat(n, rnd):
    """120 bp unit minisatellite, 2 % divergence between copies (sim.py kind 'mini')."""
    unit = "".join(rnd.choice("ACGT") for _ in range(120))
    u, L = [], 0
    while L < n:
        m = "".join(c if rnd.random() > 0.02 else rnd.choice("ACGT") for c in unit)
        u.append(m)
        L += len(m)
    return u


def simulate(kind, rlen, depth, rmean, jit, seed, base_len=17000, rs=3500):
    """sim.py on a random base: (truth, reads). jit > 0: per-molecule repeat length ~ N(len, jit*len) by block add/drop."""
    rnd = random.Random(seed)
    base = rnd_seq(base_len, seed + 1)
    b0 = (at_repeat if kind == "at" else mini_repeat)(rlen, rnd)
    r0 = "".join(b0)
    truth = base[:rs] + r0 + base[rs:]

    def mol():
        if jit <= 0:
            return truth
        tgt = max(40, int(rnd.gauss(len(r0), jit * len(r0))))
        b = list(b0)
        while sum(map(len, b)) > tgt and len(b) > 2:
            b.pop(rnd.randrange(1, len(b) - 1))
        while sum(map(len, b)) < tgt:
            i = rnd.randrange(1, len(b) - 1) if len(b) > 2 else 1
            b.insert(i, b[i - 1])
        return base[:rs] + "".join(b) + base[rs:]

    def err(s):
        o = []
        for c in s:
            x = rnd.random()
            if x < 0.0005:
                continue
            if x < 0.001:
                o.append(c)
                o.append(rnd.choice("ACGT"))
                continue
            if x < 0.002:
                o.append(rnd.choice("ACGT"))
                continue
            o.append(c)
        return "".join(o)

    reads = []
    for _ in range(int(depth * len(truth) / rmean)):
        m = mol()
        L = len(m)
        rl = int(min(L - 1, max(1000, rnd.lognormvariate(0, 0.3) * rmean)))
        st = rnd.randrange(L)
        s = (m + m)[st:st + rl]
        if rnd.random() < 0.5:
            s = rc(s)
        reads.append(err(s))
    return truth, reads


def ring_lengths(results):
    from mtasm.sdbg.spell import spell_unitig
    out = []
    for r in results:
        if r.status not in bridge.RING or getattr(r, "repeat_unspanned", False):
            continue
        s = getattr(r, "fill_seq", None) or (spell_unitig(r.comp.sdbg, r.comp.uids[0]) if r.status == "ring" else r.seq)
        out.append(len(s))
    return sorted(out)


def run(reads, mode):
    from mtasm.sdbg import graph as sg, thread as th
    p = Params()
    p.repeat_mask = mode
    res = th.thread_assembly(sg.assemble(reads, p), p)
    return bridge.rescue(res, reads, p)


# ------------------------------------------------------------------------------------------------ unit tests
def test_lowcx_criterion():
    p = Params()
    assert bridge.n_distinct_3mers("AT" * 12 + "A") == 2
    assert bridge.n_distinct_3mers("GTAT" * 6 + "G") == 4
    assert bridge.n_distinct_3mers("ACGTTGCAAGCTTCGAGGTCATCCA") > p.lowcx_max_3mers
    r = random.Random(3)
    kms = ["".join(r.choice("ACGT") for _ in range(25)) for _ in range(300)]
    kms += ["".join(r.choice(u) for _ in range(25)) for u in ("AT", "GTA", "AC") for _ in range(50)]
    kms += [(u * 13)[:25] for u in ("GTAT", "ATAC", "AT", "GTATAT", "ACG")]
    seq = "".join(kms)
    fl = bridge.lowcx_flags(seq, np.arange(0, len(seq), 25), 25, p.lowcx_max_3mers)
    ref = np.array([bridge.n_distinct_3mers(k) <= p.lowcx_max_3mers for k in kms])
    assert (fl == ref).all() and ref.any() and (~ref).any()
    flr = bridge.lowcx_flags("".join(rc(k) for k in kms), np.arange(0, len(seq), 25), 25, p.lowcx_max_3mers)
    assert (flr == fl).all()                            # strand symmetric


def test_mask_lowcx_stats_and_hashes():
    p = Params()
    rnd = random.Random(5)
    rep = "".join(at_repeat(800, rnd))
    s = rnd_seq(3000, 7) + rep + rnd_seq(3000, 8)
    reads = [s, rc(s), s[1000:6000]]
    sk = sketch_many(reads, p.sync_k, p.sync_s, p.sync_delta)
    low = bridge.lowcx_hashes(reads, sk, p)
    sk2, st = bridge.mask_lowcx(reads, sk, p)
    assert st["lowcx_hashes"] == len(low) > 0 and st["masked_hashes"] == len(low) and st["tandem_hashes"] == 0
    assert 0 < st["masked_frac"] < 1            # syncmers are dense inside a lowcx run
    arr = np.fromiter(low, dtype=np.uint64)
    assert all(not np.isin(a["hash"], arr).any() for a in sk2)
    assert sum(map(len, sk2)) < sum(map(len, sk))
    # no lowcx anywhere: nothing masked, sketches unchanged
    q = [rnd_seq(4000, 11)]
    skq = sketch_many(q, p.sync_k, p.sync_s, p.sync_delta)
    skq2, stq = bridge.mask_lowcx(q, skq, p)
    assert stq["masked_hashes"] == 0 and stq["masked_frac"] == 0 and len(skq2[0]) == len(skq[0])


def test_find_deserts_linear_and_ring():
    p = Params()
    rnd = random.Random(9)
    rep = "".join(at_repeat(1000, rnd))
    a, b = rnd_seq(5000, 1), rnd_seq(5000, 2)
    seq = a + rep + b
    d = bridge.find_deserts(seq, p, circular=False)
    assert len(d) == 1
    lo, hi = d[0]
    assert abs(lo - len(a)) <= 40 and abs(hi - (len(a) + len(rep))) <= 40
    assert bridge.find_deserts(a + b, p, circular=False) == []
    short = a + "".join(at_repeat(40, rnd)) + b       # below repfill_min_len: no desert
    assert all(h - l >= p.repfill_min_len for l, h in bridge.find_deserts(short, p, circular=False))
    # on a ring the desert may cross the origin: reported with hi > len(seq)
    rot = seq[len(a) + 500:] + seq[:len(a) + 500]
    dr = bridge.find_deserts(rot, p, circular=True)
    assert len(dr) == 1 and dr[0][1] > len(rot) and abs((dr[0][1] - dr[0][0]) - (hi - lo)) <= 10


def test_median_span_and_tie_rule():
    sp = [{"rid": 9, "delta": 5}, {"rid": 4, "delta": 3}, {"rid": 2, "delta": 3}, {"rid": 1, "delta": -1}]
    assert bridge.median_span(sp)["rid"] == 2          # lower median delta 3, tie -> smallest read id
    sp2 = [{"rid": 7, "delta": 10}, {"rid": 3, "delta": 20}]
    assert bridge.median_span(sp2)["rid"] == 7          # even count: lower median
    assert bridge.median_span([]) is None


def _ring_case(n_mol_lens, seed=21):
    """Ring of truth length with repeat lengths per molecule; one error-free read per molecule spanning the repeat."""
    rnd = random.Random(seed)
    a, b = rnd_seq(6000, seed + 1), rnd_seq(6000, seed + 2)
    blocks = at_repeat(600, rnd)
    rep = "".join(blocks)
    ring = a + rep + b
    reads = []
    for n in n_mol_lens:
        r = "".join(blocks)[:n] if n <= len(rep) else rep + "GTAT" * ((n - len(rep)) // 4)
        reads.append(a[-2000:] + r + b[:2000])
    return ring, rep, a, reads


def test_fill_repeats_median_read():
    p = Params()
    ring, rep, a, _ = _ring_case([])
    lens = [len(rep) - 100, len(rep) + 40, len(rep) + 200, len(rep) - 100 + 2]
    reads = []
    rnd = random.Random(4)
    for n in lens:
        r = "".join(at_repeat(n, rnd))[:n]
        reads.append(a[-2000:] + r + ring[len(a) + len(rep):][:2000])
    reads[3] = rc(reads[3])                             # strand does not matter
    s2, recs, cut = bridge.fill_repeats(ring, reads, p, circular=True)
    assert cut is None and len(recs) == 1
    q = recs[0]
    assert q["filled"] and q["n_span"] == 4
    exp = sorted(lens)[1]                               # lower median repeat length
    assert abs(len(s2) - (len(ring) - len(rep) + exp)) <= 2 * p.sync_k
    assert q["heterogeneous"] is True and q["len_min"] < q["len_median"] < q["len_max"]
    assert q["read"] == 3 and q["delta"] == -98         # lower median (len - 98), read on the - strand


def test_fill_repeats_unspanned_downgrade():
    p = Params()
    ring, rep, a, _ = _ring_case([])
    reads = [a[-2000:] + rep + ring[len(a) + len(rep):][:2000]]   # one spanning read < span_min_reads
    reads += [a[-3000:] + rep[:300], rc(rep[-200:] + ring[len(a) + len(rep):][:2500])]   # one-sided
    assert p.span_min_reads >= 2
    s2, recs, cut = bridge.fill_repeats(ring, reads, p, circular=True)
    assert len(recs) == 1 and not recs[0]["filled"] and recs[0]["n_span"] == 1 and recs[0]["n_one_sided"] == 2
    assert cut is not None and s2 == ring
    lo, hi = cut
    assert abs(lo - len(a)) <= 40 and abs(hi - len(a) - len(rep)) <= 40


def test_rescue_off_and_untriggered_are_identity():
    p = Params()
    p.repeat_mask = "off"
    res = [object()]
    out, info = bridge.rescue(res, lambda: pytest.fail("reads must not be loaded"), p)
    assert out is res and info == {}

    class R:
        status, comp = "ring", None
    p.repeat_mask = "auto"
    res = [R()]
    out, info = bridge.rescue(res, lambda: pytest.fail("reads must not be loaded"), p)
    assert out is res and info == {}


def test_new_params_in_recruit_stage_hash():
    own = STAGE_OWN_FIELDS["recruit"]
    for f in ("repeat_mask", "lowcx_max_3mers", "repeat_tandem", "repfill", "repfill_min_len", "repfill_flank",
              "repeat_het_min_bp", "repeat_het_frac", "itr_span_check"):
        assert f in own
    p = Params()
    assert p.repeat_mask == "auto" and p.repfill and p.lowcx_max_3mers == 7 and not p.repeat_tandem


def test_itr_end_span_counts():
    p = Params()
    itr = rnd_seq(1500, 31)
    mid = rnd_seq(8000, 32)
    seq = itr + mid + rc(itr)
    reads = [seq[-4000:], seq[-3000:], seq[-6000:-2500], (seq[:5000], )[0]]
    out = bridge.itr_end_span(seq, len(itr), reads, p)
    assert out["len"] == 1500 and set(out) == {"len", "left", "right"}
    assert out["right"]["through"] >= 2
    assert bridge.itr_end_span(seq, 0, reads, p) == {}


# ------------------------------------------------------------------------------------------------ simulation (slow)
@pytest.mark.slow
@pytest.mark.parametrize("rlen,depth,rmean,jit", [(1300, 80, 10000, 0.0), (1300, 80, 15000, 0.15), (300, 30, 10000, 0.0),
                                                 (300, 30, 10000, 0.15)])
def test_sim_at_ring_closes(rlen, depth, rmean, jit):
    """Random-base grid (3 seeds x 48 cells, 2026-12-09): auto closes 41/48 'at' cells, off 1/48; seed 7 cells used here."""
    truth, reads = simulate("at", rlen, depth, rmean, jit, seed=7)
    off, _ = run(reads, "off")
    auto, info = run(reads, "auto")
    lo, la = ring_lengths(off), ring_lengths(auto)
    assert len(la) >= len(lo)
    assert len(la) == 1, (lo, la, info)
    assert abs(la[0] - len(truth)) <= max(30, 0.1 * rlen), (la, len(truth), info)


@pytest.mark.slow
@pytest.mark.parametrize("rlen,jit", [(300, 0.0), (1300, 0.0), (1300, 0.15)])
def test_sim_mini_never_worse(rlen, jit):
    truth, reads = simulate("mini", rlen, 30, 10000, jit, seed=7)
    lo = ring_lengths(run(reads, "off")[0])
    la = ring_lengths(run(reads, "auto")[0])
    assert len(la) >= len(lo)
    if lo:
        assert la[:len(lo)] == lo or len(la) > len(lo)
