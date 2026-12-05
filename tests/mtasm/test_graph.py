import os
import random
import time
import numpy as np
import pytest
from mtasm.config import Params
from mtasm.io.fastx import read_fastx, revcomp
from mtasm.sdbg.graph import assemble, to_asmgraph
from mtasm.sdbg.spell import spell_unitig

REAL = os.environ.get("MTASM_BENCH", "hifimt_bench") + "/dev/proto2/ERR12760787.0.25.s11/rec.fq"
TRUTH = os.environ.get("MTASM_BENCH", "hifimt_bench") + "/data/truth/ERR12760787.truth.fa"


def _reads(fx, name):
    return [r.seq for r in read_fastx(fx / name / "reads.fq")]


def _mt(fx, name):
    return next(read_fastx(fx / name / "molecules.fa")).seq


def _main(comps):
    # the mt component is the deepest one (5x nuclear background survives min_count at rel_min=0.05; mtid removes it, S5)
    return max(comps, key=lambda c: (max(c.sdbg.uts[u].depth for u in c.uids), c.total_len))


def test_clean_circle_toy():
    rng = random.Random(7)
    g = "".join(rng.choices("ACGT", k=6000))
    reads = []
    for _ in range(80):
        st = rng.randrange(6000)
        r = (g * 3)[st:st + 3000]
        reads.append(r if rng.random() < .5 else revcomp(r))
    p = Params(sdbg_ell=(8,))
    comps = assemble(reads, p)
    c = _main(comps)
    assert c.cyclic and c.n_unitigs == 1
    assert abs(c.total_len - 6000) <= 60


def test_fixture_a_single_cycle(fixtures_dir):
    p = Params()
    reads = _reads(fixtures_dir, "a")
    mt = _mt(fixtures_dir, "a")
    t0 = time.perf_counter()
    comps = assemble(reads, p)
    dt = time.perf_counter() - t0
    c = _main(comps)
    assert c.cyclic and c.n_unitigs == 1 and c.branches == 0
    assert abs(c.total_len - len(mt)) / len(mt) <= 0.01
    # no residual tip: the main component has just the one cycle unitig; nothing else of size
    md = c.sdbg.uts[c.uids[0]].depth
    assert all(x.sdbg.uts[u].depth <= 0.5 * md for x in comps if x is not c for u in x.uids)   # 5x nuclear background stays low-depth
    assert dt <= 1.0, f"assemble took {dt:.3f}s"   # loose on purpose: parallel load gave 0.27-0.29 s against the old 0.3 s gate
    # sequence is the genome (circular, either strand): high k-mer identity
    seq = spell_unitig(c.sdbg, c.uids[0])
    ks = {mt[i:i + 31] for i in range(0, len(mt) - 31)}
    ks |= {revcomp(x) for x in ks}
    frac = sum(seq[i:i + 31] in ks for i in range(0, len(seq) - 31, 7)) / (len(seq) / 7)
    assert frac > 0.97


def test_to_asmgraph(fixtures_dir):
    comps = assemble(_reads(fixtures_dir, "a"), Params())
    g = to_asmgraph(comps)
    assert g.source == "sdbg" and g.has_reads
    assert any(n.circ_flag and n.length > 15000 for n in g.nodes.values())


def test_fixture_b_runs(fixtures_dir):
    comps = assemble(_reads(fixtures_dir, "b"), Params())
    c = _main(comps)
    assert c.total_len > 15000          # repeat resolution is S5; here: graph is built, branches reported
    assert c.n_unitigs >= 2 and c.branches >= 1   # the 2.4 kb near-repeat must show as a branch (not silently merged)
    print("b:", c.n_unitigs, c.branches, c.ell, c.total_len, c.net_len, c.dead_ends)


@pytest.mark.skipif(not __import__("os").path.exists(REAL), reason="real rec.fq missing")
def test_real_rec_fq_contains_mt():
    reads = [r.seq for r in read_fastx(REAL)]
    comps = assemble(reads, Params())
    truth = next(read_fastx(TRUTH)).seq
    ks = {truth[i:i + 31] for i in range(len(truth) - 31)}
    ks |= {revcomp(x) for x in ks}
    best, bestfrac = None, 0
    for c in comps:
        for u in c.uids:
            s = spell_unitig(c.sdbg, u)
            f = sum(s[i:i + 31] in ks for i in range(0, max(1, len(s) - 31), 5)) / max(1, len(s) // 5)
            if f * len(s) > bestfrac * (len(best) if best else 0) and f > 0.9:
                best, bestfrac = s, f
    assert best is not None
    covered = len({x for i in range(len(best) - 31) for x in [best[i:i + 31]] if x in ks})
    print("real: components", len(comps), "unitigs", [(c.ell, c.n_unitigs, c.total_len, c.cyclic) for c in comps][:5])
    assert covered > 0.5 * len(truth)
