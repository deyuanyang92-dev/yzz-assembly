"""Graph twin (core.arbitrate.graph_twin): a D-arb winner from a source without a graph path (seed / flye) borrows the sDBG path of
the same molecule for mito.gfa / mito.paths.tsv / FASTA graph_path.  Since t16b (f20e53f) a seed winner tied with the sDBG ring
dropped mito.gfa entirely (test_gfa_export::test_single_ring)."""
import random

from mtasm.config import Params
from mtasm.core import arbitrate as arb
from mtasm.io.fastx import revcomp
from mtasm.model import PathCand


def _seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(s, rate, seed):
    rng = random.Random(seed)
    return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < rate else c for c in s)


def _seed(seq, kind="overlap"):
    return PathCand(id="arb1_seed_u1", seq=seq, length=len(seq), kind=kind, source="seed")


def _sdbg(cid, seq, kind="ring"):
    return PathCand(id=cid, seq=seq, length=len(seq), kind=kind, source="sdbg", circular_graph=kind == "ring",
                    segs=[(f"t.{cid}", "+")])


def test_twin_is_rotated_reverse_complement_copy():
    s = _seq(16000, 1)
    other = _sdbg("c0", _seq(9000, 2))
    twin = _sdbg("c1", revcomp(s[5000:] + s[:5000]))
    tw, c = arb.graph_twin(_seed(s), [other, twin], Params())
    assert tw is twin and c > 0.99


def test_twin_tolerates_few_differences():
    s = _seq(16000, 3)
    tw, c = arb.graph_twin(_seed(s), [_sdbg("c0", _mutate(s, 0.001, 4))], Params())
    assert tw is not None and c >= arb.GRAPH_TWIN_MIN


def test_no_twin_for_divergent_contained_or_other_shape():
    s = _seq(16000, 5)
    p = Params()
    assert arb.graph_twin(_seed(s), [_sdbg("c0", _mutate(s, 0.05, 6))], p)[0] is None          # 5 % divergent haplotype
    assert arb.graph_twin(_seed(s), [_sdbg("c0", s[:8000])], p)[0] is None                      # one-sided containment
    assert arb.graph_twin(_seed(s), [_sdbg("c0", s, kind="linear")], p)[0] is None              # circle vs linear
    assert arb.graph_twin(_seed(s), [PathCand(id="c0", seq=s, length=len(s), kind="ring")], p)[0] is None   # no segs


def test_winner_with_own_path_keeps_it():
    s = _seq(4000, 7)
    assert arb.graph_twin(_sdbg("c0", s), [_sdbg("c1", s)], Params())[0] is None
