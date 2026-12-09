"""P2 linear-molecule solver (sdbg/linear.py): simulated linear + ITR and circular molecules.

No badread / pbsim3 is installed here, so the reads come from the in-repo HiFi-like simulator (tests/mtasm/simulate.sample_reads:
8-20 kb, 0.1 % errors, uniform strand). Molecule = ITR + random unique core + revcomp(ITR); the circular control is the same core
without ITR. Needs no benchmark data or database.
"""
import dataclasses
import random

import pytest
import simulate
from mtasm.config import Params
from mtasm.core import circ
from mtasm.io.fastx import revcomp
from mtasm.seqov import itr_extent
from mtasm.sdbg.graph import assemble
from mtasm.sdbg.linear import open_sequence, solve_linear
from mtasm.sdbg.thread import thread_assembly

CORE_LEN, ITR_LEN, DEPTH = 18000, 700, 30.0


def _molecules():
    rng = random.Random(20261209)
    core = simulate.rand_seq(rng, CORE_LEN)
    itr = simulate.rand_seq(rng, ITR_LEN)
    return core, itr, itr + core + revcomp(itr)


def _reads(mol, circular, seed):
    return [s for _, s in simulate.sample_reads(random.Random(seed), mol, circular, DEPTH, "m", anchored=0.0 if circular else 0.25)]


@pytest.fixture(scope="module")
def sim():
    core, itr, lin = _molecules()
    return {"core": core, "itr": itr, "lin": lin, "lin_reads": _reads(lin, False, 1), "circ_reads": _reads(core, True, 2)}


def _kmer_recall(seq, truth, k=21):
    have = {seq[i:i + k] for i in range(len(seq) - k + 1)}
    have |= {revcomp(x) for x in have}
    tk = [truth[i:i + k] for i in range(len(truth) - k + 1)]
    return sum(x in have for x in tk) / len(tk)


def _thread(reads, p):
    return thread_assembly(assemble(reads, p), p)


def test_linear_itr_is_solved(sim):
    p = Params()
    res = _thread(sim["lin_reads"], p)
    lin = [r for r in res if r.status == "linear"]
    assert len(lin) == 1, [(r.status, r.reason) for r in res]
    seq = lin[0].seq
    assert abs(len(seq) - len(sim["lin"])) <= 100
    l5, l3, idt = itr_extent(seq, max_len=p.itr_max)
    assert l5 and abs(l5 - ITR_LEN) <= 100 and abs(l5 - l3) <= 5 and idt >= 0.98
    assert _kmer_recall(seq, sim["lin"]) >= 0.98     # truth 21-mers present in the solved sequence (either strand)


def test_linear_itr_solver_off_restores_old_behaviour(sim):
    res = _thread(sim["lin_reads"], Params(linear_solver=False))
    assert not [r for r in res if r.status == "linear"]
    assert [r.status for r in res].count("unresolved") + [r.status for r in res].count("simple") >= 1


def test_circular_not_hijacked(sim):
    res = _thread(sim["circ_reads"], Params())
    assert not [r for r in res if r.status == "linear"]
    assert [r for r in res if r.status in ("ring", "resolved")]


def test_solver_needs_itr(sim):
    """A linear molecule without ITR is not claimed by the P2 solver (the ITR is the criterion, PLAN P2.3)."""
    rng = random.Random(5)
    mol = simulate.rand_seq(rng, 12000)
    p = Params()
    res = thread_assembly(assemble(_reads(mol, False, 3), p), p)
    assert not [r for r in res if r.status == "linear"]


def test_open_sequence_roundtrip(sim):
    p = Params()
    comps = assemble(sim["lin_reads"], p)
    res = thread_assembly(comps, p)
    lr = next(r for r in res if r.status == "linear")
    assert open_sequence(lr.comp.sdbg, lr.path) == lr.seq
    assert solve_linear(lr.comp, dataclasses.replace(p, linear_solver=False)) is None


def test_linear_molecule_is_never_canon_rotated():
    """pipeline must not rotate a linear molecule to the COX1 start (its ends are the ITR)."""
    from types import SimpleNamespace as NS
    from mtasm import pipeline
    assert pipeline._is_linear(NS(reason="linear_molecule", best=NS(kind="linear")))
    assert pipeline._is_linear(NS(reason="", best=NS(kind="linear")))
    assert not pipeline._is_linear(NS(reason="complete", best=NS(kind="ring")))
