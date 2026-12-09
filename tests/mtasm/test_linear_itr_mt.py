"""P2 linear solver end to end on the replicons stage (verdict linear_molecule vs circle). Needs MTASM_BENCH (real mt genes for the
backbone, tests/mtasm/simulate.py) and MTASM_DB (the replicons stage annotates). Reads: in-repo HiFi-like simulator (no badread /
pbsim3 installed)."""
import random

import pytest
import simulate
from mtasm.config import Params
from mtasm.core import paths
from mtasm.io.fastx import revcomp
from mtasm.sdbg.graph import assemble
from mtasm.sdbg.thread import thread_assembly

ITR_LEN, DEPTH = 700, 30.0


@pytest.fixture(scope="module")
def mols():
    genes = simulate.load_genes()
    mt, _, _ = simulate.build_mt(simulate.fixture_rng("base", 1), genes)
    itr = simulate.rand_seq(random.Random(77), ITR_LEN)
    return {"mt": mt, "lin": itr + mt + revcomp(itr)}


def _run(mol, circular, seed, p):
    reads = [s for _, s in simulate.sample_reads(random.Random(seed), mol, circular, DEPTH, "m", anchored=0.0 if circular else 0.25)]
    res = thread_assembly(assemble(reads, p), p)
    cands, unres = paths.candidates_from_sdbg(res, p)
    return res, paths.replicons(cands, reads, p, unresolved=unres)


def test_linear_itr_judged_linear_molecule(mols):
    res, rs = _run(mols["lin"], False, 11, Params())
    assert any(r.status == "linear" for r in res)
    assert not rs.replicons
    lin = [r for r in rs.linears if r.reason == "linear_molecule"]
    assert len(lin) == 1, [(r.reason, r.best.length) for r in rs.linears]
    L = len(mols["lin"])
    assert abs(lin[0].best.length - L) <= 100
    assert 600 <= lin[0].circ.inverted_terminal <= 800 or abs(lin[0].circ.inverted_terminal - ITR_LEN) <= 100


def test_circular_stays_circle(mols):
    res, rs = _run(mols["mt"], True, 12, Params())
    assert not any(r.status == "linear" for r in res)
    assert len(rs.replicons) == 1
    assert abs(rs.replicons[0].best.length - len(mols["mt"])) <= 20
    assert not rs.linears


def test_linear_itr_solver_off_is_not_linear_molecule(mols):
    res, rs = _run(mols["lin"], False, 11, Params(linear_solver=False))
    assert not any(r.status == "linear" for r in res)
    assert not [r for r in rs.linears if r.reason == "linear_molecule" and r.best.length > len(mols["mt"]) + 1000]
