"""S6 real regression: proto2 groups through threading + replicons keep >= 6/10 circular (verdict circle, length within 0.5%)."""
import os
import pytest
from mtasm.config import Params
from mtasm.core import paths
from mtasm.io.fastx import read_fastx
from mtasm.sdbg.graph import assemble
from mtasm.sdbg.thread import thread_assembly
from test_real_proto2 import GROUPS, P2, LEN_TOL, _proto2_len

pytestmark = [pytest.mark.slow, pytest.mark.skipif(not os.path.isdir(P2), reason="proto2 data missing")]


def _circ(g):
    p = Params()
    reads = [r.seq for r in read_fastx(f"{P2}/{g}/rec.fq")]
    res = thread_assembly(assemble(reads, p), p)
    cands, unres = paths.candidates_from_sdbg(res, p)
    rs = paths.replicons(cands, reads, p, unresolved=unres)
    L = _proto2_len(g)
    return [r for r in rs.replicons if r.verdict == "circle" and abs(r.best.length - L) <= LEN_TOL * L], rs


def test_proto2_s6_at_least_six_circular():
    n = sum(1 for g in GROUPS if _circ(g)[0])
    assert n >= 6
