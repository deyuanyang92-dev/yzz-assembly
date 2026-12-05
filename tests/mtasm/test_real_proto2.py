"""S4 real regression set: the 10 proto2 rec.fq (5 species x 2 sampling sizes). Marked slow, skipped if data missing."""
import os
import pytest
from mtasm.config import Params
from mtasm.io.fastx import read_fastx
from mtasm.sdbg.graph import assemble

P2 = os.environ.get("MTASM_BENCH", "hifimt_bench") + "/dev/proto2"
GROUPS = [f"{s}.0.25.{t}" for s in ("ERR12319376", "ERR12760787", "ERR13725949", "ERR14835533", "ERR8575393")
          for t in ("s11", "s23")]
# groups that circularise (REVIEW_mtasm_S4_opus.md: 6/10; ERR8575393 has 9-13 reads, ERR14835533 s11 gives 4 branches)
CIRCULAR = {"ERR12319376.0.25.s23", "ERR12760787.0.25.s11", "ERR12760787.0.25.s23", "ERR13725949.0.25.s11",
            "ERR13725949.0.25.s23", "ERR14835533.0.25.s23"}
LEN_TOL = 0.005

pytestmark = [pytest.mark.slow, pytest.mark.skipif(not os.path.isdir(P2), reason="proto2 data missing")]


def _proto2_len(g):
    return sum(len(r.seq) for r in read_fastx(f"{P2}/{g}/final_mt.fa"))


def _run(g):
    reads = [r.seq for r in read_fastx(f"{P2}/{g}/rec.fq")]
    return assemble(reads, Params())


@pytest.mark.parametrize("g", GROUPS)
def test_proto2_group(g):
    L = _proto2_len(g)
    comps = _run(g)
    hit = [c for c in comps if c.cyclic and abs(c.total_len - L) <= LEN_TOL * L]
    for c in comps:       # no false big rings (F1): every cycle > 5 kb matches the proto2 length
        if c.cyclic and c.total_len > 5000:
            assert abs(c.total_len - L) <= LEN_TOL * L, f"{g}: unexpected ring {c.total_len} (proto2 {L})"
    if g in CIRCULAR:
        assert hit, f"{g}: no cyclic unitig within {LEN_TOL:.1%} of the proto2 length {L}; got " + \
            str([(c.cyclic, c.total_len) for c in comps][:6])
    else:
        assert comps          # must not crash; mt may stay fragmented (low depth / repeats, S5)


def test_proto2_at_least_six_circular():
    n = sum(1 for g in GROUPS if any(c.cyclic and abs(c.total_len - _proto2_len(g)) <= LEN_TOL * _proto2_len(g)
                                     for c in _run(g)))
    assert n >= 6
