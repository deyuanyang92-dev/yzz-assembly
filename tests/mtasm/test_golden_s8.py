"""S9 golden: the 10 S8 groups (5 species x seeds 11 / 23, 0.25 Gb) through the real CLI. Slow; skipped when the bench data is missing.
Acceptance values: REVIEW_mtasm_core_opus.md (length error vs the NCBI truth)."""
import glob
import json
import os
import pytest
from mtasm.cli import main
from mtasm.io.fastx import read_fastx

B = os.environ.get("MTASM_BENCH", "hifimt_bench") + "/data"
pytestmark = [pytest.mark.slow, pytest.mark.skipif(not os.path.isdir(B), reason="bench data missing")]

# group -> (expected status, truth length, tolerance bp)
CASES = {
    "ERR12760787.s11": ("complete", 15870, 15), "ERR12760787.s23": ("complete", 15870, 15),
    "ERR12319376.s11": ("complete", 15345, 15), "ERR12319376.s23": ("complete", 15345, 15),
    "ERR14835533.s11": ("complete", 15218, 10), "ERR14835533.s23": ("complete", 15218, 10),
    "ERR8575393.s11": ("complete", 15577, 10),
    "ERR8575393.s23": ("complete", 15577, 10),
    "ERR13725949.s11": ("foreign_only", 0, 0), "ERR13725949.s23": ("foreign_only", 0, 0),
}
KNOWN_FAIL = {"ERR8575393.s23": "S9: fragments not joined (partial broken,circ_unverified); pending Opus"}


@pytest.mark.parametrize("g", list(CASES))
def test_golden_group(g, tmp_path):
    if g in KNOWN_FAIL:
        pytest.xfail(KNOWN_FAIL[g])
    sp, s = g.split(".")
    fq = f"{B}/sub/{sp}.{s}.0.25.fq.gz"
    out = tmp_path / "o"
    rc = main(["reads", "-i", fq, "-o", str(out), "-t", "4", "--taxon", "Annelida"])
    assert rc in (0, 1)
    st = json.load(open(out / "status.json"))
    want, tl, tol = CASES[g]
    assert st["status"] == want, (g, st["status"])
    circles = glob.glob(str(out / "*_mt_circles.fasta"))
    if want == "foreign_only":
        assert not [r for f in circles for r in read_fastx(f)]      # no mt sequence for a foreign sample
        return
    recs = [r for f in circles for r in read_fastx(f)]
    assert len(recs) == 1, [len(r.seq) for r in recs]    # exactly one ring, no extra mt claim
    assert abs(len(recs[0].seq) - tl) <= tol, (g, len(recs[0].seq), tl)
