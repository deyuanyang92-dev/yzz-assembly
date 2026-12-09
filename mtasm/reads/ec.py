"""Read self-correction used exclusively as input to the sDBG assembler."""
from __future__ import annotations

import shutil
from pathlib import Path

from mtasm import tools
from mtasm.config import Params
from mtasm.io.fastx import read_fastx


def _stats(path) -> tuple[int, int]:
    """Return record and base counts in one streaming pass."""
    n = bases = 0
    for rec in read_fastx(path):
        n += 1
        bases += len(rec.seq)
    return n, bases


def correct(rec_fq, p: Params, wd) -> tuple[Path | None, dict]:
    """Run hifiasm ``--write-ec`` and return its corrected FASTA.

    EC is an assembly aid, never evidence.  Every failure is deliberately
    soft so callers can use the original recruited reads unchanged.
    """
    if p.sdbg_ec == "off":
        return None, {"ec": "off"}
    if not tools.has("hifiasm"):
        return None, {"ec_skipped": "hifiasm_missing"}
    wd = Path(wd)
    # hifiasm resumes from <prefix>.ec.bin.  Escalation deliberately reuses
    # this directory with a different read set, so a correction call must
    # always start from an empty work directory.
    shutil.rmtree(wd, ignore_errors=True)
    wd.mkdir(parents=True, exist_ok=True)
    prefix = wd / "ec"
    try:
        tools.run(["hifiasm", "-t", p.threads, "--write-ec", "-o", prefix, rec_fq],
                  log=wd / "hifiasm.log", timeout=p.tool_timeout)
        fa = wd / "ec.ec.fa"
        if not fa.is_file():
            return None, {"ec_skipped": "ec_output_missing"}
        n_out, out_bases = _stats(fa)
        if n_out < p.ec_min_reads:
            return None, {"ec_skipped": f"few_ec_reads:{n_out}"}
        n_in, in_bases = _stats(rec_fq)
        if n_out < p.ec_min_keep_frac * n_in or out_bases < p.ec_min_keep_frac * in_bases:
            return None, {"ec_skipped": f"dropped_reads:{n_out}/{n_in}"}
        return fa, {"ec": "hifiasm", "n_in": n_in, "n_out": n_out}
    except Exception as exc:  # ToolError plus malformed/missing output: all are soft
        return None, {"ec_skipped": f"error:{exc}"}
