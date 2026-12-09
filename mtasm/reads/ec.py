"""Read self-correction used exclusively as input to the sDBG assembler."""
from __future__ import annotations

from pathlib import Path

from mtasm import tools
from mtasm.config import Params
from mtasm.io.fastx import read_fastx


def _count(path) -> int:
    return sum(1 for _ in read_fastx(path))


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
    wd.mkdir(parents=True, exist_ok=True)
    prefix = wd / "ec"
    try:
        tools.run(["hifiasm", "-t", p.threads, "--write-ec", "-o", prefix, rec_fq],
                  log=wd / "hifiasm.log", timeout=p.tool_timeout)
        fa = wd / "ec.ec.fa"
        if not fa.is_file():
            return None, {"ec_skipped": "ec_output_missing"}
        n_out = _count(fa)
        if n_out < p.ec_min_reads:
            return None, {"ec_skipped": f"few_ec_reads:{n_out}"}
        return fa, {"ec": "hifiasm", "n_in": _count(rec_fq), "n_out": n_out}
    except Exception as exc:  # ToolError plus malformed/missing output: all are soft
        return None, {"ec_skipped": f"error:{exc}"}
