"""--assembler flye (DESIGN_GFA_AND_GRAPH.md §3.5): run Flye on the recruited reads."""
from __future__ import annotations
import os
from pathlib import Path
from mtasm import tools
from mtasm.config import Params

FLYE_HINT = "flye not found (conda env hifi_mt has it; or put flye on PATH / set MTASM_FLYE=/path/to/flye)"


def available() -> bool:
    return tools.find("flye") is not None


def run_flye(rec_fq, p: Params, wd, extra=()) -> tuple:
    """flye --pacbio-hifi (ONT: --nano-hq) rec_fq --out-dir wd -t p.threads [extra] -> (assembly_graph.gfa, assembly_info.txt).
    extra: further flye arguments (LC3: --meta --min-overlap 1000). flye missing -> tools.ToolError(FLYE_HINT)."""
    if not available():
        raise tools.ToolError(FLYE_HINT)
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    mode = "--nano-hq" if p.platform == "ONT" else "--pacbio-hifi"
    # flye calls its own helpers (flye-minimap2 / minimap2) through PATH: a flye found in a conda env that is not on PATH
    # needs that env's bin first (real run 2026-12-06: "ERROR: minimap2 is not installed")
    old = os.environ.get("PATH", "")
    os.environ["PATH"] = str(Path(tools.find("flye")).parent) + os.pathsep + old
    try:
        tools.run(["flye", mode, rec_fq, "--out-dir", wd, "-t", p.threads, *extra], log=wd / "flye.stderr.log", timeout=p.tool_timeout)
    finally:
        os.environ["PATH"] = old
    gfa, info = wd / "assembly_graph.gfa", wd / "assembly_info.txt"
    if not gfa.exists():
        raise tools.ToolError(f"flye finished without {gfa}")
    return str(gfa), str(info)
