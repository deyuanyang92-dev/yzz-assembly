"""export -> qc (DESIGN_asmqc 6.3): independent QC of the replicons a run exported, written to OUT/qc/ and status.json
evidence.qc + top-level qc_status. It never changes the run's own status or exit code (assembly success and qc are kept apart so a
qc threshold change cannot be mistaken for an assembly change). Lives in export/ (unstaged code, like the writer): the run's
cached stage hashes do not depend on qc code."""
from __future__ import annotations

import time
import traceback
from pathlib import Path

from mtasm.config import Params
from mtasm.io.fastx import write_fasta


def replicon_records(res: dict, prefix: str) -> list:
    """(header, seq) of the exported replicons, named as export.writer names them. circle -> circular=yes, linear_molecule ->
    circular=no, other partial contigs -> no topology tag (qc reads them as unknown: a broken contig is not claimed linear)."""
    reps = res.get("replicons") or []
    circles = [r for r in reps if r["verdict"] == "circle"]
    partial = [r for r in reps if r["verdict"] == "partial"]
    out = [(f"{prefix}_mt_circle_{i} circular=yes", r["seq"]) for i, r in enumerate(circles, 1)]
    cont = [r for r in partial if r["reason"] != "linear_molecule"]
    lin = [r for r in partial if r["reason"] == "linear_molecule"]
    for grp, stem, tag in ((cont, f"{prefix}_mtDNA_contig", ""), (lin, f"{prefix}_mt_linear", " circular=no")):
        for i, r in enumerate(grp, 1):
            out.append((f"{stem}_{i}{tag}" if len(grp) > 1 else f"{stem}{tag}", r["seq"]))
    return out


def run(out, prefix: str, p: Params, res: dict, status: dict, reads=None, resume: bool = False, ignore_code: bool = False,
        fallback=None) -> dict:
    """Runs mtasm qc on the run's replicons; updates status (evidence.qc, qc_status) in place and returns the evidence block.
    reads: the run's sampled reads; when they are gone (work/ pruned by an earlier clean run, then --resume) the fallback files
    (the user's own inputs) are used and sampled again."""
    t = time.time()
    out = Path(out)
    ev = status.setdefault("evidence", {})
    recs = replicon_records(res, prefix)
    if not recs:
        ev["qc"] = {"status": "no_output", "reasons": [], "path": None, "note": "no replicon exported"}
        status["qc_status"] = "no_output"
        return ev["qc"]
    try:
        from mtasm.qc import run as qcrun
        fa = out / "qc" / "input_mt.fa"
        fa.parent.mkdir(parents=True, exist_ok=True)
        write_fasta(fa, recs, width=80)
        reads = [str(x) for x in ([reads] if isinstance(reads, (str, Path)) else (reads or []))]
        if reads and not all(Path(x).exists() for x in reads):
            reads = [str(x) for x in (fallback or []) if Path(x).exists()]
        doc, rc = qcrun.run_qc([(str(fa), prefix)], out, taxon=p.taxon, gencode=p.gencode_user, db=None, threads=p.threads, p=p,
                               reads=reads, resume=resume, ignore_code=ignore_code)
        r = doc["runs"].get(prefix, {})
        ev["qc"] = {"status": doc["status"], "exit": rc, "reasons": sorted({x["code"] for x in r.get("reasons", [])}),
                    "main": (r.get("summary") or {}).get("main"), "reads_checked": doc["reads"]["checked"],
                    "path": "qc/qc.json", "wall": round(time.time() - t, 1)}
        status["qc_status"] = doc["status"]
    except Exception as e:                            # qc never fails the run
        ev["qc"] = {"status": "error", "error": f"{type(e).__name__}: {str(e)[:300]}", "traceback": traceback.format_exc()[-2000:],
                    "wall": round(time.time() - t, 1)}
        status["qc_status"] = "error"
    return ev["qc"]
