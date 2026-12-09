"""export -> qc (DESIGN_asmqc 6.3): independent QC of the replicons a run exported, written to OUT/qc/ and status.json
evidence.qc + top-level qc_status. It never changes the run's own status or exit code (assembly success and qc are kept apart so a
qc threshold change cannot be mistaken for an assembly change).
Called by the CLI after pipeline.run_reads / run_contigs returned (after_run), not from inside the pipeline: pipeline.py is part of
the recruit / flye / core code hashes, so the pipeline (and --no-qc runs) stay byte-identical to the pre-qc version (REVIEW_asmqc34
M2). qc samples the user's own read files with its own fixed-seed sampler (salt "qc"), never work/sample: a first run and a
--resume give the same read evidence (M1). Lives in export/ (unstaged code, like the writer)."""
from __future__ import annotations

import json
import sys
import time
import traceback
from pathlib import Path

from mtasm.config import Params
from mtasm.io.fastx import write_fasta
from mtasm.stage import atomic_write


def replicon_records(res: dict, prefix: str) -> list:
    """(header, seq) of the exported replicons, named as export.writer names them. circle -> circular=yes, linear_molecule ->
    circular=no, other partial contigs -> no topology tag (qc reads them as unknown: a broken contig is not claimed linear)."""
    reps = res.get("replicons") or []
    circles = [r for r in reps if r["verdict"] == "circle"]
    partial = [r for r in reps if r["verdict"] in ("partial", "linear_molecule")]
    out = [(f"{prefix}_mt_circle_{i} circular=yes", r["seq"]) for i, r in enumerate(circles, 1)]
    cont = [r for r in partial if r["reason"] != "linear_molecule"]
    lin = [r for r in partial if r["reason"] == "linear_molecule"]
    for grp, stem, tag in ((cont, f"{prefix}_mtDNA_contig", ""), (lin, f"{prefix}_mt_linear", " circular=no")):
        for i, r in enumerate(grp, 1):
            out.append((f"{stem}_{i}{tag}" if len(grp) > 1 else f"{stem}{tag}", r["seq"]))
    return out


def run(out, prefix: str, p: Params, res: dict, status: dict, reads=None, resume: bool = False, ignore_code: bool = False) -> dict:
    """Runs mtasm qc on the run's replicons; updates status (evidence.qc, qc_status) in place and returns the evidence block.
    reads: the user's read files (qc draws its own sample from them); missing files are dropped with a warning, none left = R
    unchecked (read_qc_unchecked, status capped at unverified)."""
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
        gone = [x for x in reads if not Path(x).is_file()]
        if gone:
            print(f"mtasm qc: warning: read file(s) not found, not used: {', '.join(gone)}", file=sys.stderr, flush=True)
            reads = [x for x in reads if x not in gone]
        doc, rc = qcrun.run_qc([(str(fa), prefix)], out, taxon=p.taxon, gencode=p.gencode_user, db=None, threads=p.threads, p=p,
                               reads=reads, resume=resume, ignore_code=ignore_code)
        r = doc["runs"].get(prefix, {})
        ev["qc"] = {"status": doc["status"], "exit": rc, "reasons": sorted({x["code"] for x in r.get("reasons", [])}),
                    "main": (r.get("summary") or {}).get("main"), "reads_checked": doc["reads"]["checked"],
                    "reads_source": (doc["reads"] or {}).get("source"),
                    "path": "qc/qc.json", "wall": round(time.time() - t, 1)}
        status["qc_status"] = doc["status"]
    except Exception as e:                            # qc never fails the run
        ev["qc"] = {"status": "error", "error": f"{type(e).__name__}: {str(e)[:300]}", "traceback": traceback.format_exc()[-2000:],
                    "wall": round(time.time() - t, 1)}
        status["qc_status"] = "error"
    return ev["qc"]


def after_run(outdir, p: Params, reads=None, resume: bool = False, ignore_code: bool = False) -> dict | None:
    """qc of a finished pipeline run in outdir (status.json + work/core/result.json); rewrites status.json with evidence.qc and
    qc_status. Skipped (None) when the run did not reach export (no status.json / result.json, status error / running)."""
    out = Path(outdir)
    sj, cj = out / "status.json", out / "work" / "core" / "result.json"
    try:
        status = json.loads(sj.read_text())
        res = json.loads(cj.read_text())
    except (OSError, ValueError):
        return None
    if status.get("status") in ("error", "running", None) or "export" not in status:
        return None
    t = time.time()
    ev = run(out, status.get("prefix") or out.name, p, res, status, reads=reads, resume=resume, ignore_code=ignore_code)
    status.setdefault("stages", {})["qc"] = {"wall": round(time.time() - t, 2)}
    atomic_write(sj, json.dumps(status, indent=1, default=str))
    print(f"mtasm qc: {ev.get('status')} ({out / 'qc' / 'qc.json'})", flush=True)
    return ev
