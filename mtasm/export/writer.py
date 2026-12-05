"""Export stage (DESIGN 8): result.json replicons -> mt_circles/, mtgenes/, tables, status.json. Re-runnable (mtasm export)."""
from __future__ import annotations
import shutil
import time
from pathlib import Path

from ..config import Params, ExportParams
from ..io.fastx import write_fasta
from . import annot as an, mitofinder as mf, status as stt


def _annotate_unit(wd: Path, name: str, seq: str, mode: str, topology: str, p: Params, xp: ExportParams, annots: list):
    d = wd / name
    d.mkdir(parents=True, exist_ok=True)
    fa = d / f"{name}.fasta"
    write_fasta(fa, [(name, seq)], width=80)
    t = time.time()
    try:
        a = an.annotate(fa, mode, outdir=d, p=p, xp=xp, topology=topology)
        annots.append({"name": name, **a.info(), "wall": round(time.time() - t, 1)})
        return a
    except Exception as e:                                   # annotation never fails the run: recorded, unit has no genes
        annots.append({"name": name, "requested": mode, "used": "none", "note": f"{type(e).__name__}: {str(e)[:300]}",
                       "n_genes": 0, "seq_changed": False, "wall": round(time.time() - t, 1)})
        return None


def export_run(out, prefix: str, p: Params, res: dict, run_status: dict, rec: dict | None, mode: str = "fast",
               xp: ExportParams | None = None) -> dict:
    """Write all outputs; returns the final status dict (also written to status.json, summary.txt, candidates.tsv)."""
    xp = xp or ExportParams()
    out = Path(out)
    pre = prefix
    reps = res["replicons"]
    circles = [r for r in reps if r["verdict"] == "circle"]
    partial = [r for r in reps if r["verdict"] == "partial"]
    for d in ("mt_circles", "mtgenes"):
        if (out / d).exists():
            shutil.rmtree(out / d)
    wd = out / "work" / "export"
    annots: list = []
    units: list = []
    outputs: dict = {"mt_circles": [], "mtgenes": []}
    recs = []
    if circles:
        (out / "mt_circles").mkdir()
    for i, r in enumerate(circles, 1):
        name = f"{pre}_mt_circle_{i}"
        gc = stt.gene_text(r["gene_completeness"])
        hdr = (f"{name} circular=yes length={r['length']} depth={r['depth']} rel_copy={r['rel_copy']} "
               f"evidence=graph+reads:{r['span_reads']} gene_completeness={gc}")
        recs.append((hdr, r["seq"]))
        write_fasta(out / "mt_circles" / f"{name}.fasta", [(hdr, r["seq"])], width=80)
        outputs["mt_circles"].append(f"mt_circles/{name}.fasta")
        a = _annotate_unit(wd, name, r["seq"], mode, "circular", p, xp, annots)
        if a is not None:
            for src, ext in ((a[0], ".gb"), (a[1], ".gff"), (a.tbl, ".tbl")):
                shutil.copyfile(src, out / "mt_circles" / f"{name}{ext}")
                outputs["mt_circles"].append(f"mt_circles/{name}{ext}")
            units.append({"name": name, "seq": r["seq"], "annot": a, "depth": r["depth"], "reason": "", "circular": True,
                          "kind": "circle", "orig_id": r["id"], "gc_text": gc})
    write_fasta(out / f"{pre}_mt_circles.fasta", recs, width=80)
    lin = [r for r in partial if r["reason"] == "linear_molecule"]
    cont = [r for r in partial if r["reason"] != "linear_molecule"]
    for grp, stem, kind in ((cont, f"{pre}_mtDNA_contig", "contig"), (lin, f"{pre}_mt_linear", "linear")):
        for i, r in enumerate(grp, 1):
            name = f"{stem}_{i}" if len(grp) > 1 else stem
            a = _annotate_unit(wd, name, r["seq"], mode, "linear", p, xp, annots) if (circles or p.annotate_partial) else None
            if a is not None:
                units.append({"name": name, "seq": r["seq"], "annot": a, "depth": r["depth"], "reason": r["reason"],
                              "circular": False, "kind": kind, "orig_id": r["id"], "gc_text": stt.gene_text(r["gene_completeness"])})
    if units:
        info = mf.write_mtgenes(out, pre, units, p, xp)
        outputs["mtgenes"] = [str(Path(f).relative_to(out)) for f in info["files"]]
        outputs["genes"] = info["genes"]
    run_status["export"] = {"annotate_wall": round(sum(a["wall"] for a in annots), 1), "annotate_mode": mode}   # not in "stages": those are the resumable ones
    st = stt.build(run_status, res, annots, outputs, xp)
    stt.write_tables(out, reps)
    stt.write_summary(out, st, rec)
    stt.write_status(out, st)
    return st
