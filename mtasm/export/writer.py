"""Export stage (DESIGN 8): result.json replicons -> mt_circles/, mtgenes/, tables, status.json. Re-runnable (mtasm export)."""
from __future__ import annotations
import re
import shutil
import time
from pathlib import Path

from ..config import Params, ExportParams
from ..io.fastx import write_fasta
from . import annot as an, mitofinder as mf, status as stt


GFA_MAX_BASES = 50_000_000      # utg.gfa is not written above this many bases (module constant, not a Param: the hash must not change)


_UNIT_RE = re.compile(r"^(.+?)(_(?:mt_circle_\d+|mtDNA_contig(?:_\d+)?|mt_linear(?:_\d+)?))$")     # whole replicon name = <prefix><suffix>


def _rename_unit(name: str, pre: str) -> str:
    m = _UNIT_RE.match(name)
    return pre + m.group(2) if m else name


def _rename_ids(txt: str, pre: str, kind: str) -> str:
    """Rename replicon identifiers at exact positions only: P line column 2, S line LB:Z: tag (the '+'-joined names after the
    segment and depth words), mito.paths.tsv column 1 of non-comment lines. Sequences, segment ids and every other tag are untouched."""
    out = []
    for line in txt.split("\n"):
        if kind == "gfa":
            f = line.split("\t")
            if f[0] == "P" and len(f) > 2:
                f[1] = _rename_unit(f[1], pre)
                line = "\t".join(f)
            elif f[0] == "S":
                for j in range(3, len(f)):
                    if f[j].startswith("LB:Z:"):
                        w = f[j][5:].split(" ")                       # "<segment> <depth>x <name>[+<name>...]|off-path"
                        if len(w) >= 3:
                            w[2:] = ["+".join(_rename_unit(x, pre) for x in " ".join(w[2:]).split("+"))]
                        f[j] = "LB:Z:" + " ".join(w)
                line = "\t".join(f)
        elif line and not line.startswith("#"):
            f = line.split("\t")
            if f[0] != "replicon":
                f[0] = _rename_unit(f[0], pre)
                line = "\t".join(f)
        out.append(line)
    return "\n".join(out)


def _copy_graph_file(src, dst, pre: str):
    """Copy a graph file; if the run was made under another prefix (mtasm export --prefix NEW), rename the replicon
    identifiers (P lines, paths.tsv, LB tags) so they stay equal to the FASTA names. Column-exact, never a text-wide replace."""
    src = Path(src)
    txt = src.read_text()
    if src.name.endswith("mito.gfa"):
        txt = _rename_ids(txt, pre, "gfa")
    elif src.name.endswith("mito.paths.tsv"):
        txt = _rename_ids(txt, pre, "tsv")
    Path(dst).write_text(txt)


def unit_names(items: list, pre: str) -> list:
    """FASTA record names in export order for [(verdict, reason)] (circle -> <pre>_mt_circle_i; partial -> <pre>_mtDNA_contig[_i] or
    <pre>_mt_linear[_i]; others None). The single source of the identifiers shared by FASTA, mito.paths.tsv and the GFA P lines."""
    circ = [i for i, (v, _) in enumerate(items) if v == "circle"]
    cont = [i for i, (v, rs) in enumerate(items) if v == "partial" and rs != "linear_molecule"]
    lin = [i for i, (v, rs) in enumerate(items) if v in ("partial", "linear_molecule") and rs == "linear_molecule"]     # T15a: verdict linear_molecule (older result.json: partial)
    out: list = [None] * len(items)
    for k, i in enumerate(circ, 1):
        out[i] = f"{pre}_mt_circle_{k}"
    for grp, stem in ((cont, f"{pre}_mtDNA_contig"), (lin, f"{pre}_mt_linear")):
        for k, i in enumerate(grp, 1):
            out[i] = f"{stem}_{k}" if len(grp) > 1 else stem
    return out


PATH_HDR_MAX = 100          # segments listed in the FASTA header graph_path= field (longer paths: see mito.paths.tsv)


def _path_field(r: dict) -> str:
    segs = r.get("segs") or []
    if not (r.get("in_graph_path") and segs):
        return ""
    s = ",".join(segs[:PATH_HDR_MAX]) + (",..." if len(segs) > PATH_HDR_MAX else "")
    gl = r.get("graph_length")
    return f" graph_path={s}" + (f" graph_length={gl}" if gl else "")      # the GFA is the pre-polish graph: length= (final) may differ from graph_length=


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
    no_reads = stt.no_reads_run(run_status)
    circles = [r for r in reps if r["verdict"] == "circle"]
    partial = [r for r in reps if r["verdict"] in ("partial", "linear_molecule")]
    for d in ("mt_circles", "mtgenes", "graph", "extras"):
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
               f"evidence={stt.evidence_text(r, no_reads)} gene_completeness={gc}{_path_field(r)}")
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
    lin = [r for r in partial if r["verdict"] == "linear_molecule" or r["reason"] == "linear_molecule"]
    cont = [r for r in partial if r not in lin]
    if circles or not lin:                       # a linear-only run writes no empty _mt_circles.fasta
        write_fasta(out / f"{pre}_mt_circles.fasta", recs, width=80)
    if lin:                                      # T15a / PLAN 10.4: linear_molecule main mt, circular=no
        lrecs = []
        for i, r in enumerate(lin, 1):
            nm = f"{pre}_mt_linear_{i}" if len(lin) > 1 else f"{pre}_mt_linear"
            lrecs.append((f"{nm} circular=no length={r['length']} depth={r['depth']} rel_copy={r['rel_copy']} "
                          f"evidence={stt.evidence_text(r, no_reads)} gene_completeness={stt.gene_text(r['gene_completeness'])}{_path_field(r)}", r["seq"]))
        write_fasta(out / f"{pre}_mt_linear.fasta", lrecs, width=80)
    for grp, stem, kind in ((cont, f"{pre}_mtDNA_contig", "contig"), (lin, f"{pre}_mt_linear", "linear")):
        for i, r in enumerate(grp, 1):
            name = f"{stem}_{i}" if len(grp) > 1 else stem
            a = _annotate_unit(wd, name, r["seq"], mode, "linear", p, xp, annots) if (circles or kind == "linear" or p.annotate_partial) else None
            if a is not None:
                units.append({"name": name, "seq": r["seq"], "annot": a, "depth": r["depth"], "reason": r["reason"],
                              "circular": False, "kind": kind, "orig_id": r["id"], "gc_text": stt.gene_text(r["gene_completeness"])})
    if units:
        info = mf.write_mtgenes(out, pre, units, p, xp)
        outputs["mtgenes"] = [str(Path(f).relative_to(out)) for f in info["files"]]
        outputs["genes"] = info["genes"]
    fx = [r for r in reps if r.get("reason") == "foreign_mt" and r.get("seq")]       # R1-B: foreign mt, never in the mt fasta
    outputs["extras"] = []
    if fx:
        from mtasm.core.foreign import evidence_text as _fx_text
        (out / "extras").mkdir()
        write_fasta(out / "extras" / "foreign_mt.fasta",
                    [(f"{pre}_foreign_mt_{i} {r['id']} length={r['length']} depth={r['depth']} polished=no {_fx_text(r.get('foreign') or {})}", r["seq"])
                     for i, r in enumerate(fx, 1)], width=80)
        outputs["extras"].append("extras/foreign_mt.fasta")
    gi = res.get("graph") or {"written": False, "reason": "absent (run predates GFA export)"}
    run_status["graph"] = gi
    outputs["graph"] = []
    if gi.get("written"):
        gsrc = out / "work" / "core" / "graph"
        for f in gi.get("files", []):
            if (gsrc / f).exists():
                (out / "graph").mkdir(exist_ok=True)
                _copy_graph_file(gsrc / f, out / "graph" / f"{pre}.{f}", pre)
                outputs["graph"].append(f"graph/{pre}.{f}")
    run_status["export"] = {"annotate_wall": round(sum(a["wall"] for a in annots), 1), "annotate_mode": mode}   # not in "stages": those are the resumable ones
    st = stt.build(run_status, res, annots, outputs, xp)
    stt.write_tables(out, reps, no_reads)
    stt.write_summary(out, st, rec)
    stt.write_status(out, st)
    return st
