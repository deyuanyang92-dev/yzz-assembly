"""status.json / summary.txt / candidates.tsv builders (DESIGN 7, 8). Thresholds and exit codes: config.ExportParams."""
from __future__ import annotations
import json
from pathlib import Path

from ..config import ExportParams
from ..stage import atomic_write

REQUIRED_KEYS = ("status", "kind", "reasons", "stages", "param_hash", "tool_versions", "evidence", "mtasm_version", "code_hash")


def exit_code(status: str, xp: ExportParams | None = None) -> int:
    xp = xp or ExportParams()
    return xp.exit_codes.get(status, 3)


def gene_text(d: dict | None) -> str:
    return "pcg0/13,rrna0/2" if not d else f"pcg{d['pcg']},rrna{d['rrna']}"


def replicon_row(r: dict) -> dict:
    """One replicon as written in status.json: evidence E1 (graph / overlap), E2 (spanning reads), repcheck."""
    return {"id": r["id"], "length": r["length"], "depth": r["depth"], "rel_copy": r["rel_copy"], "role": r["role"],
            "verdict": r["verdict"], "reason": r["reason"], "circ": r["circular"],
            "E1": r["method"], "E2": r["span_reads"], "repcheck": r["repcheck"],
            "gene_completeness": gene_text(r["gene_completeness"]), "canon": r.get("canon", "")}


def build(run_status: dict, res: dict, annots: list[dict], outputs: dict, xp: ExportParams | None = None) -> dict:
    """Merge the run's status dict (stages, hash, versions, evidence) with the decision and export info.
    Missing required keys are filled with empty values so the file always has the DESIGN 8 fields."""
    xp = xp or ExportParams()
    st = dict(run_status)
    st.update(status=res["status"], kind=res["kind"], reasons=list(res["reasons"]))
    st["exit_code"] = exit_code(st["status"], xp)
    if xp.kind_of_status.get(st["status"]) not in (None, st["kind"]) and not (st["status"] == "complete" and st["kind"] in ("linear", "circles+linear")):
        st.setdefault("warnings", []).append(f"kind {st['kind']} differs from the DESIGN 7 table ({xp.kind_of_status[st['status']]})")
    st["replicons"] = [replicon_row(r) for r in res["replicons"]]
    st["n_circles"] = sum(r["verdict"] == "circle" for r in res["replicons"])
    st["n_partial"] = sum(r["verdict"] == "partial" for r in res["replicons"])
    st["n_linear"] = sum(r["verdict"] == "linear_molecule" for r in res["replicons"])     # T15a: end-to-end linear mt molecules (complete, circular=no)
    st["n_unresolved"] = res.get("n_unresolved", 0)
    st["annotation"] = annots
    st["fallbacks"] = [a for a in annots if a["used"] != a["requested"] and a["requested"] != "auto"]
    for a in annots:                                  # an engine other than the requested / available one was used: never silent
        if a["requested"] in ("auto", "mitom") and a["used"] != "mitom":
            st.setdefault("warnings", []).append(f"annotation_degraded: {a['name']} annotated by {a['used']} ({a['note'] or 'no note'})")
    st["outputs"] = outputs
    for k in REQUIRED_KEYS:
        st.setdefault(k, {} if k in ("stages", "tool_versions", "evidence") else [] if k == "reasons" else "")
    return st


def write_status(out, st: dict) -> None:
    atomic_write(Path(out) / "status.json", json.dumps(st, indent=1, default=str))


NO_READS_EVIDENCE = "e1_only(no_reads)"     # R6: contigs run without --reads: circularity is E1 (graph / sequence) only


def evidence_text(r: dict, no_reads: bool) -> str:
    """Per-replicon evidence label (candidates.tsv 'evidence', FASTA header): e1_only(no_reads) | graph+reads:<span>."""
    return NO_READS_EVIDENCE if no_reads else f"graph+reads:{r['span_reads']}"


def no_reads_run(run_status: dict) -> bool:
    return (run_status.get("evidence") or {}).get("evidence") == NO_READS_EVIDENCE


def _detail(r: dict) -> str:
    """candidates.tsv 'detail': F1-F3 numbers of a foreign_mt / redundant-by-containment replicon, else '-'."""
    d = r.get("foreign")
    if not d:
        return "-"
    from mtasm.core.foreign import evidence_text as fx_text
    s = fx_text(d) if "F1_cov" in d else ""
    if d.get("contained_in"):
        s += f"{';' if s else ''}contained_in={d['contained_in']};cover={d.get('cover')};identity={d.get('identity')}"
    return s or "-"


def write_tables(out, reps: list[dict], no_reads: bool = False) -> None:
    out = Path(out)
    has_detail = any(r.get("foreign") for r in reps)       # the column exists only when there is something to say (off = old layout)
    with open(out / "candidates.tsv", "w") as f:
        f.write("id\trole\tverdict\treason\tlength\tdepth\trel_copy\tcircular\tmethod\tspan_reads\trepcheck\tgene_completeness"
                "\tevidence" + ("\tdetail" if has_detail else "") + "\n")
        for r in reps:
            f.write("\t".join(str(x) for x in (r["id"], r["role"], r["verdict"], r["reason"], r["length"], r["depth"], r["rel_copy"],
                                              r["circular"], r["method"], r["span_reads"], r["repcheck"], gene_text(r["gene_completeness"]),
                                              evidence_text(r, no_reads), *([_detail(r)] if has_detail else []))) + "\n")
    with open(out / "variants.tsv", "w") as f:
        f.write("replicon\tpos\tref\talt\tfreq\treads\ttype\n")
        for r in reps:
            for v in r["variants"]:
                f.write("\t".join(str(x) for x in (r["id"], v.get("pos"), v.get("ref"), v.get("alt"), v.get("freq"), v.get("reads"), v.get("type"))) + "\n")


def write_summary(out, st: dict, rec: dict | None) -> None:
    lines = [f"status={st['status']} kind={st['kind']} reasons={','.join(st['reasons']) or '-'}",
             f"circles={st['n_circles']} linear={st.get('n_linear', 0)} partial={st['n_partial']} unresolved={st['n_unresolved']}"]
    lines += [f"WARNING {w}" for w in st.get("warnings", []) if w.startswith("annotation_degraded")]
    if rec:
        lines.append(f"recruit rounds={rec.get('rounds')} depth={rec.get('depth')} reads={rec.get('n_reads')}")
    for a in st["annotation"]:
        lines.append(f"annotation {a['name']}: {a['used']} genes={a['n_genes']}" + (f" ({a['note']})" if a["note"] else ""))
    for k, v in st["evidence"].items():
        lines.append(f"{k}={v}")
    atomic_write(Path(out) / "summary.txt", "\n".join(lines) + "\n")
