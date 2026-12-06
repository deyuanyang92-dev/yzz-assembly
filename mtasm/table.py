"""mtasm table RUN_DIR...: one TSV row per run from status.json (DESIGN_GFA 7.3.6, after Autocycler table.rs)."""
from __future__ import annotations
import json
import sys
from pathlib import Path

DEFAULT_FIELDS = ["status", "kind", "exit_code", "n_circles", "n_partial", "n_unresolved", "reasons", "lengths", "depths",
                  "graph.written", "work_cleaned.bytes"]
# virtual fields computed from replicons[]
VIRTUAL = {"lengths": ("replicons", "length"), "depths": ("replicons", "depth")}
# top-level keys a status.json can carry (export/status.py build + REQUIRED_KEYS + writer / pipeline additions);
# a dotted field is valid when its first component is one of these
TOP_KEYS = {"status", "kind", "prefix", "reasons", "stages", "param_hash", "stage_hashes", "params", "evidence", "tool_calls", "total_cpu",
            "total_wall", "tool_versions", "annotate", "export", "exit_code", "replicons", "n_circles", "n_partial",
            "n_unresolved", "annotation", "fallbacks", "outputs", "graph", "work_cleaned", "warnings", "profile", "error",
            "mtasm_version", "code_hash", "code_hashes", "db", "resume_ignore_code", "export_mtasm_version", "export_code_hash"}
_MISSING = object()


def known_field(name: str) -> bool:
    return name == "run" or name in VIRTUAL or name.split(".", 1)[0] in TOP_KEYS


def _get(d, dotted: str):
    cur = d
    for part in dotted.split("."):
        if isinstance(cur, dict) and part in cur:
            cur = cur[part]
        else:
            return _MISSING
    return cur


def _text(v) -> str:
    if v is _MISSING or v is None:
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (list, tuple)):
        return ",".join(_text(x) for x in v)
    if isinstance(v, dict):
        return json.dumps(v, sort_keys=True, separators=(",", ":"))
    return str(v)


def field_value(st: dict, name: str) -> str:
    if name in VIRTUAL:
        key, sub = VIRTUAL[name]
        reps = st.get(key)
        return _text([r.get(sub) for r in reps if isinstance(r, dict)]) if isinstance(reps, list) else ""
    v = _get(st, name)
    if v is _MISSING and name == "graph.written":
        # runs written before the top-level 'graph' record existed: fall back to outputs.graph (list of exported graph files)
        og = _get(st, "outputs.graph")
        if isinstance(og, list):
            return "true" if og else "false"
    return _text(v)


def load_status(run_dir):
    """(status dict or None, problem or '') for one run directory."""
    f = Path(run_dir) / "status.json"
    if not f.is_file():
        return None, "missing"
    try:
        d = json.loads(f.read_text())
    except (OSError, ValueError):
        return None, "unreadable"
    return (d, "") if isinstance(d, dict) else (None, "unreadable")


def table(run_dirs, fields=None, header=False, strict=False, out=None, err=None) -> int:
    out = out or sys.stdout
    err = err or sys.stderr
    fields = list(fields) if fields else list(DEFAULT_FIELDS)
    bad = [f for f in fields if not known_field(f)]
    if bad:
        print(f"mtasm table: unknown field(s): {', '.join(bad)}", file=err)
        return 2
    cols = ["run"] + fields
    if header:
        print("\t".join(cols), file=out)
    rc = 0
    for rd in run_dirs:
        name = Path(str(rd).rstrip("/")).name or str(rd)
        st, prob = load_status(rd)
        if st is None:
            row = {c: "" for c in cols}
            row["run"] = name
            if "status" in row:
                row["status"] = prob
            if strict:
                rc = 2
            print("\t".join(row[c] for c in cols), file=out)
            continue
        print("\t".join(name if c == "run" else field_value(st, c) for c in cols), file=out)
    if rc:
        print("mtasm table: --strict: at least one run has no readable status.json", file=err)
    return rc
