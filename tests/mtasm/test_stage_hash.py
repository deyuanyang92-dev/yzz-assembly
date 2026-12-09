"""Step 6 (R7): per-stage Params hashes (config.STAGE_FIELDS) and the static guard against fields missing from them.

The AST guard reads every `<alias>.<field>` load and `getattr(<alias>, "<field>")` in mtasm/, where <alias> is a Params
object: a bare name in ALIASES (p, params, P) or an attribute ending in .p / .params (self.p, run.p). Each module (or function,
for pipeline.py's recruit early-stop closure) is mapped to the cached stages that run it; every field it reads must be in the
hash set of each of those stages, or in config.NO_RESULT_FIELDS, or exempted for that stage in config.STAGE_EXEMPT.
Limits (by design, kept simple): a Params object under another name (cfg, prm, ...), getattr with a non-literal name,
vars(p) / p.as_dict()[k] / **asdict are not seen. test_params_annotated_args_use_known_aliases closes the first hole for
annotated function arguments; the other forms do not occur in mtasm/ today.
"""
import ast
import dataclasses
import re
from pathlib import Path
import pytest
from mtasm import config
from mtasm.config import NO_RESULT_FIELDS, STAGE_EXEMPT, STAGE_FIELDS, STAGE_ORDER, STAGE_OWN_FIELDS, Params

ROOT = Path(__file__).resolve().parents[2] / "mtasm"
FIELDS = {f.name for f in dataclasses.fields(Params)}
ALIASES = {"p", "params", "P"}
UNSTAGED = "unstaged"          # not a cached stage (export reruns every time; cli only builds Params)
CORE_ALGO = ("recruit", "core")
MODULE_STAGES = {
    "reads/sample.py": ("sample",), "reads/fastsample.py": ("sample",),
    "reads/seed.py": ("seed",), "core/taxon.py": ("seed", "recruit", "core"), "core/genes.py": ("seed", "recruit", "core"),
    "reads/recruit.py": ("recruit",), "reads/ec.py": ("core",), "sdbg/bridge.py": CORE_ALGO,
    "sdbg/graph.py": CORE_ALGO, "sdbg/thread.py": CORE_ALGO, "sdbg/linear.py": CORE_ALGO, "seqov.py": CORE_ALGO, "walks.py": CORE_ALGO, "sdbg/syncmer.py": CORE_ALGO, "sdbg/spell.py": CORE_ALGO,
    "copynum.py": CORE_ALGO, "core/paths.py": CORE_ALGO, "core/circ.py": CORE_ALGO, "core/repcheck.py": CORE_ALGO,
    "asm/flye.py": ("flye",),
    "core/graphcand.py": ("core",), "core/arbitrate.py": ("core",), "core/decide.py": ("core",), "core/foreign.py": ("core",), "core/polish.py": ("core",), "core/canon.py": ("core",),
    "core/copynum.py": ("core",), "core/model.py": ("core",), "contigs/screen.py": ("core",), "core/screen.py": ("core",), "contigs/load.py": ("core",),
    "contigs/graphout.py": ("core",), "pipeline.py": ("core",),
    "export/writer.py": (UNSTAGED,), "export/annot.py": (UNSTAGED,), "export/mitofinder.py": (UNSTAGED,),
    "export/status.py": (UNSTAGED,), "qc/geneqc.py": (UNSTAGED,), "qc/structqc.py": (UNSTAGED,),   # qc is not a cached stage
    # qc keeps its own sub-stage cache (qc/run.py: key = all of p.as_dict() but threads / taxon), outside the pipeline stage hashes
    "qc/readqc.py": (UNSTAGED,), "qc/run.py": (UNSTAGED,), "qc/verdict.py": (UNSTAGED,), "export/qchook.py": (UNSTAGED,),
    "cli.py": (UNSTAGED,), "table.py": (UNSTAGED,), "tools.py": (UNSTAGED,),
}
FUNC_STAGES = {("pipeline.py", "check"): ("recruit",), ("pipeline.py", "over_budget"): (UNSTAGED,)}


def _is_alias(node) -> bool:
    if isinstance(node, ast.Name):
        return node.id in ALIASES
    return isinstance(node, ast.Attribute) and node.attr in ("p", "params")


def _reads(tree):
    """Yield (innermost function name or None, field) for every Params field load."""
    def walk(node, fn):
        for ch in ast.iter_child_nodes(node):
            f = ch.name if isinstance(ch, (ast.FunctionDef, ast.AsyncFunctionDef)) else fn
            if isinstance(ch, ast.Attribute) and isinstance(ch.ctx, ast.Load) and ch.attr in FIELDS and _is_alias(ch.value):
                yield f, ch.attr
            if (isinstance(ch, ast.Call) and isinstance(ch.func, ast.Name) and ch.func.id == "getattr" and len(ch.args) >= 2
                    and _is_alias(ch.args[0]) and isinstance(ch.args[1], ast.Constant) and ch.args[1].value in FIELDS):
                yield f, ch.args[1].value
            yield from walk(ch, f)
    yield from walk(tree, None)


def _scan():
    out = {}
    for path in sorted(ROOT.rglob("*.py")):
        rel = path.relative_to(ROOT).as_posix()
        if rel == "config.py":
            continue
        for fn, field in _reads(ast.parse(path.read_text())):
            out.setdefault(rel, set()).add((fn, field))
    return out


def test_scan_sees_known_reads():
    """The scanner itself works: plain, self./run. and getattr reads are found."""
    s = _scan()
    assert ("pipeline.py" in s and any(f == "polish_rounds" for _, f in s["core/polish.py"])
            and any(f == "numt_rule" for _, f in s["core/decide.py"])               # getattr(p, "numt_rule", ...)
            and any(f == "max_cpu_sec" for _, f in s["pipeline.py"])               # self.p.max_cpu_sec
            and ("check", "screen_min") in s["pipeline.py"])


def test_every_read_field_is_in_its_stage_hash():
    missing, unmapped = [], []
    for rel, reads in _scan().items():
        for fn, field in reads:
            stages = FUNC_STAGES.get((rel, fn)) or MODULE_STAGES.get(rel)
            if stages is None:
                unmapped.append(rel)
                continue
            if field in NO_RESULT_FIELDS:
                continue
            for s in stages:
                if s != UNSTAGED and field not in STAGE_FIELDS[s] and field not in STAGE_EXEMPT.get(s, {}):
                    missing.append(f"{rel}:{fn}: p.{field} not in STAGE_FIELDS[{s!r}]")
    assert not unmapped, f"modules reading Params are not mapped to a stage in MODULE_STAGES: {sorted(set(unmapped))}"
    assert not missing, "\n".join(sorted(missing))


def test_every_field_is_classified():
    own = set().union(*STAGE_OWN_FIELDS.values())
    assert FIELDS - own - set(NO_RESULT_FIELDS) == set(), "Params field in no stage set and not in NO_RESULT_FIELDS"
    assert (own | set(NO_RESULT_FIELDS)) - FIELDS == set(), "stage set names a field Params does not have"
    assert own.isdisjoint(NO_RESULT_FIELDS)
    for i, s in enumerate(STAGE_ORDER[1:], 1):                                     # cumulative: downstream includes upstream
        assert STAGE_FIELDS[STAGE_ORDER[i - 1]] <= STAGE_FIELDS[s]


def _annotation_names(node):
    """Identifier names in an annotation (ast.Name / ast.Attribute / string ast.Constant); no ast.unparse (needs Python 3.9)."""
    names = set()
    for sub in ast.walk(node):
        if isinstance(sub, ast.Name):
            names.add(sub.id)
        elif isinstance(sub, ast.Attribute):
            names.add(sub.attr)
        elif isinstance(sub, ast.Constant) and isinstance(sub.value, str):
            names.update(re.findall(r"[A-Za-z_]\w*", sub.value))
    return names


def test_params_annotated_args_use_known_aliases():
    """A function argument annotated Params must be named p / params / P, else the scan above would not see its reads."""
    bad = []
    for path in ROOT.rglob("*.py"):
        for n in ast.walk(ast.parse(path.read_text())):
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
                for a in n.args.args + n.args.kwonlyargs:
                    if a.annotation is not None and "Params" in _annotation_names(a.annotation) \
                            and a.arg not in ALIASES:
                        bad.append(f"{path.name}:{n.name}({a.arg})")
    assert not bad, bad


def _changed(**kw):
    a, b = Params().stage_hashes(), Params(**kw).stage_hashes()
    return {s for s in STAGE_ORDER if a[s] != b[s]}


@pytest.mark.parametrize("kw,expect", [
    ({"polish_rounds": 3}, {"core"}),
    ({"canon_skip_clean": False}, {"core"}),
    ({"numt_rule": "r6"}, {"core"}),
    ({"recruit_rounds": 4}, {"recruit", "flye", "core"}),
    ({"sync_k": 21}, {"recruit", "flye", "core"}),
    ({"platform": "ONT"}, {"flye", "core"}),
    ({"syncasm_k": 501}, {"seed", "recruit", "flye", "core"}),
    ({"threads": 16}, {"seed", "recruit", "flye", "core"}),                   # sampler output does not depend on threads
    ({"max_input_bases": 10}, set(STAGE_ORDER)),
    ({"sample_workers": 0}, set()),
    ({"annotate_partial": True}, set()),
])
def test_stage_hash_scope(kw, expect):
    assert _changed(**kw) == expect


def test_stage_hash_misc():
    p = Params()
    assert p.stage_hash("nope") == p.hash()                                       # unknown stage: full hash, never under-hashed
    assert len({p.stage_hash(s) for s in STAGE_ORDER}) == len(STAGE_ORDER)
    d = p.as_dict()                                                                # flat, old status.json layout
    assert isinstance(d["polish_rounds"], int) and not any(isinstance(v, dict) for v in d.values())
    for dead in ("min_mt_len", "self_repeat_len", "self_repeat_identity"):
        assert dead not in d
    for kept in ("max_mt_len", "numt_gene_frac", "numt_flank", "diamond_F", "platform", "gene_coord_tol"):
        assert kept in d
    assert config.STAGE_HASH_VERSION >= 1


def test_db_fields_mark_db_stages():
    """P0-8: the DB fingerprint joins the params hash of every stage whose field set holds db_dir (pipeline.Run.stage)."""
    assert {s for s in STAGE_ORDER if "db_dir" in STAGE_FIELDS[s]} == {"seed", "recruit", "flye", "core"}
