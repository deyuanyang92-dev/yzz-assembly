"""P0-8: what a cached stage was computed by. Per-stage code hashes and the DB fingerprint (docs/DESIGN_P0-8_opus.md).
Pure functions; no dependency on pipeline. A stage's .done holds its code hash; Run.stage folds the DB fingerprint into the params hash."""
from __future__ import annotations
import ast
import fnmatch
import functools
import hashlib
import json
import os
from pathlib import Path

PKG = Path(__file__).resolve().parent
# not part of any stage's code hash: only export / timing / cache decision / CLI parsing; none can change a cached stage's result
# qc/*: mtasm qc runs after export (CLI) with its own sub-stage cache (qc/run.py); no stage imports it (tests/mtasm/test_qc_steps34.py)
UNSTAGED_CODE = ("__init__.py", "__main__.py", "cli.py", "config.py", "stage.py", "profile.py", "table.py", "provenance.py", "export/*",
                 "qc/*")
# each stage's own entry files; the stage's set = the in-package import closure of its entries (AST, function-level imports included),
# without UNSTAGED_CODE. Globs (fnmatch on the path relative to the package, '/' separated) are expanded first.
STAGE_CODE_ENTRIES = {
    "sample": ["reads/sample.py", "reads/fastsample.py", "reads/mtasm_sample.c"],
    "seed": ["reads/seed.py", "core/genes.py", "core/taxon.py", "tools.py"],
    "recruit": ["reads/recruit.py", "pipeline.py", "sdbg/*", "core/paths.py", "core/circ.py", "core/repcheck.py", "copynum.py", "walks.py"],
    "flye": ["asm/*"],
    "core": ["*"],
}
# entries taken as single files, their imports NOT followed: pipeline.py imports every stage (its closure would be the whole package);
# the recruit early-stop check it holds only uses modules that are already entries of that stage (design 2.2)
LEAF_ENTRIES = ("pipeline.py",)
STAGE_ORDER = ("sample", "seed", "recruit", "flye", "core")


def _unstaged(rel: str) -> bool:
    return any(fnmatch.fnmatch(rel, g) for g in UNSTAGED_CODE)


def _all_files(root: Path) -> list:
    out = []
    for f in sorted(root.rglob("*")):
        if f.suffix in (".py", ".c") and "__pycache__" not in f.parts:
            out.append(f.relative_to(root).as_posix())
    return out


def _imports(root: Path, rel: str, files: set) -> set:
    """In-package .py files imported by root/rel (ast.Import / ImportFrom, relative levels resolved, lazy imports included)."""
    if not rel.endswith(".py"):
        return set()
    try:
        tree = ast.parse((root / rel).read_text())
    except (SyntaxError, UnicodeDecodeError, OSError):
        return set()
    pkg_parts = rel.split("/")[:-1]                       # package of this file, relative to root (root itself = package "mtasm")
    found = set()

    def mod_file(parts):
        if not parts:
            return None
        base = "/".join(parts)
        for c in (base + ".py", base + "/__init__.py"):
            if c in files:
                return c
        return None

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                ps = a.name.split(".")
                if ps[0] == "mtasm":
                    f = mod_file(ps[1:])
                    if f:
                        found.add(f)
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                up = len(pkg_parts) - (node.level - 1)
                if up < 0:
                    continue
                base = pkg_parts[:up]
                ps = base + (node.module.split(".") if node.module else [])
            else:
                if not node.module or node.module.split(".")[0] != "mtasm":
                    continue
                ps = node.module.split(".")[1:]
            f = mod_file(ps)
            if f:
                found.add(f)
            for a in node.names:                          # 'from pkg import submodule'
                f2 = mod_file(ps + [a.name])
                if f2:
                    found.add(f2)
    return found


def _closure(root: Path, entries: list, files: set) -> set:
    seen, todo = set(), list(entries)
    while todo:
        f = todo.pop()
        if f in seen or _unstaged(f):
            continue
        seen.add(f)
        if f not in LEAF_ENTRIES:
            todo.extend(_imports(root, f, files) - seen)
    return seen


@functools.lru_cache(maxsize=None)
def _stage_code_files(root_s: str) -> dict:
    root = Path(root_s)
    files = _all_files(root)
    fset = set(files)
    own = {}
    for st, pats in STAGE_CODE_ENTRIES.items():
        ent = [f for f in files if any(fnmatch.fnmatch(f, g) for g in pats)]
        own[st] = _closure(root, ent, fset) if st != "core" else {f for f in files if not _unstaged(f)}
    out, acc = {}, set()
    for st in STAGE_ORDER:                                # cumulative: downstream includes upstream (same rule as config.STAGE_FIELDS)
        acc = acc | own[st]
        out[st] = sorted(acc)
    return out


def stage_code_files(root=PKG) -> dict:
    return {k: list(v) for k, v in _stage_code_files(str(root)).items()}


def _digest(root: Path, rel: str) -> str:
    b = (root / rel).read_bytes()
    if rel.endswith(".py"):
        try:
            b = ast.dump(ast.parse(b.decode("utf-8"))).encode()      # comments / whitespace / formatting do not count
        except (SyntaxError, UnicodeDecodeError, ValueError):
            pass
    return hashlib.sha1(b).hexdigest()


def _hash_files(root: Path, rels) -> str:
    s = "".join(f"{r}\0{_digest(root, r)}\n" for r in sorted(rels))
    return hashlib.sha1(s.encode()).hexdigest()[:12]


@functools.lru_cache(maxsize=None)
def _stage_code_hashes(root_s: str) -> dict:
    root = Path(root_s)
    if not any(f.endswith(".py") for f in _all_files(root)):             # .pyc-only install: no source to hash
        from mtasm import __version__
        return {st: "v:" + __version__ for st in STAGE_ORDER}
    return {st: _hash_files(root, fs) for st, fs in _stage_code_files(root_s).items()}


def stage_code_hashes(root=PKG) -> dict:
    return dict(_stage_code_hashes(str(root)))


def code_hash_all(root=PKG, only=None) -> str:
    """One hash over the whole package (export included); only: fnmatch pattern to restrict (e.g. 'export/*')."""
    root = Path(root)
    fs = [f for f in _all_files(root) if only is None or fnmatch.fnmatch(f, only)]
    return _hash_files(root, fs)


def db_fingerprint(p, db_dir=None, rrna_dir=None) -> dict:
    """Name + size + mtime of the DB files the stages read (ann.dmnd, metasm.dmnd, rRNA *.hmm); not the paths, so a copy -a elsewhere is the same DB."""
    from mtasm.core import genes
    d = Path(db_dir or genes.db_dir(p)).resolve()
    r = Path(rrna_dir or genes.rrna_dir(p)).resolve()
    files = {"ann.dmnd": d / "ann.dmnd", "metasm.dmnd": d / "metasm.dmnd"}
    if r.is_dir():
        files.update({"rrna/" + h.name: h for h in sorted(r.glob("*.hmm"))})
    stat = {}
    for k, f in files.items():
        try:
            st = os.stat(f)
            stat[k] = [st.st_size, int(st.st_mtime)]
        except OSError:
            stat[k] = "absent"
    fp = hashlib.sha1(json.dumps(stat, sort_keys=True).encode()).hexdigest()[:12]
    return {"db_dir": str(d), "rrna_hmm_dir": str(r), "files": stat, "fingerprint": fp}
