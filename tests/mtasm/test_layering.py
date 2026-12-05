"""Package layering (DESIGN_GFA 7.3.2): io/ and sdbg/ never import mtasm.core; core imports sdbg only inside functions of paths.py / graphcand.py (the latter found by this scan, not listed in DESIGN 7.3.2)."""
import ast
from pathlib import Path
import mtasm

PKG = Path(mtasm.__file__).parent


def _imports(path: Path, pkg: str):
    """[(module, at_toplevel)] for every import in the file; relative imports resolved against package pkg (dotted)."""
    tree = ast.parse(path.read_text())
    out = []

    def walk(node, top):
        for ch in ast.iter_child_nodes(node):
            inner = top and not isinstance(ch, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))
            if isinstance(ch, ast.Import):
                out.extend((a.name, top) for a in ch.names)
            elif isinstance(ch, ast.ImportFrom):
                mod = ch.module or ""
                if ch.level:
                    base = pkg.split(".")
                    base = base[:len(base) - (ch.level - 1)]
                    full = ".".join(base + ([mod] if mod else []))
                    out.append((full, top))
                    if not mod:
                        out.extend((full + "." + a.name, top) for a in ch.names)
                else:
                    out.append((mod, top))
                    out.extend((mod + "." + a.name, top) for a in ch.names)
            walk(ch, inner)
    walk(tree, True)
    return out


def _bad(sub: str, forbidden: str, allow_func_in=()):
    bad = []
    for f in sorted((PKG / sub).glob("*.py")):
        for mod, top in _imports(f, f"mtasm.{sub}"):
            if mod == forbidden or mod.startswith(forbidden + "."):
                if not (not top and f.name in allow_func_in):
                    bad.append(f"{f.name}: {mod}")
    return bad


def test_io_does_not_import_core():
    assert _bad("io", "mtasm.core") == []


def test_sdbg_does_not_import_core():
    assert _bad("sdbg", "mtasm.core") == []


def test_core_imports_sdbg_only_lazily_in_paths():
    assert _bad("core", "mtasm.sdbg", allow_func_in=("paths.py", "graphcand.py")) == []


def test_core_shims_are_the_same_objects():
    import mtasm.model, mtasm.copynum
    import mtasm.core.model as cm, mtasm.core.copynum as cc
    assert cm.PathCand is mtasm.model.PathCand
    assert cm.AsmGraph is mtasm.model.AsmGraph
    assert cc.estimate_copy is mtasm.copynum.estimate_copy
    assert set(cm.__all__) <= set(dir(mtasm.model)) and set(cc.__all__) <= set(dir(mtasm.copynum))


def test_deduplicated_helpers_are_reexported():
    from mtasm.core import canon
    from mtasm.io import fastx, gfa
    from mtasm.reads import seed
    assert canon.revcomp is fastx.revcomp
    assert seed.parse_gfa_unitigs is gfa.parse_gfa_unitigs
