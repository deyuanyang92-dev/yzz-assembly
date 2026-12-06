"""Package layering (DESIGN_GFA 7.3.2; Phase 2): io/ and sdbg/ never import mtasm.core; core imports sdbg only inside functions of
paths.py (graphcand.py uses the layer-neutral mtasm.walks since Phase 2); core never imports contigs; no import cycle between
any two mtasm modules, counting lazy (function-level) imports too."""
import collections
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
    assert _bad("core", "mtasm.sdbg", allow_func_in=("paths.py",)) == []


def test_core_never_imports_contigs():
    assert _bad("core", "mtasm.contigs") == []


def test_walks_is_layer_neutral():
    """mtasm/walks.py (pure resolve_walks) imports no sdbg / core / contigs / reads / io and no numpy."""
    mods = [m for m, _ in _imports(PKG / "walks.py", "mtasm")]
    assert not [m for m in mods if m.split(".")[0] == "numpy" or m.startswith(("mtasm.sdbg", "mtasm.core", "mtasm.contigs",
                                                                               "mtasm.reads", "mtasm.io"))]


def _module_graph():
    """{module: {imported mtasm modules}} over every import (top-level and lazy) of every file in the package."""
    files = {}
    for f in PKG.rglob("*.py"):
        parts = f.relative_to(PKG.parent).with_suffix("").parts
        m = ".".join(parts[:-1] if parts[-1] == "__init__" else parts)
        files[m] = f
    E = collections.defaultdict(set)
    for m, f in files.items():
        pkg = m if f.name == "__init__.py" else m.rsplit(".", 1)[0]
        for mod, _ in _imports(f, pkg):
            if mod in files and mod != m and files[mod].name != "__init__.py":
                E[m].add(mod)
    return files, E


# Cycles allowed on purpose (keep empty; add a (frozenset of modules) only when one is truly unavoidable, with a reason).
CYCLE_ALLOWLIST: set = set()


def test_no_import_cycles_including_lazy():
    files, E = _module_graph()
    idx, low, on, st, sccs, n = {}, {}, set(), [], [], [0]

    def sc(v):                                                   # Tarjan (graph is ~50 nodes: recursion is fine)
        idx[v] = low[v] = n[0]
        n[0] += 1
        st.append(v)
        on.add(v)
        for w in sorted(E.get(v, ())):
            if w not in idx:
                sc(w)
                low[v] = min(low[v], low[w])
            elif w in on:
                low[v] = min(low[v], idx[w])
        if low[v] == idx[v]:
            c = set()
            while True:
                w = st.pop()
                on.discard(w)
                c.add(w)
                if w == v:
                    break
            if len(c) > 1:
                sccs.append(frozenset(c))
    for v in sorted(files):
        if v not in idx:
            sc(v)
    assert [sorted(c) for c in sccs if c not in CYCLE_ALLOWLIST] == []
    assert "mtasm.core.graphcand" in E and "mtasm.core.screen" in E["mtasm.core.graphcand"]    # the scan sees lazy imports


def test_phase2_moved_names_are_the_same_objects():
    import mtasm.walks as w
    import mtasm.sdbg.thread as th
    import mtasm.core.screen as cs
    import mtasm.contigs.screen as old_screen
    from mtasm.contigs import screen as old_screen2
    from mtasm.core import graphcand
    from mtasm.io import fastx
    from mtasm.reads import sample
    for k in ("ThreadResult", "count_triples", "resolve_walks", "_preds", "HAIRPIN_CHECK"):
        assert getattr(th, k) is getattr(w, k)
    assert old_screen is cs and old_screen2 is cs
    for k in ("GRAPH_MAX_HOPS", "GRAPH_NEIGHBOUR_DEPTH_FRAC", "SCREEN_MAX_BASES", "SCREEN_MIN_NODE", "SCREEN_FIRST_MAX_LEN"):
        assert getattr(graphcand, k) == getattr(cs, k)
    assert sample._open_gz is fastx.open_binary


def test_core_shims_are_the_same_objects():
    import mtasm.model, mtasm.copynum
    import mtasm.core.model as cm, mtasm.core.copynum as cc
    assert cm.PathCand is mtasm.model.PathCand
    assert cm.AsmGraph is mtasm.model.AsmGraph
    assert cc.estimate_copy is mtasm.copynum.estimate_copy
    assert set(cm.__all__) <= set(dir(mtasm.model)) and set(cc.__all__) <= set(dir(mtasm.copynum))


def test_public_genes_is_core_genes():
    import mtasm.genes as pub
    from mtasm import genes as pub2
    from mtasm.core import genes as cg
    assert pub is cg and pub2 is cg
    for k in ("locate_pcg", "locate_rrna", "locate_genes", "summarize", "canon_gene", "db_dir", "rrna_dir"):
        assert getattr(pub, k) is getattr(cg, k)


def test_deduplicated_helpers_are_reexported():
    from mtasm.core import canon
    from mtasm.io import fastx, gfa
    from mtasm.reads import seed
    assert canon.revcomp is fastx.revcomp
    assert seed.parse_gfa_unitigs is gfa.parse_gfa_unitigs


def test_core_init_light_exports():
    """DESIGN_GFA Step 5: from mtasm.core import Params, PathCand, estimate_copy, propagate_copy; core/__init__ imports
    only the standard-library modules config / model / copynum (no io, sdbg, numpy at package import)."""
    from mtasm.core import Params, PathCand, estimate_copy, propagate_copy
    import mtasm.config, mtasm.model, mtasm.copynum
    assert Params is mtasm.config.Params and PathCand is mtasm.model.PathCand
    assert estimate_copy is mtasm.copynum.estimate_copy and propagate_copy is mtasm.copynum.propagate_copy
    mods = {m for m, _ in _imports(PKG / "core" / "__init__.py", "mtasm.core") if "." in m and m.count(".") == 1}
    assert mods == {"mtasm.config", "mtasm.model", "mtasm.copynum"}


def test_canon_iupac_reverse_complement():
    """revcomp lives in io/fastx (dedup): IUPAC ambiguity codes other than N are complemented, not kept; canon() flipping
    a ring whose COX1 lies on the - strand therefore complements them too."""
    from mtasm.core import canon as cn
    from mtasm.model import GeneHit
    assert cn.revcomp("ACGTRYKMBDHVSWN") == "NWSBDHVKMRYACGT"
    assert cn.revcomp("rykmbdhvswn") == "nwsbdhvkmry"
    mark = "ATGACCCGATTAGGCTTACGATCGGATCCTAGGCATTAGCCAT"
    body = "ACGT" * 50 + "RYKMBDHVSWN" + "GATC" * 50
    ring = body + cn.revcomp(mark)                        # COX1 marker on the - strand

    def loc(seq):
        j = seq.find(mark)
        if j >= 0:
            return [GeneHit("COX1", "q", j, j + len(mark), 1, 100.0, 1.0, "fake")]
        j = seq.find(cn.revcomp(mark))
        return [GeneHit("COX1", "q", j, j + len(mark), -1, 100.0, 1.0, "fake")] if j >= 0 else []
    r = cn.canon(ring.lower(), locate=loc)
    assert r.canon == "ok" and r.flipped and r.seq.startswith(mark)
    assert r.seq == mark + cn.revcomp(body)
    assert "NWSBDHVKMRY" in r.seq and "RYKMBDHVSWN" not in r.seq
