"""Function B / flye GFA output (DESIGN_GFA_AND_GRAPH.md §3.5): mito.gfa = the mt components (contigs.screen.mt_subgraph) of
the INPUT graph with the original segment names, P lines for the graph-closed replicon paths, Bandage CL / LB tags, and
mito.paths.tsv (same columns as the sdbg export). utg.gfa = a copy of the input graph (flye only; skipped above max_bases)."""
from __future__ import annotations
import shutil
from pathlib import Path
from mtasm.model import AsmGraph
from mtasm.io.gfa import write_gfa
from mtasm.sdbg.graph import CL_MT, CL_OFFPATH, CL_REPEAT, path_in_graph, write_paths_tsv


def export_input_graph(g, comps: list, reps: list, out_dir, rep_names: list | None = None, utg_src=None,
                       max_bases: int | None = 50_000_000) -> dict:
    """Same return contract as sdbg.graph.export_graph: {"names", "stats", "files", "reason", "in_graph", "rows"}.
    comps: [set of node ids] (mt components); reps: Replicon objects (circles + partial) whose best.segs are original names."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    keep = set().union(*comps) if comps else set()
    names = {n: n for n in g.nodes}
    mito = AsmGraph(source="gfa", has_reads=g.has_reads)
    for n in g.nodes:
        if n in keep:
            mito.nodes[n] = g.nodes[n]
    mito.edges = [e for e in g.edges if e.u in keep and e.v in keep]
    eset = {(e.u, e.us, e.v, e.vs) for e in g.edges} | {(e.v, 1 - e.vs, e.u, 1 - e.us) for e in g.edges}
    for n in g.nodes.values():                                          # a circ_flag node is closed on itself (hifiasm 'c', flye circ=Y)
        if n.circ_flag:
            eset.add((n.id, 1, n.id, 1))
            eset.add((n.id, 0, n.id, 0))
    rows, ppaths, in_graph, visits, onpath = [], [], {}, {}, {}
    from mtasm.core.graphcand import _G
    G = _G(g)
    for i, r in enumerate(reps, 1):
        b = r.best
        segs = [(k, s) for k, s in b.segs if k in g.nodes]
        if len(segs) != len(b.segs):
            segs = []
        nm = rep_names[i - 1] if rep_names and i <= len(rep_names) and rep_names[i - 1] else f"mt{i}"
        ing = path_in_graph(segs, eset, r.verdict == "circle")
        in_graph[r.id] = ing
        # R7 M8: graph_length = the length spelled by walking segs (what the P line reconstructs), not the candidate length
        # after circularisation trimming; the difference stays visible as graph_length vs final_length
        glen = len(G.spell([2 * G.idx[k] + (0 if s == "+" else 1) for k, s in segs], closed=r.verdict == "circle")) \
            if segs else b.length
        rows.append((nm, b.id, b.kind, r.verdict, glen, ",".join(f"{k}{s}" for k, s in segs), ing, r.reason))
        for k, _ in segs:
            visits[k] = visits.get(k, 0) + 1
            onpath.setdefault(k, []).append(nm)
        if segs and b.kind in ("ring", "resolved"):
            ppaths.append((nm, segs))
    tags: dict = {}
    for nm_, nd in mito.nodes.items():
        if nm_ in onpath:
            tags[nm_] = {"CL": CL_REPEAT if visits[nm_] > 1 else CL_MT, "LB": f"{nm_} {nd.depth:.0f}x {'+'.join(onpath[nm_])}"}
        else:
            tags[nm_] = {"CL": CL_OFFPATH, "LB": f"{nm_} {nd.depth:.0f}x off-path"}
    stats: dict = {}
    files: list = []
    reason = ""
    if utg_src is not None and Path(utg_src).exists():
        total = sum(nd.length for nd in g.nodes.values())
        if max_bases is not None and total > max_bases:
            reason = "utg_too_large"
            stats["utg"] = {"too_large": True, "bases": total}
        else:
            shutil.copyfile(utg_src, out_dir / "utg.gfa")
            stats["utg"] = {"segments": len(g.nodes), "links": len(g.edges), "bases": total, "copied_from": str(utg_src)}
            files.append("utg.gfa")
    mb = sum(nd.length for nd in mito.nodes.values())
    if mito.nodes and (max_bases is None or mb <= max_bases):
        stats["mito"] = write_gfa(mito, out_dir / "mito.gfa", {n: nd.seq for n, nd in mito.nodes.items()}, ppaths, tags)
        files.append("mito.gfa")
        write_paths_tsv(out_dir / "mito.paths.tsv", rows, None)
        files.append("mito.paths.tsv")
    elif mito.nodes:
        reason = (reason + ";" if reason else "") + "mito_too_large"
        stats["mito"] = {"too_large": True, "bases": mb}
    else:
        reason = reason or "no_mt_component"
    return {"names": names, "stats": stats, "files": files, "reason": reason, "in_graph": in_graph, "rows": rows}
