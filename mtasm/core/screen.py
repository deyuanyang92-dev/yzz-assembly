"""Step 4 function B: mt part of an external assembly graph (DESIGN_GFA_AND_GRAPH.md §3.1-3.2, §7.1.4, §7.5 fix 2).

Phase 2: lives in core/ (was contigs/screen.py, which is now an alias of this very module object) so that core.graphcand can
use it without importing contigs (core never imports contigs; contigs -> core is the allowed direction).

screen_graph: prefilter the graph (whole graph when small; otherwise circular / high-depth nodes plus a budget of small
components), run locate_pcg on the kept nodes, seeds = nodes with a PCG hit (Node.genes / role set).
mt_subgraph: seeds plus neighbours (<= GRAPH_MAX_HOPS hops, depth >= GRAPH_NEIGHBOUR_DEPTH_FRAC x the weighted-median seed depth
of the seed's own graph component), split into connected components.
"""
from __future__ import annotations
from collections import defaultdict
from pathlib import Path
from mtasm.config import Params
from mtasm.copynum import weighted_median

# Module constants (§3.1-3.2, §7.5 fix 2; not in Params, so the stage hash is unchanged). Moved here from core/graphcand.py in
# Phase 2 (graphcand re-exports them). Tests monkeypatch them on this module (also reachable as mtasm.contigs.screen).
GRAPH_MAX_HOPS = 3                 # §3.1: mt_subgraph neighbourhood
GRAPH_NEIGHBOUR_DEPTH_FRAC = 0.1   # §3.1 / §7.1.4: x weighted-median seed depth of the seed's own graph component
SCREEN_MIN_NODE = 500              # §3.2
SCREEN_MAX_BASES = 200_000_000     # §3.2: above this the prefilter keeps only circular / high-depth nodes (+ small components)
SCREEN_DEPTH_MULT = 3.0            # §3.2: depth >= this x global length-weighted median depth (nuclear reference)
SCREEN_SMALL_COMP_BASES = 500_000  # §7.5 fix 2 (was 2_000_000 in §7.1.4)
SCREEN_SMALL_DEPTH_FRAC = 0.5      # §7.5 fix 2: a small component needs circ_flag or max depth >= this x global median
SCREEN_SMALL_BUDGET = 20_000_000   # §7.5 fix 2: total bases let in by the small-component rule, (circ_flag, depth) descending
SCREEN_FIRST_MAX_LEN = 150_000     # R6: big input without usable depth -> first locate_pcg pass on nodes / contigs <= this (or circ_flag)


def has_depth(g) -> bool:
    """True when any node carries a usable depth (depth_src not none / rd0)."""
    return any(n.depth_src not in ("none", "rd0") for n in g.nodes.values())


def fasta_screen_sets(contigs: dict, p: Params) -> tuple:
    """R6 (FASTA input): (first, fallback, mode). Total <= SCREEN_MAX_BASES: first = screen_min <= len <= max_mt_len plus the longer
    contigs (for numt_flag), no fallback (mode 'all'). Above it (no depth to filter on): first = screen_min <= len <=
    SCREEN_FIRST_MAX_LEN; fallback = every contig >= screen_min, used only when the first pass has no PCG hit (mode 'short_first')."""
    total = sum(len(s) for s in contigs.values())
    if total <= SCREEN_MAX_BASES:
        return [(n, s) for n, s in contigs.items() if len(s) >= p.screen_min], [], "all"
    first = [(n, s) for n, s in contigs.items() if p.screen_min <= len(s) <= SCREEN_FIRST_MAX_LEN]
    rest = [(n, s) for n, s in contigs.items() if len(s) > SCREEN_FIRST_MAX_LEN]
    return first, rest, "short_first"


def _adj(g) -> dict:
    """Undirected adjacency over L edges (orientation ignored, self edges dropped)."""
    adj: dict = {n: set() for n in g.nodes}
    for e in g.edges:
        if e.u in adj and e.v in adj and e.u != e.v:
            adj[e.u].add(e.v)
            adj[e.v].add(e.u)
    return adj


def graph_components(g, adj=None) -> list:
    """Connected components (lists of node ids, in g.nodes order) of the undirected graph."""
    adj = adj or _adj(g)
    seen, out = set(), []
    for n in g.nodes:
        if n in seen:
            continue
        comp, st = [], [n]
        seen.add(n)
        while st:
            x = st.pop()
            comp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    st.append(y)
        out.append(comp)
    return out


def prefilter(g, p: Params) -> tuple:
    """(kept node ids, info). §3.2: total bases <= SCREEN_MAX_BASES -> every node >= SCREEN_MIN_NODE. Otherwise nodes with
    circ_flag and screen_min <= length <= screen_max, or depth >= SCREEN_DEPTH_MULT x global length-weighted median depth
    (the nuclear reference: this median is never an mt copy base, §7.1.6 note); union whole small components (§7.5 fix 2):
    total bases <= SCREEN_SMALL_COMP_BASES and (any circ_flag or max depth >= SCREEN_SMALL_DEPTH_FRAC x global median),
    taken by (circ_flag, max depth) descending until SCREEN_SMALL_BUDGET bases (the first component that would exceed it
    stops the list)."""
    nodes = list(g.nodes.values())
    total = sum(n.length for n in nodes)
    info = {"total_bases": total, "mode": "all", "small_comps": 0, "small_bases": 0, "small_truncated": 0}
    if total <= SCREEN_MAX_BASES:
        return {n.id for n in nodes if n.length >= SCREEN_MIN_NODE}, info
    if not has_depth(g):        # R6: no depth -> the depth rules would keep everything; short nodes / circ_flag first
        info["mode"] = "nodepth_short_first"
        return {n.id for n in nodes if (SCREEN_MIN_NODE <= n.length <= SCREEN_FIRST_MAX_LEN) or n.circ_flag}, info
    info["mode"] = "filtered"
    med = weighted_median([n.depth for n in nodes], [n.length for n in nodes])
    info["global_median"] = med
    kept = {n.id for n in nodes
            if (n.circ_flag and p.screen_min <= n.length <= p.screen_max) or n.depth >= SCREEN_DEPTH_MULT * med}
    small = []
    for comp in graph_components(g):
        b = sum(g.nodes[x].length for x in comp)
        if b > SCREEN_SMALL_COMP_BASES:
            continue
        circ = any(g.nodes[x].circ_flag for x in comp)
        dmax = max(g.nodes[x].depth for x in comp)
        if circ or dmax >= SCREEN_SMALL_DEPTH_FRAC * med:
            small.append((circ, dmax, b, comp))
    small.sort(key=lambda t: (not t[0], -t[1], t[2], t[3][0]))
    used = 0
    for k, (circ, dmax, b, comp) in enumerate(small):
        if used + b > SCREEN_SMALL_BUDGET:
            info["small_truncated"] = len(small) - k
            break
        used += b
        kept.update(comp)
        info["small_comps"] += 1
    info["small_bases"] = used
    return kept, info


def screen_graph(g, p: Params, workdir) -> tuple:
    """(seed node ids carrying mt PCG hits, {node id: [GeneHit]}) (§3.1). Prefilter, then genes.locate_pcg on a FASTA of the
    kept nodes; hits are stored in Node.genes and seeds get role 'mt'. No seed -> empty set (caller: not_found)."""
    from mtasm.core.genes import locate_pcg
    from mtasm.io.fastx import write_fasta
    kept, info = prefilter(g, p)
    if not kept and info["mode"] != "nodepth_short_first":
        return set(), {}
    wd = Path(workdir) if workdir else None
    if wd is not None:
        wd.mkdir(parents=True, exist_ok=True)
    else:
        import tempfile
        wd = Path(tempfile.mkdtemp(prefix="mtasm_screen_"))
    fa = wd / "screen_nodes.fa"
    by: dict = defaultdict(list)

    def run(ids):
        write_fasta(fa, [(n, g.nodes[n].seq) for n in g.nodes if n in ids], width=0)
        for h in locate_pcg(fa, p, wd):
            if h.node in g.nodes:
                by[h.node].append(h)
    if kept:
        run(kept)
    if not by and info["mode"] == "nodepth_short_first":      # R6: 0 hits on the short first pass -> the remaining nodes
        rest = {n.id for n in g.nodes.values() if n.length >= SCREEN_MIN_NODE} - kept
        if rest:
            run(rest)
    g.screen_info = info
    for n, hs in by.items():
        g.nodes[n].genes = hs
        g.nodes[n].role = "mt"
    return set(by), dict(by)


def mt_subgraph(g, seeds: set, p: Params) -> list:
    """Connected components (L edges, orientation ignored) of seeds + neighbours reached through nodes with depth >=
    GRAPH_NEIGHBOUR_DEPTH_FRAC x weighted-median seed depth of that seed's own graph component (§7.1.4), at most GRAPH_MAX_HOPS
    hops. Returns [set of node ids], ordered by first node in g.nodes order. A component larger than GRAPH_MAX_NODES is
    returned as it is; the caller reports it as graph_too_large."""
    seeds = {s for s in seeds if s in g.nodes}
    if not seeds:
        return []
    adj = _adj(g)
    comp_of = {}
    for k, comp in enumerate(graph_components(g, adj)):
        for x in comp:
            comp_of[x] = k
    by: dict = defaultdict(list)
    for s in seeds:
        by[comp_of[s]].append(s)
    thr = {}
    for k, ss in by.items():
        thr[k] = GRAPH_NEIGHBOUR_DEPTH_FRAC * weighted_median([g.nodes[s].depth for s in ss], [g.nodes[s].length for s in ss])
    keep = set(seeds)
    order = [n for n in g.nodes if n in seeds]
    front = list(order)
    for _ in range(GRAPH_MAX_HOPS):
        nxt = []
        for x in front:
            t = thr[comp_of[x]]
            for y in sorted(adj[x]):
                if y not in keep and g.nodes[y].depth >= t:
                    keep.add(y)
                    nxt.append(y)
        front = nxt
    out, seen = [], set()
    for n in g.nodes:
        if n not in keep or n in seen:
            continue
        comp, st = set(), [n]
        seen.add(n)
        while st:
            x = st.pop()
            comp.add(x)
            for y in adj[x]:
                if y in keep and y not in seen:
                    seen.add(y)
                    st.append(y)
        out.append(comp)
    return out
