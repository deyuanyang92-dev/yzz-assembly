"""Copy number of unitigs / nodes (DESIGN 5.4 estimate_copy).

base = length-weighted median depth over unitigs that are not next to a branch (in-degree and out-degree <= 1);
copy = max(1, round(depth / base)). Pure functions on dicts so that they serve the sDBG (S5) and GFA graphs (S10).
propagate_copy (R3, DESIGN_GFA_AND_GRAPH.md §7.1): flow-conservation copy numbers per component; estimate_copy is unchanged.
"""
from __future__ import annotations
import itertools
from dataclasses import dataclass, field


def weighted_median(vals, weights) -> float:
    pairs = sorted((v, w) for v, w in zip(vals, weights) if w > 0)
    if not pairs:
        return 0.0
    half = sum(w for _, w in pairs) / 2.0
    acc = 0.0
    for v, w in pairs:
        acc += w
        if acc >= half:
            return float(v)
    return float(pairs[-1][0])


def estimate_copy(depth: dict, length: dict, indeg: dict, outdeg: dict, core=None):
    """depth/length/indeg/outdeg keyed by node id. core: optional set of ids (e.g. gene-bearing nodes) preferred for the base.
    Returns (base, {id: copy}). Falls back to all nodes when no non-branching node exists."""
    ids = list(depth)
    simple = [i for i in ids if indeg.get(i, 0) <= 1 and outdeg.get(i, 0) <= 1]
    if core:
        c2 = [i for i in simple if i in core]
        simple = c2 or simple
    use = simple or ids
    base = weighted_median([depth[i] for i in use], [length.get(i, 1) for i in use])
    if base <= 0:
        return 0.0, {i: 1 for i in ids}
    return base, {i: max(1, int(round(depth[i] / base))) for i in ids}


# ---------------------------------------------------------------------------------------- R3: flow-conservation copy number
# DESIGN_GFA_AND_GRAPH.md §7.1 (Unicycler assembly_graph_copy_depth.py:75-271, per component). Module constants, not Params
# (§7.1.5 / §5 item 6: keep the stage hash unchanged). COPY_MIN_SEED_LEN = 500 and the CP6 override rule: §7.5 (Round 5).
COPY_TOL = 0.5              # §7.1.1 step 3/4: relative error below this assigns copy depths
COPY_SEED_TOL = 0.1         # §7.1.1 step 2: initial seeds have depth <= (1 + this) x component median
COPY_MIN_SEED_LEN = 500     # §7.5 ruling 1 (CP4): = SCREEN_MIN_NODE, not Unicycler's 1000
COPY_MAX_ARRANGE = 10000    # §7.1.1 step 4: skip a redistribution with more arrangements than this
CP6_MIN_OVERRIDE = 5        # §7.5 fix 3: reads may override a seed/prop copy only with >= max(p.min_thread, this) on every pair


@dataclass
class CopyResult:
    copy: dict = field(default_factory=dict)     # node id -> int (>= 1)
    depths: dict = field(default_factory=dict)   # node id -> [float] per copy (len == copy; fallback nodes: [depth])
    conf: dict = field(default_factory=dict)     # node id -> "seed" | "prop" | "fallback"
    base: dict = field(default_factory=dict)     # component index -> float (depth of its first single-copy seed)
    log: list = field(default_factory=list)      # [(step, node, sources, error)]


def _components(nodes, succ) -> list:
    """Weakly connected components of the undirected view of succ (oriented ids o = 2*i + d), sorted by min node id."""
    adj: dict = {i: set() for i in nodes}
    for o, S in succ.items():
        a = o >> 1
        if a not in adj:
            continue
        for v in S:
            b = v >> 1
            if b in adj and b != a:
                adj[a].add(b)
                adj[b].add(a)
    seen, out = set(), []
    for i in sorted(nodes):
        if i in seen:
            continue
        comp, stack = [], [i]
        seen.add(i)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in sorted(adj[x]):
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        out.append(sorted(comp))
    return out


def _rel_err(src: float, target: float) -> float:
    """Relative error; a target without depth (<= 0) can never be matched (§7.5 fix 3 guard)."""
    if target <= 0:
        return float("inf")
    return abs(src - target) / target


def _scale(target: float, src: list):
    s = sum(src)
    if s <= 0 or target <= 0:
        return list(src), float("inf")
    return [x * target / s for x in src], _rel_err(s, target)


def propagate_copy(depth: dict, length: dict, succ: dict, core=None, tol: float = COPY_TOL,
                   min_seed_len: int = COPY_MIN_SEED_LEN) -> CopyResult:
    """Copy numbers by flow conservation (DESIGN_GFA §7.1.1). succ: oriented id (2*i + d) -> set of oriented successors,
    strand-symmetric; hairpin edges o -> o^1 are dropped here (CP3). depth / length keyed by node index i; core: optional set of
    gene-bearing nodes preferred as initial seeds. Deterministic: ties are broken by (-length, id).
    Steps: per component a single-copy seed set from the length-weighted median depth of its non-branching nodes; merge
    (exclusive inputs / outputs all assigned -> scaled copy depths, lowest error first, error < tol); redistribute (a node with
    copy >= 2 shares its copy depths among exclusive neighbours); re-seed the longest unassigned node with exactly one edge per
    end; finally fallback max(1, round(depth / base_C)), conf "fallback". No tolerance-1.0 pass (§7.1.1 step 6)."""
    nodes = sorted(depth)
    nset = set(nodes)
    sc: dict = {}
    for o, S in succ.items():
        if o >> 1 not in nset:
            continue
        sc[o] = {v for v in S if v >> 1 in nset and v != (o ^ 1)}      # CP3: no hairpins
    def out_of(o):
        return sc.get(o, set())
    def in_of(o):                       # predecessors of oriented o
        return {x ^ 1 for x in sc.get(o ^ 1, ())}
    L = {i: length.get(i, 0) for i in nodes}
    D = {i: float(depth.get(i, 0.0) or 0.0) for i in nodes}
    tie = lambda i: (-L[i], i)
    res = CopyResult()
    comps = _components(nodes, sc)
    comp_of = {i: k for k, c in enumerate(comps) for i in c}
    if not any(D[i] > 0 for i in nodes):                     # CP1: no depth at all -> topology only
        for i in nodes:
            res.copy[i], res.depths[i], res.conf[i] = 1, [D[i]], "fallback"
        return res
    assigned: dict = {}

    def set_single(i, step):
        assigned[i] = [D[i]]
        res.conf[i] = "seed"
        res.base.setdefault(comp_of[i], D[i])
        res.log.append((step, i, [], 0.0))

    def ends_le1(i):
        return len(out_of(2 * i)) <= 1 and len(in_of(2 * i)) <= 1

    def ends_eq1(i):
        return len(out_of(2 * i)) == 1 and len(in_of(2 * i)) == 1

    for k, comp in enumerate(comps):
        if len(comp) == 1 and (2 * comp[0]) in out_of(2 * comp[0]) and D[comp[0]] > 0:    # CP2: single-node loop
            set_single(comp[0], "loop")
            continue
        simple = [i for i in comp if ends_le1(i) and D[i] > 0]
        use = simple or [i for i in comp if D[i] > 0]
        if not use:
            continue
        m = weighted_median([D[i] for i in use], [L[i] for i in use])
        cand = [i for i in simple if D[i] <= (1 + COPY_SEED_TOL) * m and L[i] >= min_seed_len]
        if core:
            cand = [i for i in cand if i in core] or cand
        for i in sorted(cand, key=tie):
            set_single(i, "seed")

    def excl_in(i):        # predecessors of i+ whose only successor is i+ (Unicycler get_exclusive_inputs)
        return sorted({x >> 1 for x in in_of(2 * i) if out_of(x) == {2 * i}})

    def excl_out(i):
        return sorted({y >> 1 for y in out_of(2 * i) if in_of(y) == {2 * i}})

    conflicts: set = set()

    def merge() -> bool:
        # Phase 1 #1 (REVIEW_arch_codex HIGH 1): both ends are evaluated with no preference for either; reversing a node's
        # representation swaps its ends, so a rule that prefers one end (the old in-edges-first tie) breaks strand symmetry.
        # Two ends that both pass tol but imply different copy numbers are a conflict: the node is left to the fallback
        # (redistribute and reseed skip it too; its edges still count in redistribute's flow check).
        best = None
        for i in nodes:
            if i in assigned or D[i] <= 0:
                continue
            opts = []
            for src in (excl_in(i), excl_out(i)):
                if not src or i in src or not all(s in assigned for s in src):
                    continue
                vals = [x for s in src for x in assigned[s]]
                new, e = _scale(D[i], vals)
                opts.append((e, len(new), sorted(new), src, new))
            if not opts:
                continue
            ok = [o for o in opts if o[0] < tol]
            if len(ok) == 2 and ok[0][1] != ok[1][1]:
                if i not in conflicts:
                    conflicts.add(i)
                    res.log.append(("conflict", i, [ok[0][3], ok[1][3]], min(ok[0][0], ok[1][0])))
                continue
            e, _, _, src, new = min(opts, key=lambda o: o[:3])        # orientation-free: error, copies, depth values
            key = (e, -L[i], i)
            if best is None or key < best[0]:
                best = (key, i, src, new)
        if best is None or not best[0][0] < tol:
            return False
        (e, _, _), i, src, new = best
        assigned[i] = new
        res.conf[i] = "prop"
        res.log.append(("merge", i, list(src), e))
        return True

    def redistribute() -> bool:
        for i in sorted((j for j in assigned if len(assigned[j]) >= 2), key=tie):
            # Phase 1 #1: the end to redistribute over is chosen in a canonical order (sorted neighbour ids), not in-edges first
            conns = next((s for s in sorted([excl_in(i), excl_out(i)]) if s and not all(c in assigned for c in s)), [])
            if not conns or i in conns:
                continue
            cd = assigned[i]
            if len(conns) ** len(cd) > COPY_MAX_ARRANGE:
                continue
            tgt = [len(assigned[c]) if c in assigned else None for c in conns]
            best = None
            for arr in itertools.product(range(len(conns)), repeat=len(cd)):
                bins = [[] for _ in conns]
                for x, b in zip(cd, arr):
                    bins[b].append(x)
                if any(not bn for bn in bins) or any(t is not None and len(bn) != t for bn, t in zip(bins, tgt)):
                    continue
                e = max(_rel_err(sum(bn), D[c]) for bn, c in zip(bins, conns))
                if best is None or e < best[0]:
                    best = (e, bins)
            if best is None or not best[0] < tol:
                continue
            done = False
            for c, bn in zip(conns, best[1]):
                if c in assigned or c in conflicts:     # a conflict node keeps its edge in the flow check, gets no copy here
                    continue
                new, e = _scale(D[c], bn)
                if e < tol:
                    assigned[c] = new
                    res.conf[c] = "prop"
                    res.log.append(("redistribute", c, [i], e))
                    done = True
            if done:
                return True
        return False

    def reseed() -> bool:
        for i in sorted((j for j in nodes if j not in assigned), key=tie):
            if i not in conflicts and L[i] >= min_seed_len and D[i] > 0 and ends_eq1(i):
                set_single(i, "reseed")
                return True
        return False

    while True:
        while True:
            while merge():
                pass
            if not redistribute():
                break
        if not reseed():
            break
    for k, comp in enumerate(comps):
        b = res.base.get(k)
        if b is None:
            use = [i for i in comp if D[i] > 0]
            b = weighted_median([D[i] for i in use], [L[i] for i in use]) if use else 0.0
        for i in comp:
            if i in assigned:
                res.copy[i], res.depths[i] = len(assigned[i]), assigned[i]
            else:
                c = max(1, int(round(D[i] / b))) if b > 0 else 1
                res.copy[i], res.depths[i], res.conf[i] = c, [D[i] / c] * c if D[i] > 0 else [D[i]] * c, "fallback"
    return res


def cp6_verdict(conf, prop_copy: int, reads_copy: int, min_pair_support: int, p) -> str:
    """CP6 (DESIGN_GFA §7.1.3, resolved by §7.5 fix 3): what to do when the copy number a repeat's read pairs imply
    (reads_copy = number of in/out pairs) disagrees with the propagated copy.
    "ok" (they agree); "reads" (conf fallback: the propagated copy is only a guess, use the reads; the closed walk's visit check
    still applies); "copy_override" (conf seed/prop, and every read pair has >= max(p.min_thread, CP6_MIN_OVERRIDE) reads: the
    reads win, logged as a warning); "copy_mismatch" (otherwise, and always when conf is None = no propagation, old behaviour)."""
    if prop_copy == reads_copy:
        return "ok"
    if conf == "fallback":
        return "reads"
    if conf in ("seed", "prop") and min_pair_support >= max(p.min_thread, CP6_MIN_OVERRIDE):
        return "copy_override"
    return "copy_mismatch"
