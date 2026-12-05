"""Copy number of unitigs / nodes (DESIGN 5.4 estimate_copy).

base = length-weighted median depth over unitigs that are not next to a branch (in-degree and out-degree <= 1);
copy = max(1, round(depth / base)). Pure functions on dicts so that they serve the sDBG (S5) and GFA graphs (S10).
"""
from __future__ import annotations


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
