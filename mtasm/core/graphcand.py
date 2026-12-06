"""Step 4: candidates from an external assembly graph (Oatk / Flye / hifiasm GFA), DESIGN_GFA_AND_GRAPH.md §3.3-3.4, §7.1-7.2, §7.5.

candidates_from_graph() has the contract of paths.candidates_from_sdbg(): (cands, unresolved). Every component of the mt
subgraph (contigs.screen.mt_subgraph) is classified in this order (§3.3): too large -> unresolved_part; single-node ring
(u+ -> u+ loop or circ_flag; a u+ -> u- hairpin is not a ring, H1/H2); Flye multi-edge circular path hint; simple multi-node
cycle; linear chain; anything else (theta, branching, repeats) -> copy numbers by flow conservation (copynum.propagate_copy) and,
with reads only, read threading (sdbg.thread.resolve_walks) after conservative noise-edge culling (cull_noise_edges). Without
reads a repeat is never guessed (§5 item 7). Hairpin rules only ever block a ring or demote it (§7.2.2 guard).
"""
from __future__ import annotations
from collections import defaultdict
from mtasm.config import Params
from mtasm.core import circ
from mtasm.copynum import propagate_copy, weighted_median
from mtasm.model import PathCand
from mtasm.io.fastx import revcomp

# Module constants (§3.1: not in Params, the stage hash stays unchanged; Step 6 may move them).
GRAPH_MAX_NODES = 200              # §3.1: a larger mt component is not enumerated (graph_too_large)
GRAPH_MAX_HOPS = 3                 # §3.1: mt_subgraph neighbourhood
GRAPH_NEIGHBOUR_DEPTH_FRAC = 0.1   # §3.1 / §7.1.4: x weighted-median seed depth of the seed's own graph component
SCREEN_MIN_NODE = 500              # §3.2
SCREEN_MAX_BASES = 200_000_000     # §3.2: above this the prefilter keeps only circular / high-depth nodes (+ small components)
SCREEN_DEPTH_MULT = 3.0            # §3.2: depth >= this x global length-weighted median depth (nuclear reference)
SCREEN_SMALL_COMP_BASES = 500_000  # §7.5 fix 2 (was 2_000_000 in §7.1.4)
SCREEN_SMALL_DEPTH_FRAC = 0.5      # §7.5 fix 2: a small component needs circ_flag or max depth >= this x global median
SCREEN_SMALL_BUDGET = 20_000_000   # §7.5 fix 2: total bases let in by the small-component rule, (circ_flag, depth) descending
SCREEN_FIRST_MAX_LEN = 150_000     # R6: big input without usable depth -> first locate_pcg pass on nodes / contigs <= this (or circ_flag)
CULL_FRAC = 0.1                    # §7.2.3: s(e) <= this x top
CULL_MIN_TOP = 5                   # §7.2.3: top >= this
CULL_MAX_ROUNDS = 50               # §7.2.3


def cull_max_abs(p: Params) -> int:
    """§7.5 fix 1: CULL_MAX_ABS = min(1, p.min_thread - 1): only 0/1-read ghost / chimeric edges are ever culled, so a real
    heteroplasmic edge (het_min_reads = 3) is never touched."""
    return min(1, p.min_thread - 1)


# ---------------------------------------------------------------------------------------- graph helpers
def _preds(succ, o):
    return {x ^ 1 for x in succ.get(o ^ 1, ())}


def edge_support(walks, succ) -> dict:
    """{(a, b): reads walking a -> b}, both strands counted (as count_triples)."""
    s: dict = defaultdict(int)
    for w in walks:
        for a, b in zip(w, w[1:]):
            if b in succ.get(a, ()):
                s[(a, b)] += 1
                s[(b ^ 1, a ^ 1)] += 1
    return s


def _undirected_comp(succ, nodes) -> dict:
    adj: dict = {i: set() for i in nodes}
    for o, S in succ.items():
        for v in S:
            if o >> 1 in adj and v >> 1 in adj:
                adj[o >> 1].add(v >> 1)
                adj[v >> 1].add(o >> 1)
    lab: dict = {}
    for i in sorted(nodes):
        if i in lab:
            continue
        lab[i], st = i, [i]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in lab:
                    lab[y] = i
                    st.append(y)
    return lab


def cull_noise_edges(succ: dict, walks, p: Params, core=None):
    """Conservative progressive culling of noise edges (§7.2.3 with the §7.5 fix 1 thresholds). Only with reads.
    An edge a -> b (with its mirror b^1 -> a^1) may go when, seen from one of its two tails x: s(e) <= cull_max_abs(p),
    s(e) <= CULL_FRAC x top(x), top(x) >= CULL_MIN_TOP, and x keeps an out-edge. Never: hairpin edges (o -> o^1, §7.2.2);
    an edge whose removal leaves a seed node (core: gene-bearing node ids) with in- or out-degree 0 or splits seeds that were
    connected. A non-seed low-support dead-end branch (spur) may go. One edge per round (lowest s / top, then ids), at most
    CULL_MAX_ROUNDS. Returns (succ2, pruned [(a, b)]); succ is not modified."""
    succ2 = {o: set(S) for o, S in succ.items()}
    core = set(core or ())
    mx = cull_max_abs(p)
    sup = edge_support(walks, succ)
    nodes = {o >> 1 for o in succ2} | {v >> 1 for S in succ2.values() for v in S}
    pruned = []
    if mx < 0:
        return succ2, pruned
    for _ in range(CULL_MAX_ROUNDS):
        lab0 = _undirected_comp(succ2, nodes)
        best = None
        for x in sorted(succ2):
            out = [y for y in succ2[x] if y != (x ^ 1)]
            if len(out) < 2:
                continue
            top = max(sup.get((x, y), 0) for y in out)
            if top < CULL_MIN_TOP:
                continue
            for y in sorted(out):
                s = sup.get((x, y), 0)
                if s > mx or s > CULL_FRAC * top:
                    continue
                key = (s / top, s, min((x, y), (y ^ 1, x ^ 1)))
                if best is not None and key >= best[0]:
                    continue
                if not _cull_ok(succ2, x, y, core, nodes, lab0):
                    continue
                best = (key, x, y)
        if best is None:
            break
        _, x, y = best
        succ2[x].discard(y)
        succ2.get(y ^ 1, set()).discard(x ^ 1)
        pruned.append((x, y))
    return succ2, pruned


def _cull_ok(succ2, x, y, core, nodes, lab0) -> bool:
    trial = {o: set(S) for o, S in succ2.items()}
    trial[x].discard(y)
    trial.get(y ^ 1, set()).discard(x ^ 1)
    if not trial[x]:
        return False
    for u in core:
        for o in (2 * u, 2 * u + 1):
            if succ2.get(o) and not trial.get(o):
                return False
    if core:
        lab1 = _undirected_comp(trial, nodes)
        grp: dict = {}
        for u in core:
            if u in lab0:
                grp.setdefault(lab0[u], set()).add(lab1[u])
        if any(len(v) > 1 for v in grp.values()):
            return False
    return True


# ---------------------------------------------------------------------------------------- graph -> candidates
class _G:
    """Integer view of an AsmGraph: idx, oriented successors (no hairpins), hairpin tails, overlaps."""

    def __init__(self, g):
        self.g = g
        self.ids = list(g.nodes)
        self.idx = {n: i for i, n in enumerate(self.ids)}
        self.succ: dict = defaultdict(set)
        self.hairpins: set = set()
        self.ov: dict = {}
        for e in g.edges:
            if e.u not in self.idx or e.v not in self.idx:
                continue
            a = 2 * self.idx[e.u] + (0 if e.us else 1)
            b = 2 * self.idx[e.v] + (0 if e.vs else 1)
            if b == a ^ 1:                  # hairpin u+ -> u- (or u- -> u+): its own mirror
                self.hairpins.add(a)
                continue
            self.succ[a].add(b)
            self.succ[b ^ 1].add(a ^ 1)
            self.ov[(a, b)] = self.ov[(b ^ 1, a ^ 1)] = e.overlap

    def node(self, i):
        return self.g.nodes[self.ids[i]]

    def oseq(self, o):
        s = self.node(o >> 1).seq
        return s if o % 2 == 0 else revcomp(s)

    def sub(self, I):
        return {o: {v for v in self.succ.get(o, ()) if v >> 1 in I} for o in [2 * i + d for i in I for d in (0, 1)]}

    def spell(self, path, closed):
        parts = []
        for k, o in enumerate(path):
            s = self.oseq(o)
            if k:
                s = s[max(0, self.ov.get((path[k - 1], o), 0)):]
            parts.append(s)
        seq = "".join(parts)
        cl = self.ov.get((path[-1], path[0]), 0) if closed else 0
        return seq[:len(seq) - cl] if cl > 0 else seq

    def segs(self, path):
        return [(self.ids[o >> 1], "+" if o % 2 == 0 else "-") for o in path]

    def depth_of(self, i):
        n = self.node(i)
        return 0.0 if n.depth_src in ("none", "rd0") else float(n.depth)

    def wdepth(self, I):
        I = list(I)
        tot = sum(self.node(i).length for i in I)
        return sum(self.node(i).depth * self.node(i).length for i in I) / tot if tot else 0.0


def _cycle(G, I, sc):
    """A simple cycle through all of I (every node once, one orientation), else None (§3.3 form 4; a node met in both
    orientations is a fold-back pseudo-ring, H2 -> None)."""
    for i in I:
        if len(sc.get(2 * i, ())) != 1 or len(_preds(sc, 2 * i)) != 1:
            return None
    start = 2 * min(I)
    path, seen, o = [], set(), start
    while True:
        if o >> 1 in seen:
            return None
        seen.add(o >> 1)
        path.append(o)
        o = next(iter(sc[o]))
        if o == start:
            break
        if o >> 1 in seen:
            return None
    return path if seen == set(I) else None


def _chain(G, I, sc):
    """Linear chain (no branch, no cycle) through all of I in walk order, else None (§3.3 form 6)."""
    if any(len(sc.get(o, ())) > 1 for i in I for o in (2 * i, 2 * i + 1)):
        return None
    starts = sorted(2 * i + d for i in I for d in (0, 1) if not _preds(sc, 2 * i + d))
    if not starts:
        return None
    path, seen, o = [], set(), starts[0]
    while o is not None:
        if o >> 1 in seen:
            return None
        seen.add(o >> 1)
        path.append(o)
        S = sc.get(o, ())
        o = next(iter(S)) if S else None
    return path if seen == set(I) else None


def _read_walks(G, I, sc, reads, p, workdir):
    """§3.4: map reads to the segments of I, join consecutive hits of a read when they are linked in sc, else cut."""
    from mtasm.core import circ
    refs = {G.ids[i]: G.node(i).seq for i in sorted(I)}
    pafs = circ.map_reads(refs, reads, p, workdir=workdir)
    by: dict = defaultdict(list)
    for name, al in pafs.items():
        i = G.idx[name]
        for a in al:
            by[a.qname].append((a.qstart, 2 * i + (0 if a.strand == "+" else 1)))
    walks = []
    for q in sorted(by):
        cur = []
        for _, o in sorted(by[q]):
            if cur and o == cur[-1]:
                continue
            if cur and o not in sc.get(cur[-1], ()):
                if len(cur) > 1:
                    walks.append(cur)
                cur = []
            cur.append(o)
        if len(cur) > 1:
            walks.append(cur)
    return walks


def _parts(G, I, p, reason, cands):
    for i in sorted(I, key=lambda j: (-G.node(j).length, j)):
        n = G.node(i)
        if n.length >= p.cand_min_len:
            cands.append(PathCand(id=f"c{len(cands)}", seq=n.seq, length=n.length, steps=[(i, 0)], kind="unresolved_part",
                                  depth=n.depth, source="graph", reason=reason, segs=[(n.id, "+")]))


def _repeats(G, path, copy) -> list:
    pos, out = 0, []
    for k, o in enumerate(path):
        n = G.node(o >> 1).length
        ov = max(0, G.ov.get((path[k - 1], o), 0)) if k else 0
        s, e = pos - ov, pos + n - ov
        if copy.get(o >> 1, 1) >= 2:
            out.append((max(0, s), e))
        pos = e
    return out


# ---------------------------------------------------------------------------------------- R6: allelic bubble collapse
BUBBLE_MAX_NODES = 12      # interior nodes of one bubble region
BUBBLE_MAX_PATHS = 32      # source -> sink paths enumerated
BUBBLE_FLOW_TOL = 0.35     # |sum of arm depths across a cut - flank depth| <= this x flank depth


def _superbubble(sc, pr, s):
    """Onodera-style superbubble from oriented node s: (sink, interior oriented nodes) or None. The sink may be s itself
    (returned as -1: the region closes a ring back onto s). No cycle, tip or fold-back (a node in both orientations) inside."""
    if len(sc.get(s, ())) < 2:
        return None

    def nxt(v):
        return {-1 if u == s else u for u in sc.get(v, ())}

    def prv(u):
        return pr.get(s if u == -1 else u, set())
    visited, seen, stack = set(), {s}, [s]
    while stack:
        v = stack.pop()
        visited.add(v)
        seen.discard(v)
        if len(visited) > BUBBLE_MAX_NODES + 1 or (v ^ 1) in visited and v != s:
            return None
        out = nxt(v)
        if not out:
            return None                                   # tip
        for u in out:
            if u in visited:
                return None                               # cycle inside the region
            seen.add(u)
            if all(q in visited for q in prv(u)):
                stack.append(u)
        if len(stack) == 1 and seen == {stack[0]}:
            t = stack[0]
            interior = visited - {s}
            if t != -1 and (t in sc.get(t, ()) or (t ^ 1) in interior or (s ^ 1) in interior):
                return None
            if t == -1 and (s ^ 1) in interior:
                return None
            return t, interior
    return None


def _bubble_paths(sc, s, t, interior):
    """Every s -> t path through interior (lists of interior oriented nodes), at most BUBBLE_MAX_PATHS (else None)."""
    end = s if t == -1 else t
    out = []
    st = [(s, [])]
    while st:
        v, path = st.pop()
        for u in sorted(sc.get(v, ())):
            if u == end:                    # R7 M7: a direct s -> t edge is the empty (deletion) arm; collapse rejects it
                out.append(path)
                if len(out) > BUBBLE_MAX_PATHS:
                    return None
            elif u in interior and u not in path:
                st.append((u, path + [u]))
    return out


BUBBLE_HOMOLOGY_K = 15
BUBBLE_HOMOLOGY_MIN_ARM = 200       # shorter arms (SNP / small-indel nodes) carry too few k-mers; length + flow decide alone


def _kmers(s: str, k: int = BUBBLE_HOMOLOGY_K) -> set:
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def _arms_allelic(G, best, paths, drop, p: Params) -> bool:
    """R7 H1: arms of a bubble are alleles (heteroplasmy / error arms) only when every other arm shares >= bubble_arm_min_shared
    of its 15-mers with the kept arm (same strand; real heteroplasmic arms 0.97-0.99, two unrelated chromosomes joined by a
    shared segment ~0) and no dropped node carries a gene the kept arm lacks. bubble_arm_min_shared = 0: R6 (no check)."""
    thr = getattr(p, "bubble_arm_min_shared", 0.5)
    if thr <= 0:
        return True
    keep_genes = {h.gene.upper() for o in best for h in (G.node(o >> 1).genes or ())}
    if {h.gene.upper() for i in drop for h in (G.node(i).genes or ())} - keep_genes:
        return False
    a = G.spell(best, closed=False)
    ka = _kmers(a)
    for x in paths:
        if x is best:
            continue
        b = G.spell(x, closed=False)
        if min(len(a), len(b)) < BUBBLE_HOMOLOGY_MIN_ARM:
            continue
        kb = _kmers(b)
        if not ka or not kb or len(ka & kb) / min(len(ka), len(kb)) < thr:
            return False
    return True


def collapse_bubbles(G, I, sc, depth, p: Params) -> tuple:
    """R6: collapse simple allelic bubbles (heteroplasmic SNP / small-indel alleles, sequencing-error arms) before copy
    propagation. A superbubble s -> t inside I is collapsed onto its best arm when
      - no interior node touches anything outside the region (superbubble property, cycles / tips / fold-backs excluded),
      - every arm has >= 1 interior node and arm lengths agree within max(bubble_len_tol_abs, bubble_len_tol_rel x longest),
      - flow says the arms are alternatives, not copies: the depths of the arm nodes next to s, and of those next to t,
        each sum to the flank depth (depth(s), depth(t)) within BUBBLE_FLOW_TOL; two real copies would sum to ~2x flank,
      - depths are known (> 0); without depth nothing is collapsed.
    Kept arm: highest bottleneck depth (min depth on the arm), then highest length-weighted depth, then longest arm, then
    the smallest strand-canonical arm sequence (R7: deterministic on 50/50 ties, same choice from either strand, independent
    of GFA input order; sources are visited in segment-name order). Returns (I2, sc2, notes)
    with the other interior nodes removed; notes list each collapsed bubble."""
    notes = []
    I = set(I)
    for _ in range(len(I)):
        pr: dict = defaultdict(set)
        for a, S in sc.items():
            for b in S:
                pr[b].add(a)
        done = False
        for s in sorted(sc, key=lambda o: (G.ids[o >> 1], o & 1)):    # R7: by segment name, not input (index) order
            sb = _superbubble(sc, pr, s)
            if sb is None:
                continue
            t, interior = sb
            paths = _bubble_paths(sc, s, t, interior)
            if not paths or len(paths) < 2 or any(not x for x in paths):
                continue
            end = s if t == -1 else t
            lens = []
            for x in paths:
                full = [s] + x + [end]
                lens.append(sum(G.node(o >> 1).length for o in x) - sum(G.ov.get((a, b), 0) for a, b in zip(full, full[1:])))
            if max(lens) - min(lens) > max(p.bubble_len_tol_abs, p.bubble_len_tol_rel * max(max(lens), 1)):
                continue
            ds, dt = depth.get(s >> 1, 0.0), depth.get(end >> 1, 0.0)
            if ds <= 0 or dt <= 0 or any(depth.get(o >> 1, 0.0) <= 0 for o in interior):
                continue
            first = {o for o in interior if o in sc.get(s, ())}
            last = {o for o in interior if end in sc.get(o, ())}
            if abs(sum(depth[o >> 1] for o in first) - ds) > BUBBLE_FLOW_TOL * ds or \
                    abs(sum(depth[o >> 1] for o in last) - dt) > BUBBLE_FLOW_TOL * dt:
                continue

            def score(x):
                L = sum(G.node(o >> 1).length for o in x)
                return (min(depth[o >> 1] for o in x), sum(depth[o >> 1] * G.node(o >> 1).length for o in x) / max(L, 1))

            def rank(x):
                # R7: deterministic, strand-symmetric tie-break (-depth, -length, seq): bottleneck depth, length-weighted
                # depth (rounded: the float sum order differs between the two strands), arm length, then the arm's
                # strand-canonical spelling and segment names; never the node index / input order of the GFA.
                b, w = score(x)
                a = G.spell(x, closed=False)
                return (-b, -round(w, 6), -len(a), min(a, revcomp(a)), sorted(G.ids[o >> 1] for o in x))
            best = min(paths, key=rank)
            drop = {o >> 1 for o in interior} - {o >> 1 for o in best}
            if not drop:
                continue
            if not _arms_allelic(G, best, paths, drop, p):     # R7 H1: arms must be homologous and carry the same genes
                continue
            notes.append({"source": G.segs([s])[0], "sink": G.segs([end])[0], "kept": G.segs(best),
                          "dropped": sorted(G.ids[i] for i in drop), "arm_lengths": sorted(lens),
                          "flank_depth": [ds, dt], "kept_depth": round(score(best)[0], 1)})
            I -= drop
            sc = G.sub(I)
            done = True
            break
        if not done:
            break
    return I, sc, notes


def candidates_from_graph(g, p: Params, reads=None, workdir=None) -> tuple:
    """External GFA -> (cands, unresolved), same contract as paths.candidates_from_sdbg (DESIGN_GFA §3.3).
    Seeds are the nodes carrying gene hits (Node.genes, filled by contigs.screen.screen_graph); when no node has any,
    screen_graph is run here. Optional g.circ_paths ([[(seg, '+'|'-'), ...]], Flye multi-edge circular paths) are tried as
    form 3. Every candidate has source='graph' and segs with the original segment names."""
    from mtasm.contigs.screen import mt_subgraph, screen_graph
    from mtasm.core.paths import _circ_or_linear
    from mtasm.sdbg.thread import resolve_walks
    seeds = {n.id for n in g.nodes.values() if n.genes}
    if not seeds:
        seeds, _ = screen_graph(g, p, workdir)
    cands, unres = [], []
    if not seeds:
        return cands, unres
    G = _G(g)
    hints = [[(G.idx[s], k) for s, k in hp] for hp in (getattr(g, "circ_paths", None) or [])
             if all(s in G.idx for s, _ in hp)]
    for C in mt_subgraph(g, seeds, p):
        I = {G.idx[n] for n in C}
        core = {G.idx[n] for n in C & seeds}
        if len(I) > GRAPH_MAX_NODES:                                            # form 1
            unres.append({"reason": "graph_too_large", "n_nodes": len(I), "length": sum(G.node(i).length for i in I)})
            _parts(G, I, p, "graph_too_large", cands)
            continue
        sc = G.sub(I)
        hp_tails = {o for o in G.hairpins if o >> 1 in I}
        if len(I) == 1:                                                         # form 2
            i = next(iter(I))
            n = G.node(i)
            if 2 * i in sc.get(2 * i, ()) or n.circ_flag:
                loop = 2 * i in sc.get(2 * i, ())
                seq = G.spell([2 * i], closed=loop)
                if loop and G.ov.get((2 * i, 2 * i), 0) <= 0 and getattr(p, "graph_ring_trim", "loop_overlap") != "always":
                    # R7 H3: the assembler closed the ring with a 0-overlap loop: its spelling is the molecule; only a tandem
                    # multimer is reduced. Terminal similarity alone (U + X + U, two genuine repeat copies) is not trimmed.
                    td = circ.tandem_cut(seq, p)
                    seq = td.seq if td is not None else seq
                else:
                    seq, _, _ = circ.circularize(seq, p)    # R6: a multimer (tandem) or a residual end overlap left by a wrong L overlap
                cands.append(PathCand(id=f"c{len(cands)}", seq=seq, length=len(seq), steps=[(i, 0)], circular_graph=True,
                                      kind="ring", depth=n.depth, source="graph", segs=[(n.id, "+")]))
                continue
        hit = None                                                              # form 3
        for hp in hints:
            if {i for i, _ in hp} <= I:
                path = [2 * i + (0 if k == "+" else 1) for i, k in hp]
                if all(path[(k + 1) % len(path)] in sc.get(path[k], ()) for k in range(len(path))):
                    hit = path
                    break
        if hit is not None:
            seq = G.spell(hit, closed=True)
            cands.append(PathCand(id=f"c{len(cands)}", seq=seq, length=len(seq), steps=[(o >> 1, o & 1) for o in hit],
                                  circular_graph=True, kind="resolved", depth=G.wdepth(I), source="graph", segs=G.segs(hit)))
            continue
        cyc = _cycle(G, I, sc) if len(I) > 1 else None                          # form 4
        if cyc is not None:
            seq = G.spell(cyc, closed=True)
            cands.append(PathCand(id=f"c{len(cands)}", seq=seq, length=len(seq), steps=[(o >> 1, o & 1) for o in cyc],
                                  circular_graph=True, kind="ring", depth=G.wdepth(I), source="graph", segs=G.segs(cyc)))
            continue
        ch = _chain(G, I, sc)                                                   # form 6
        if ch is not None:
            seq = G.spell(ch, closed=False)
            hp_end = (ch[-1] in hp_tails) or ((ch[0] ^ 1) in hp_tails)
            steps = [(o >> 1, o & 1) for o in ch]
            x = None if hp_end else _circ_or_linear(f"c{len(cands)}", seq, G.wdepth(I), p, "graph", steps, segs=G.segs(ch))
            if hp_end and len(seq) >= p.cand_min_len:                          # H2: a hairpin end is never closed into a ring
                x = PathCand(id=f"c{len(cands)}", seq=seq, length=len(seq), steps=steps, kind="linear", depth=G.wdepth(I),
                             source="graph", reason="hairpin_end", segs=G.segs(ch))
            if x is not None:
                cands.append(x)
            continue
        # form 5: theta / multi-ring / repeats
        depth = {i: G.depth_of(i) for i in I}
        I2, scb, bnotes = collapse_bubbles(G, I, sc, depth, p)        # R6: allelic bubbles first
        if bnotes:
            cyc = _cycle(G, I2, scb) if len(I2) > 1 else None
            if cyc is None and len(I2) == 1:
                i = next(iter(I2))
                cyc = [2 * i] if 2 * i in scb.get(2 * i, ()) else None
            if cyc is not None:
                seq = G.spell(cyc, closed=True)
                cands.append(PathCand(id=f"c{len(cands)}", seq=seq, length=len(seq), steps=[(o >> 1, o & 1) for o in cyc],
                                      circular_graph=True, kind="resolved", depth=G.wdepth(I2), source="graph",
                                      segs=G.segs(cyc)))
                unres.append({"reason": "resolved_with_notes", "n_nodes": len(I), "length": sum(G.node(i).length for i in I),
                              "bubbles_collapsed": bnotes})
                continue
            ch = _chain(G, I2, scb)
            if ch is not None and not ((ch[-1] in hp_tails) or ((ch[0] ^ 1) in hp_tails)):
                x = _circ_or_linear(f"c{len(cands)}", G.spell(ch, closed=False), G.wdepth(I2), p, "graph",
                                    [(o >> 1, o & 1) for o in ch], segs=G.segs(ch))
                if x is not None:
                    cands.append(x)
                unres.append({"reason": "resolved_with_notes", "n_nodes": len(I), "length": sum(G.node(i).length for i in I),
                              "bubbles_collapsed": bnotes})
                continue
            I, sc, core = I2, scb, core & I2
            depth = {i: depth[i] for i in I}
        length = {i: G.node(i).length for i in I}
        sc2, pruned = sc, []
        if reads is not None:
            walks = _read_walks(G, I, sc, reads, p, workdir)
            sc2, pruned = cull_noise_edges(sc, walks, p, core=core)
        cp = propagate_copy(depth, length, sc2, core=core)
        ent = {"reason": "repeat_conflict", "n_nodes": len(I), "length": sum(length.values()),
               "copy": {G.ids[i]: c for i, c in sorted(cp.copy.items())},
               "copy_conf": {G.ids[i]: c for i, c in sorted(cp.conf.items())}}
        if bnotes:
            ent["bubbles_collapsed"] = bnotes
        if reads is None:
            unres.append(ent)
            _parts(G, I, p, "repeat_conflict", cands)
            continue
        ent["pruned_edges"] = [(G.segs([a])[0], G.segs([b])[0]) for a, b in pruned]
        res = resolve_walks(sc2, depth, length, walks, p, core=core, cp=cp)
        if res.warnings:
            ent["warnings"] = res.warnings
        if res.status == "resolved" and res.path:
            seq = G.spell(res.path, closed=True)
            cands.append(PathCand(id=f"c{len(cands)}", seq=seq, length=len(seq), steps=[(o >> 1, o & 1) for o in res.path],
                                  circular_graph=True, kind="resolved", repeats=_repeats(G, res.path, res.copy),
                                  depth=G.wdepth(I), source="graph", segs=G.segs(res.path)))
            if pruned or res.warnings:
                unres.append(dict(ent, reason="resolved_with_notes"))
            continue
        ent["reason"] = res.reason or "repeat_conflict"
        ent["thread_unresolved"] = res.unresolved
        unres.append(ent)
        _parts(G, I, p, "repeat_conflict", cands)
    return cands, unres
