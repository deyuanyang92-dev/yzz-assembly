"""Syncmer-space de Bruijn graph (DESIGN 5.3).

Node = canonical tuple of ell consecutive syncmers; edge = two tuples that are adjacent windows (overlap ell-1
syncmers) in some read. Error correction = count filter (min_count = max(min_abs, round(rel_min * D))), then unitig
construction, tip and bubble removal, and multi-scale ell. Oriented node id: o = 2*node + dir (dir 1 = the canonical
tuple is the reverse of the tuple as read); o ^ 1 flips orientation. Oriented unitig id: ou = 2*uid + (0 | 1).
"""
from __future__ import annotations
from collections import defaultdict
from dataclasses import dataclass, field
import numpy as np
from mtasm.config import Params
from mtasm.model import AsmGraph, Edge, Node
from mtasm.sdbg.syncmer import sketch_many

_M = np.uint64(0x9E3779B97F4A7C15 | 1)


@dataclass
class Unitig:
    id: int
    path: list
    cyclic: bool
    depth: float


@dataclass
class Component:
    id: int
    ell: int
    sdbg: "SDBG"
    uids: list
    cyclic: bool            # one unitig that closes on itself
    branches: int
    n_unitigs: int
    total_len: int = 0      # sum of spelled unitig lengths (bp)
    dead_ends: int = 0      # oriented unitig ends with no successor (cyclic unitigs have none)
    net_len: int = 0        # total_len minus the overlap bp of the unitig-to-unitig links (about the assembly size)
    reads: list = field(default_factory=list)   # global read indices with a retained window here
    family: int = -1                # S4b: id of the l0 component this one descends from (rings of one family share sequence, e.g. minicircles)
    origin: str = "base"            # base | refine | harvest
    family_hub: "Component | None" = None   # the l0 component of the family (S5 counts cross-ring reads on it)
    removed_branches: list = field(default_factory=list)   # S4b F3: weak arms deleted anywhere in the family's graphs
    residual: list = field(default_factory=list)           # hub leftovers fully covered by harvested rings (kept for S5), on the hub
    overlaps_harvest: float | None = None

    @property
    def resolved(self) -> bool:
        return self.branches == 0


class SDBG:
    def __init__(self, seqs, sk, p: Params, ell: int, read_ids, depth=None, counter=None, min_count_floor: int = 0):
        """counter: a one-item list shared by every SDBG of one assemble() run (and its thread rebuilds) that numbers the tags
        l<ell>_<n>; None starts a fresh one. Phase 1 #5: no process-wide counter, so tags do not depend on earlier runs.
        min_count_floor: lower bound of min_count (partial3 B): a rebuild at a larger ell passes its parent graph's min_count
        (rebuild_floor) so the count filter never drops below the parent's; 0 = no floor (first ell, old behaviour)."""
        self.p, self.ell, self.k = p, ell, p.sync_k
        self.min_count_floor = int(min_count_floor or 0)
        self.depth_hint = depth     # caller's (read-depth) hint; NOT used for thresholds (units differ, review M2)
        self.removed_branches: list = []   # weak bubble arms deleted by simplify (for the heterogeneity report)
        self.depth_top_n = 0
        self.seqs, self.sk, self.read_ids = seqs, sk, list(read_ids)
        self.counter = counter if counter is not None else [0]
        self.counter[0] += 1
        self.tag = f"l{ell}_{self.counter[0]}"
        self.seq_cache: dict = {}
        self.uts: list = []
        self.succ: dict = {}
        self.ov: dict = {}
        self._index()
        self._count(depth)
        self._edges()
        self.simplify()

    # ------------------------------------------------------------ index and counting
    def _index(self):
        lens = np.array([len(a) for a in self.sk], dtype=np.int64)
        self.H = np.concatenate([a["hash"] for a in self.sk]) if len(self.sk) else np.empty(0, np.uint64)
        self.POS = np.concatenate([a["pos"] for a in self.sk]).astype(np.int64) if len(self.sk) else np.empty(0, np.int64)
        self.rid = np.repeat(np.arange(len(self.sk), dtype=np.int64), lens)

    def _count(self, depth):
        ell, p = self.ell, self.p
        n = len(self.H)
        nW = n - ell + 1
        self.nW = max(nW, 0)
        self.Nn = 0
        self.wnode = np.empty(0, np.int64)
        self.wdir = np.empty(0, np.int8)
        self.cnt = np.empty(0, np.int64)
        self.alive = np.empty(0, bool)
        self.min_count_own = p.min_abs          # min_count without the floor (rebuild_variants: is the floor binding?)
        self.min_count = max(p.min_abs, self.min_count_floor)
        if nW <= 0:
            return
        hf = np.zeros(nW, np.uint64)
        hr = np.zeros(nW, np.uint64)
        with np.errstate(over="ignore"):
            for j in range(ell):
                hf = hf * _M + self.H[j:j + nW]
                hr = hr * _M + self.H[ell - 1 - j:ell - 1 - j + nW]
        valid = self.rid[:nW] == self.rid[ell - 1:ell - 1 + nW]
        key = np.minimum(hf, hr)
        wdir = (hr < hf).astype(np.int8)
        wnode = np.full(nW, -1, np.int64)
        if valid.any():
            uniq, inv, cnt = np.unique(key[valid], return_inverse=True, return_counts=True)
            wnode[valid] = inv
        else:
            cnt = np.empty(0, np.int64)
        rho = 2.0 / (p.sync_k - p.sync_s + 1) * p.sync_delta      # syncmers per bp
        self.depth_top_n = max(p.sdbg_depth_top_min, int(round(p.sdbg_depth_top_bp * rho)))
        top = np.sort(cnt)[::-1][:self.depth_top_n]
        D = float(np.median(top)) if len(top) else 0.0
        # first window of each node -> span in bp (for bubble arm lengths)
        self.node_first = np.zeros(len(cnt), np.int64)
        if valid.any():
            vi = np.flatnonzero(valid)
            _, fi = np.unique(key[valid], return_index=True)
            self.node_first = vi[fi]
        self.depth_est = D
        self.min_count_own = max(p.min_abs, int(round(p.rel_min * D)))
        self.min_count = max(self.min_count_own, self.min_count_floor)
        self.wnode, self.wdir, self.cnt = wnode, wdir, cnt
        self.Nn = len(cnt)
        self.alive = cnt >= self.min_count

    def win_o(self) -> np.ndarray:
        """Oriented node id per window, -1 where the window is invalid or its node was removed."""
        if self.nW == 0:
            return np.empty(0, np.int64)
        ok = self.wnode >= 0
        ok[ok] = self.alive[self.wnode[ok]]
        return np.where(ok, 2 * np.maximum(self.wnode, 0) + self.wdir, -1)

    def _edges(self):
        self.out = defaultdict(set)
        for n in np.flatnonzero(self.alive):
            self.out[2 * int(n)] = set()
            self.out[2 * int(n) + 1] = set()
        wo = self.win_o()
        if len(wo) < 2:
            return
        a, b = wo[:-1], wo[1:]
        ok = (a >= 0) & (b >= 0)
        f = np.flatnonzero(ok)
        if len(f) == 0:
            return
        ov = self.POS[f + self.ell - 1] + self.k - self.POS[f + 1]
        ea, eb = a[f], b[f]
        A = np.concatenate([ea, eb ^ 1])
        B = np.concatenate([eb, ea ^ 1])
        OV = np.concatenate([ov, ov])
        key = A * (2 * self.Nn) + B
        uniq, first, cnt = np.unique(key, return_index=True, return_counts=True)
        keep = cnt >= self.min_count
        for kk, fi in zip(uniq[keep], first[keep]):
            x, y = divmod(int(kk), 2 * self.Nn)
            self.out[x].add(y)
            self.ov[(x, y)] = int(OV[fi])

    # ------------------------------------------------------------ unitigs and clean-up
    def _unitigs(self):
        seen = set()
        uts = []
        for n in np.flatnonzero(self.alive):
            n = int(n)
            if n in seen:
                continue
            o0 = 2 * n
            fwd, cyc, cur = [o0], False, o0
            seen.add(n)
            while True:
                su = self.out[cur]
                if len(su) != 1:
                    break
                nx = next(iter(su))
                if len(self.out[nx ^ 1]) != 1:
                    break
                if (nx >> 1) in seen:
                    cyc = nx == o0
                    break
                fwd.append(nx)
                seen.add(nx >> 1)
                cur = nx
            if cyc:
                path = fwd
            else:
                back, cur = [], o0 ^ 1
                while True:
                    su = self.out[cur]
                    if len(su) != 1:
                        break
                    nx = next(iter(su))
                    if len(self.out[nx ^ 1]) != 1 or (nx >> 1) in seen:
                        break
                    back.append(nx)
                    seen.add(nx >> 1)
                    cur = nx
                path = [x ^ 1 for x in reversed(back)] + fwd
            dep = float(np.median(self.cnt[[x >> 1 for x in path]]))
            uts.append(Unitig(len(uts), path, cyc, dep))
        start_of = {}
        for u in uts:
            start_of[u.path[0]] = 2 * u.id
            start_of[u.path[-1] ^ 1] = 2 * u.id + 1
        succ = {}
        for u in uts:
            succ[2 * u.id] = {start_of[x] for x in self.out[u.path[-1]] if x in start_of}
            succ[2 * u.id + 1] = {start_of[x] for x in self.out[u.path[0] ^ 1] if x in start_of}
        return uts, succ

    def _span(self, n: int) -> int:
        w = int(self.node_first[n])
        return int(self.POS[w + self.ell - 1]) + self.k - int(self.POS[w])

    def _bp_len(self, u) -> int:
        # approximate unitig length in bp: first tuple span + sum of (next span - overlap)
        P = u.path
        tot = self._span(P[0] >> 1)
        for a, b in zip(P[:-1], P[1:]):
            tot += self._span(b >> 1) - max(0, self.ov.get((a, b), 0))
        return tot

    def _path_syn(self, path) -> set:
        s = set()
        for o in path:
            w = int(self.node_first[o >> 1])
            s.update(int(x) for x in self.H[w:w + self.ell])
        return s

    def _weak_strong(self, a, b):
        """(weak, strong) of two bubble arms: lower depth is weak; ties broken by syncmer count, then path (deterministic)."""
        key = lambda u: (u.depth, len(self._path_syn(u.path)), tuple(u.path))
        return (a, b) if key(a) <= key(b) else (b, a)

    def _bad_unitigs(self, uts, succ):
        p, ell = self.p, self.ell
        kill = set()
        for u in uts:
            if u.cyclic or ell + len(u.path) - 1 >= p.tip_len_mult * ell:
                continue
            for s in (0, 1):
                ou = 2 * u.id + s
                if succ[ou] or not succ[ou ^ 1]:
                    continue
                sib = set()
                for y in succ[ou ^ 1]:
                    sib |= succ[y ^ 1]
                sib.discard(ou)
                sib = {x for x in sib if x >> 1 != u.id}
                if sib and u.depth < p.tip_rel * max(uts[x >> 1].depth for x in sib):
                    kill.add(u.id)
        for ou, S in succ.items():
            S = [x for x in S if x >> 1 != ou >> 1]
            for i in range(len(S)):
                for j in range(i + 1, len(S)):
                    b, c = S[i], S[j]
                    ub, uc = uts[b >> 1], uts[c >> 1]
                    # The two orientations of one unitig can form an apparent
                    # bubble at an inverted terminal repeat.  They are one
                    # physical arm, never alternative homologous arms.
                    if b >> 1 == c >> 1 or ub.cyclic or uc.cyclic or len(succ[b]) != 1 or succ[b] != succ[c]:
                        continue
                    if {y ^ 1 for y in succ[b ^ 1]} != {ou} or {y ^ 1 for y in succ[c ^ 1]} != {ou}:
                        continue
                    weak, strong = self._weak_strong(ub, uc)
                    collapse = p.bubble_collapse_homologous
                    if not collapse and not weak.depth < p.bubble_rel * strong.depth:
                        continue                # old behaviour (flag off): fixed depth-ratio gate
                    lw, ls = self._bp_len(weak), self._bp_len(strong)
                    if abs(lw - ls) > max(p.bubble_len_tol_abs, p.bubble_len_tol_rel * max(lw, ls)):
                        continue                # arms of different length (structural variant): keep
                    if p.bubble_min_shared > 0:      # S4b F2: arms that share no interior syncmers are different molecules: keep
                        ex = self._path_syn(uts[ou >> 1].path)
                        for y in succ[b]:
                            ex |= self._path_syn(uts[y >> 1].path)
                        iw, is_ = self._path_syn(weak.path) - ex, self._path_syn(strong.path) - ex
                        if len(is_) >= p.bubble_min_interior and len(iw & is_) / max(1, len(iw | is_)) < p.bubble_min_shared:
                            continue
                    # homologous (shared interior syncmers, or too few interior syncmers to tell: SNV / indel type): the weak arm is a
                    # haplotype of the strong one whatever the depth ratio (S9 review A); call_variants reports it as a variant
                    if weak.id not in kill:
                        self.removed_branches.append({"kind": "bubble", "depth": weak.depth, "strong_depth": strong.depth,
                                                      "depth_ratio": round(weak.depth / max(strong.depth, 1e-9), 3),
                                                      "reason": "homologous_collapse" if collapse else "depth_ratio",
                                                      "len_bp": lw, "strong_len_bp": ls, "ell": self.ell,
                                                      "entry_unitig_end": int(ou),
                                                      "entry_node": int(uts[ou >> 1].path[0] >> 1)})
                        kill.add(weak.id)
        return kill

    def _drop_node(self, n: int):
        self.alive[n] = False
        for o in (2 * n, 2 * n + 1):
            for t in self.out.pop(o, set()):
                if t in self.out:
                    self.out[t ^ 1].discard(o ^ 1)
        for o in (2 * n, 2 * n + 1):
            for t in list(self.out):
                pass  # in-edges are the twins of out-edges of o^1, removed above

    def simplify(self):
        for _ in range(self.p.sdbg_rounds):
            uts, succ = self._unitigs()
            kill = self._bad_unitigs(uts, succ)
            if not kill:
                break
            for uid in kill:
                for o in uts[uid].path:
                    if self.alive[o >> 1]:
                        self._drop_node(o >> 1)
        self.uts, self.succ = self._unitigs()
        self.wo = self.win_o()
        self.scratch = np.full(2 * max(self.Nn, 1), -1, np.int32)
        self.seq_cache.clear()

    # ------------------------------------------------------------ components
    def components(self, spell: bool = True) -> list:
        from mtasm.sdbg.spell import spell_unitig
        par = list(range(len(self.uts)))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for ou, S in self.succ.items():
            for v in S:
                par[find(ou >> 1)] = find(v >> 1)
        groups = defaultdict(list)
        for u in self.uts:
            groups[find(u.id)].append(u.id)
        node_comp = {}
        comps = []
        for i, (_, uids) in enumerate(sorted(groups.items())):
            uidset = set(uids)
            br = sum(1 for ou, S in self.succ.items() if (ou >> 1) in uidset and len({x for x in S if x >> 1 != ou >> 1}) > 1)
            cyc = len(uids) == 1 and self.uts[uids[0]].cyclic
            c = Component(i, self.ell, self, uids, cyc, br, len(uids))
            c.dead_ends = sum(1 for ou, S in self.succ.items() if (ou >> 1) in uidset and not S)
            if spell:
                c.total_len = sum(len(spell_unitig(self, u) or "") for u in uids)
                ovs = 0
                for ou, S in self.succ.items():
                    if (ou >> 1) in uidset:
                        for v in S:
                            if (ou >> 1) != (v >> 1) and (ou, v) <= (v ^ 1, ou ^ 1):
                                a = self.uts[ou >> 1].path[-1] if ou % 2 == 0 else self.uts[ou >> 1].path[0] ^ 1
                                b = self.uts[v >> 1].path[0] if v % 2 == 0 else self.uts[v >> 1].path[-1] ^ 1
                                ovs += max(0, self.ov.get((a, b), 0))
                c.net_len = c.total_len - ovs
            comps.append(c)
            for u in uids:
                for o in self.uts[u].path:
                    node_comp[o >> 1] = i
        wo = self.wo
        if len(wo):
            idx = np.flatnonzero(wo >= 0)
            seen = set()
            for f in idx:
                key = (int(self.rid[f]), node_comp.get(int(wo[f] >> 1), -1))
                if key[1] >= 0 and key not in seen:
                    seen.add(key)
                    comps[key[1]].reads.append(self.read_ids[key[0]])
        return comps


def build_sdbg(reads, p: Params, ell: int | None = None, depth=None, sketches=None, read_ids=None, counter=None,
               min_count_floor: int = 0) -> SDBG:
    seqs = [r if isinstance(r, str) else r.seq for r in reads]
    sk = sketches if sketches is not None else sketch_many(seqs, p.sync_k, p.sync_s, p.sync_delta)
    rids = read_ids if read_ids is not None else range(len(seqs))
    return SDBG(seqs, sk, p, ell or p.sdbg_ell[0], rids, depth, counter, min_count_floor)


def rebuild_floor(parent: "SDBG", p: Params) -> int:
    """partial3 B (ROOTCAUSE_partial3_opus.md 3 / 5.1): min_count floor for a graph rebuilt from a parent graph's reads at a
    larger ell. With sdbg_inherit_min_count the child keeps max(own, parent.min_count): D falls with ell (fewer, longer
    tuples), so the child's own round(rel_min * D) can drop below the parent's and re-admit error branches the parent had
    removed. Only the rebuild paths (_refine, harvest, thread_component) call this; the first-ell graph and min_abs are
    unchanged. False = old behaviour (each ell computes its own min_count)."""
    return int(parent.min_count) if p.sdbg_inherit_min_count else 0


def floor_binds(g: "SDBG") -> bool:
    """True when g's min_count was raised by its floor, i.e. a build without the floor would differ (REVIEW_partial3_impl MED-1)."""
    return g.min_count > g.min_count_own


def rebuild_variants(build, parent: "SDBG", p: Params) -> list:
    """REVIEW_partial3_impl_opus.md MED-1: the inherited floor is an absolute count that does not scale with ell (longer windows
    are spanned by fewer reads), so on its own it can drop low-copy rings the old per-ell min_count kept. build(floor) -> SDBG.
    Returns [graph with the parent's floor] plus, when that floor binds, [graph without it] (the old graph): callers keep the
    results of both. Switch off: [build(0)] (old behaviour)."""
    f = rebuild_floor(parent, p)
    g2 = build(f)
    return [g2, build(0)] if f and floor_binds(g2) else [g2]


def _synset(comp: Component) -> set:
    """Syncmer hashes on the unitig paths of a component (independent of ell, so comparable across scales)."""
    return comp.sdbg._path_syn([o for u in comp.uids for o in comp.sdbg.uts[u].path])


def _refine(comp: Component, seqs, sk, p: Params, depth, level: int, acc: list | None = None) -> list:
    """Multi-scale: rebuild a branching component at the next ell; keep it only if branches drop and its syncmers survive."""
    if comp.resolved or level >= len(p.sdbg_ell) or not comp.reads:
        return [comp]
    ids = sorted(comp.reads)

    def mk(floor):
        return build_sdbg([seqs[i] for i in ids], p, p.sdbg_ell[level], depth, [sk[i] for i in ids], ids, comp.sdbg.counter, floor)
    floor = rebuild_floor(comp.sdbg, p)
    g2 = mk(floor)
    ok, comps2 = _refine_accept(comp, g2, p)
    if not ok and floor and floor_binds(g2):      # MED-1: the floored rebuild is rejected -> decide on the old (floor-free) one
        g2 = mk(0)
        ok, comps2 = _refine_accept(comp, g2, p)
    if acc is not None:
        acc.append(g2)
    if ok:
        out = []
        for c in comps2:
            out += _refine(c, seqs, sk, p, depth, level + 1, acc)
        return out
    return [comp]


def _refine_accept(comp: Component, g2: "SDBG", p: Params):
    """(accepted, components of g2): branches drop, dead ends do not grow and F4 syncmer retention >= sdbg_scale_keep_frac."""
    comps2 = g2.components()
    # only sub-components with real support count in the branch comparison (noise shards must not veto a good rebuild)
    real = [c for c in comps2 if len(c.reads) >= g2.min_count] or comps2
    br2 = sum(c.branches for c in real)
    dead2 = sum(c.dead_ends for c in real)
    # F4: syncmer retention (a low-copy arm cut away lowers it; noise fragments, whose syncmers are not in the parent, cannot raise it)
    par = _synset(comp)
    kept = set().union(*[_synset(c) for c in comps2]) & par if comps2 else set()
    keep = len(kept) / max(1, len(par))
    return br2 < comp.branches and keep >= p.sdbg_scale_keep_frac and dead2 <= comp.dead_ends, comps2


def _is_dup(a, sa, b, sb, p: Params) -> bool:
    la, lb = a.total_len, b.total_len
    return abs(la - lb) <= p.sdbg_dup_len_tol * max(la, lb) and len(sa & sb) / max(1, len(sa | sb)) >= p.sdbg_dup_jaccard


def assemble(reads, p: Params | None = None, depth=None, sketches=None) -> list:
    """Components of the sDBG at the first ell. Branching components are refined at larger ell (all-or-nothing per level)
    and, with p.sdbg_harvest, additionally searched for rings at every larger ell separately (S4b F1: no single ell suits
    every ring of a multi-ring family); rings are de-duplicated and carry family / origin.
    sketches: precomputed (e.g. lowcx-masked, sdbg/bridge.py) sketches, one per read; _refine and harvest reuse them."""
    p = p or Params()
    seqs = [r if isinstance(r, str) else r.seq for r in reads]
    sk = sketches if sketches is not None else sketch_many(seqs, p.sync_k, p.sync_s, p.sync_delta)
    g = SDBG(seqs, sk, p, p.sdbg_ell[0], range(len(seqs)), None if depth is None else depth, [0])   # run-local tag counter
    base = g.components()
    node_comp = {}
    for i, c in enumerate(base):
        for u in c.uids:
            for o in g.uts[u].path:
                node_comp[o >> 1] = i
    fam_rb = {i: [] for i in range(len(base))}
    for r in g.removed_branches:       # F3: attribute l0 deletions to the family by their entry node (unknown -> every family)
        i = node_comp.get(r.get("entry_node"))
        for j in ([i] if i is not None else list(fam_rb)):
            fam_rb[j].append(r)
    out = []
    for fam, c in enumerate(base):
        c.family, c.origin, c.family_hub = fam, "base", c
        if c.resolved:
            out.append(c)
            continue
        acc: list = []
        harvested, hsyn = [], []
        if p.sdbg_harvest and c.reads:
            ids = sorted(c.reads)
            for ell in p.sdbg_ell[1:]:
                # MED-1: rings of the floored and (when the floor binds) the floor-free rebuild are pooled, duplicates dropped
                gs = rebuild_variants(lambda f: build_sdbg([seqs[i] for i in ids], p, ell, depth, [sk[i] for i in ids], ids,
                                                           g.counter, f), g, p)
                acc.append(gs[-1])          # removed-branch report: the floor-free graph when built (= old report), no double count
                for g2 in gs:
                    for s_ in g2.components():
                        if not s_.cyclic or len(s_.reads) < max(g2.min_count, p.sdbg_harvest_min_reads):
                            continue
                        ss = _synset(s_)
                        if any(_is_dup(s_, ss, h, hs, p) for h, hs in zip(harvested, hsyn)):
                            continue
                        harvested.append(s_)
                        hsyn.append(ss)
        res = _refine(c, seqs, sk, p, depth, 1, acc)
        keep_res = []
        for r in res:
            if r.cyclic:
                sr = _synset(r)
                if any(_is_dup(r, sr, h, hs, p) for h, hs in zip(harvested, hsyn)):
                    continue
            keep_res.append(r)
        for r in keep_res:
            r.origin = "refine" if r is not c else "base"
        for h in harvested:
            h.origin = "harvest"
        if harvested and keep_res:
            U = set().union(*hsyn)
            rs = set().union(*[_synset(r) for r in keep_res])
            cov = len(rs & U) / max(1, len(rs))
            if cov >= p.sdbg_harvest_cover:
                c.residual = keep_res
                keep_res = []
            else:
                for r in keep_res:
                    r.overlaps_harvest = cov
        for gg in acc:
            fam_rb[fam].extend(gg.removed_branches)
        out += harvested + keep_res
        for x in harvested + keep_res:
            x.family, x.family_hub = fam, c
    # global de-duplication of rings (harvest / refine / other families can find the same molecule)
    final, rings, rsyn = [], [], []
    for x in out:
        if x.cyclic:
            sx = _synset(x)
            if any(_is_dup(x, sx, h, hs, p) for h, hs in zip(rings, rsyn)):
                continue
            rings.append(x)
            rsyn.append(sx)
        final.append(x)
    for x in final:
        x.removed_branches = list(fam_rb.get(x.family, []))
    return final


def to_asmgraph(comps, names=None) -> AsmGraph:
    """One Node per unitig (id = <tag>.<uid>, or names["<tag>.<uid>"] when names is given); cyclic unitigs get circ_flag and one
    explicit 0M self-loop (so that Bandage draws a ring); self edges of non-cyclic unitigs and reverse hairpins (u+ -> u-) of any unitig are kept."""
    from mtasm.sdbg.spell import spell_unitig
    G = AsmGraph(source="sdbg", has_reads=True)
    for c in comps:
        g = c.sdbg
        nid = lambda u: (names or {}).get(f"{g.tag}.{u}", f"{g.tag}.{u}")
        for uid in c.uids:
            u = g.uts[uid]
            s = spell_unitig(g, uid) or ""
            G.nodes[nid(uid)] = Node(nid(uid), s, len(s), u.depth, "sdbg", u.cyclic)
            if u.cyclic:
                G.edges.append(Edge(nid(uid), 1, nid(uid), 1, 0))
        for ou in sorted(g.succ):
            for v in sorted(g.succ[ou]):
                if ou >> 1 not in c.uids:
                    continue
                if ou == v and g.uts[ou >> 1].cyclic:
                    continue                                  # same-strand self-loop: the explicit ring self-loop above stands for it (a reverse hairpin u+ -> u- is kept)
                if (ou, v) > (v ^ 1, ou ^ 1):
                    continue
                a = g.uts[ou >> 1].path[-1] if ou % 2 == 0 else g.uts[ou >> 1].path[0] ^ 1
                b = g.uts[v >> 1].path[0] if v % 2 == 0 else g.uts[v >> 1].path[-1] ^ 1
                G.edges.append(Edge(nid(ou >> 1), 1 - ou % 2, nid(v >> 1), 1 - v % 2, max(0, g.ov.get((a, b), 0))))
    return G


def _rc(s: str) -> str:
    from mtasm.io.fastx import revcomp
    return revcomp(s)


CL_MT, CL_REPEAT, CL_OFFPATH = "#66c2a5", "#fc8d62", "#e78ac3"      # Bandage colours: mt single copy / repeated on the path / in an mt component but off the path


def path_in_graph(segs: list, eset: set, circular: bool) -> int:
    """1 if consecutive segments are joined by graph edges and, for a circle, the closing edge last -> first exists.
    segs: [(name, '+'|'-')]; eset: {(u, us, v, vs)} with both orientations of every link (us / vs: 1 = '+')."""
    def link(a, b):
        return (a[0], int(a[1] == "+"), b[0], int(b[1] == "+")) in eset
    return int(bool(segs) and all(link(segs[j], segs[j + 1]) for j in range(len(segs) - 1)) and (not circular or link(segs[-1], segs[0])))


PATHS_TSV_HDR = [
    "# mito.gfa / this table describe the ASSEMBLY GRAPH as it was before polishing and canon rotation (R4).",
    "# graph_length = length of the sequence spelled by walking segs (unpolished). final_length = length of the FASTA record after polish",
    "# (read majority vote, may add / remove bases) and canon (rotation to the COX1 start, maybe reverse complement). polished = yes when polish changed",
    "# at least one base, no when it changed none, NA when the final sequence was not recorded. A FASTA sequence is NOT byte-equal to the spelled path:",
    "# start and strand differ (canon) and graph_length != final_length is normal after polish. segs are in graph order and strand."]
PATHS_TSV_COLS = "replicon\tcand_id\tkind\tverdict\tgraph_length\tsegs\tin_graph_path\treason\tfinal_length\tpolished"


def write_paths_tsv(path, rows: list, finals: list | None) -> None:
    """mito.paths.tsv (atomic). rows: export_graph rows (replicon, cand_id, kind, verdict, graph_length, segs, in_graph_path, reason);
    finals: per row (final_length, polished: bool) once polish / canon ran, else None (-> NA)."""
    import os
    body = list(PATHS_TSV_HDR) + [PATHS_TSV_COLS]
    for i, row in enumerate(rows):
        f = finals[i] if finals and i < len(finals) and finals[i] else None
        extra = (str(f[0]), "yes" if f[1] else "no") if f else ("NA", "NA")
        body.append("\t".join([str(x) for x in row] + list(extra)))
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as fh:
        fh.write("\n".join(body) + "\n")
    os.replace(tmp, str(path))


def export_graph(results, out_dir, mt_keys: set, reps: list, max_bases: int | None = 50_000_000, rep_names: list | None = None) -> dict:
    """GFA 1.0 of the assembly (DESIGN_GFA_AND_GRAPH 2): out_dir/utg.gfa (all non-covered components, deduplicated by id(comp)),
    mito.gfa (components holding a segment of an mt best candidate) and mito.paths.tsv. Names are deterministic (utgNNNNNN[cl]).
    reps: Replicon objects (mt circles + partial); rep_names: their FASTA record names (P lines / paths.tsv use them, else mtN).
    Returns {"names", "stats", "files", "reason", "in_graph": {replicon id: 0|1}}.
    S tags CL (Bandage colour) and LB (label); components of status "covered" are written to mito.gfa when they hold an mt segment."""
    from pathlib import Path
    from mtasm.io.gfa import write_gfa
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    comps, seen, covered = [], set(), []
    for r in results:
        c = r.comp
        if c is None or id(c) in seen:
            continue
        seen.add(id(c))
        (covered if r.status == "covered" else comps).append(c)
    mtset = set(mt_keys)
    comps += [c for c in covered if {f"{c.sdbg.tag}.{u}" for u in c.uids} & mtset]      # keep the breakpoint context of mt (hub) components
    names: dict = {}
    n = 0
    for c in comps:
        for uid in sorted(c.uids):
            key = f"{c.sdbg.tag}.{uid}"
            if key not in names:
                n += 1
                names[key] = f"utg{n:06d}{'c' if c.sdbg.uts[uid].cyclic else 'l'}"
    full, mito = AsmGraph(source="sdbg", has_reads=True), AsmGraph(source="sdbg", has_reads=True)
    tags: dict = {}
    seen_e = {"full": set(), "mito": set()}
    for ci, c in enumerate(comps, 1):
        g = to_asmgraph([c], names)
        is_mt = bool({f"{c.sdbg.tag}.{u}" for u in c.uids} & set(mt_keys))
        for tag, tg in (("full", full),) + ((("mito", mito),) if is_mt else ()):
            for nm, nd in g.nodes.items():
                tg.nodes.setdefault(nm, nd)
            for e in g.edges:
                k = (e.u, e.us, e.v, e.vs, e.overlap)
                if k not in seen_e[tag]:
                    seen_e[tag].add(k)
                    tg.edges.append(e)
        for nm in g.nodes:
            tags[nm] = {"xe": c.ell, "xc": ci}
    seqs = {nm: nd.seq for nm, nd in full.nodes.items()}
    # F1: does the overlap of every link equal the sequences' ends (strand aware)? counted, never corrected
    mism = 0
    for e in full.edges:
        su, sv = seqs.get(e.u) or "", seqs.get(e.v) or ""
        if e.overlap > 0 and su and sv:
            su = su if e.us else _rc(su)
            sv = sv if e.vs else _rc(sv)
            if su[-e.overlap:] != sv[:e.overlap]:
                mism += 1
    eset = {(e.u, e.us, e.v, e.vs) for e in full.edges} | {(e.v, 1 - e.vs, e.u, 1 - e.us) for e in full.edges}

    def tr(best):
        out = []
        for k, s in best.segs:
            if k not in names:
                return []
            out.append((names[k], s))
        return out
    rows, ppaths, in_graph = [], [], {}
    visits: dict = {}
    onpath: dict = {}
    for i, r in enumerate(reps, 1):
        b = getattr(r, "graph_cand", None) or r.best              # graph twin of a seed / flye winner (core.arbitrate.graph_twin)
        segs = tr(b)
        nm = rep_names[i - 1] if rep_names and i <= len(rep_names) and rep_names[i - 1] else f"mt{i}"
        ing = path_in_graph(segs, eset, r.verdict == "circle")       # a circle also needs the closing edge last -> first
        in_graph[r.id] = ing
        rows.append((nm, b.id, b.kind, r.verdict, b.length, ",".join(f"{k}{s}" for k, s in segs), ing, r.reason))     # b.length = graph (unpolished) length
        for k, _ in segs:
            visits[k] = visits.get(k, 0) + 1
            onpath.setdefault(k, []).append(nm)
        if segs and b.kind in ("ring", "resolved"):
            ppaths.append((nm, segs))
    for nm_, nd in mito.nodes.items():                               # Bandage colour + label (unitig gene hits are not tracked per unitig)
        tg = tags.setdefault(nm_, {})
        if nm_ in onpath:
            tg["CL"] = CL_REPEAT if visits[nm_] > 1 else CL_MT
            tg["LB"] = f"{nm_} {nd.depth:.0f}x {'+'.join(onpath[nm_])}"
        else:
            tg["CL"] = CL_OFFPATH
            tg["LB"] = f"{nm_} {nd.depth:.0f}x off-path"
    stats: dict = {"ov_mismatch": mism}
    files: list = []
    reason = ""
    total = sum(nd.length for nd in full.nodes.values())
    if max_bases is not None and total > max_bases:
        reason = "utg_too_large"
        stats["utg"] = {"too_large": True, "bases": total}
    elif full.nodes:
        stats["utg"] = write_gfa(full, out_dir / "utg.gfa", seqs, None, tags)
        files.append("utg.gfa")
    if mito.nodes:
        stats["mito"] = write_gfa(mito, out_dir / "mito.gfa", {nm: nd.seq for nm, nd in mito.nodes.items()}, ppaths, tags)
        files.append("mito.gfa")
        write_paths_tsv(out_dir / "mito.paths.tsv", rows, None)
        files.append("mito.paths.tsv")
    return {"names": names, "stats": stats, "files": files, "reason": reason, "in_graph": in_graph, "rows": rows}
