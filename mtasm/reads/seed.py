"""S8 seed (DESIGN 5.2): syncasm low-c unitigs -> diamond (ann, gencode 5) bait -> taxon vote; weak-seed fallback; protein seed."""
from __future__ import annotations
import os
from dataclasses import dataclass, field
from pathlib import Path
from mtasm import profile as prof, tools
from mtasm.config import Params
from mtasm import genes
from mtasm.core import taxon
from mtasm.io.fastx import read_fastx, write_fasta
from mtasm.io.gfa import parse_gfa_unitigs  # noqa: F401  (moved to io/gfa.py; kept here for compatibility)
from mtasm.reads import sample as smp


@dataclass
class SeedResult:
    status: str = "ok"            # ok | foreign_only | not_found
    bait_fa: str = ""
    ids: list = field(default_factory=list)
    lengths: dict = field(default_factory=dict)     # bait id -> length
    weak: bool = False
    taxon_unchecked: bool = False
    n_unitigs: int = 0
    n_hit: int = 0
    groups: dict = field(default_factory=dict)      # foreign taxa seen (best-hit group -> span), for foreign_only
    mode: str = "syncasm"
    subset_frac: float = 1.0       # fraction of reads syncasm saw (syncasm_max_bases hash subset)
    subset_fallback: str = ""      # subset verdict (foreign_only | not_found) that triggered the full-read re-run
    foreign_ids: list = field(default_factory=list)  # R1-A: unitigs with a diamond hit judged "out" by the taxon vote (export may write them to extras/foreign, never to the mt fasta)
    warnings: list = field(default_factory=list)   # T16a: seed-stage warnings (syncasm_crash_after_utg, taxon_absent_in_db, ...)
    evidence: dict = field(default_factory=dict)   # T16a: seed-stage evidence (syncasm_exit, seed_protein_fallback)
    foreign_retry: str = ""        # R1-A: "weak_in" (a weak seed rescued the run after foreign_only) | "none" (retry found nothing) | "" (not tried / off)


def select_unitigs(uts: list, min_len: int, min_kc_per_bp: float) -> list:
    return [(n, s, kc) for n, s, kc in uts if len(s) >= min_len and kc / max(1, len(s)) >= min_kc_per_bp]


def _hit_ids(fasta, p: Params, wd: Path, tag: str) -> set:
    rows = genes.run_diamond(fasta, genes.db_dir(p) / "ann.dmnd", ["qseqid", "sseqid", "bitscore", "qstart", "qend"],
                             p, wd / f"{tag}.dmd", log=wd / f"diamond_{tag}.log")
    return {r[0] for r in rows}


def _covered_by(query_fa, target_fa, wd: Path, p: Params, tag: str, min_block: int = 200) -> dict:
    """R1-A: {query id: fraction of the query covered by asm20 alignments (blocks >= min_block bp) to target_fa}; used to drop weak unitigs
    that are copies / fragments of an already foreign unitig."""
    paf = wd / f"{tag}.paf"
    with open(paf, "wb") as fh:
        tools.run(["minimap2", "-cx", "asm20", "--secondary=no", "-t", max(1, p.threads), target_fa, query_fa],
                  log=wd / f"{tag}.log", timeout=p.tool_timeout, check=False, stdout=fh)
    qlen: dict = {}
    spans: dict = {}
    for line in paf.read_text().splitlines():
        x = line.split("\t")
        if len(x) < 11 or int(x[10]) < min_block:
            continue
        qlen[x[0]] = int(x[1])
        spans.setdefault(x[0], []).append((int(x[2]), int(x[3])))
    cov: dict = {}
    for q, sp_ in spans.items():
        tot, end = 0, -1
        for a, b in sorted(sp_):
            a = max(a, end)
            if b > a:
                tot += b - a
                end = b
        cov[q] = tot / max(1, qlen[q])
    return cov


def _syncasm_threads(p: Params, reads) -> int:
    """S10: syncasm_threads 0 = auto -> 1 thread on small inputs (S9), p.threads on big ones."""
    if p.syncasm_threads > 0:
        return min(p.threads, p.syncasm_threads)
    try:
        big = os.path.getsize(reads) >= p.syncasm_auto_bytes
    except OSError:
        big = False
    return max(1, p.threads) if big else 1


def _seed_syncasm_on(reads, p: Params, wd, retry: bool = True) -> SeedResult:
    """retry: allow the R1-A weak-seed retry (only on the final round; PLAN 8.1 M1)."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    res = SeedResult()
    with prof.seg("seed.syncasm"):
        cp = tools.run(["syncasm", "-k", p.syncasm_k, "-c", p.syncasm_c, "-t", _syncasm_threads(p, reads), "--no-read-ec", "-o", wd / "sa", reads],
                       log=wd / "syncasm.log", timeout=p.tool_timeout, check=False)
    gfa = wd / "sa.utg.gfa"
    uts = None
    if cp.returncode != 0 or not gfa.exists() or gfa.stat().st_size == 0:
        if "empty syncmer graph" in (wd / "syncasm.log").read_text(errors="replace"):    # nothing repeats at -c 2: no mt signal
            res.status = "not_found"
            return res
        if cp.returncode == -9:                     # SIGKILL (OOM killer / limit): the run is resource-limited, never fall back to protein.
            raise tools.ToolError(f"resource_limit: syncasm killed by signal {-cp.returncode} (exit {cp.returncode}); see {wd / 'syncasm.log'}")
        usable = None
        if cp.returncode != 0 and gfa.exists() and gfa.stat().st_size > 0:      # A2 (T16a): sa.utg.gfa is written before syncasm's cleanup, which can crash (SIGSEGV -11 / abort -6 / exit > 0); accepted only when complete
            try:
                usable = parse_gfa_unitigs(gfa)      # raises on a truncated file (no trailing newline)
            except Exception:
                usable = None
        if usable:
            uts = usable
            res.evidence["syncasm_exit"] = cp.returncode
            res.warnings.append("syncasm_crash_after_utg")
        else:
            raise tools.ToolError(f"syncasm failed (exit {cp.returncode}); see {wd / 'syncasm.log'}")
    if uts is None:
        with prof.seg("seed.parse_gfa"):
            uts = parse_gfa_unitigs(gfa)
    res.n_unitigs = len(uts)
    use_tax = bool(p.taxon) and not taxon.absent_in_db(p)       # A3: a taxon absent from the library cannot vote: candidates are kept (neutral)
    res.taxon_unchecked = not use_tax
    strong = select_unitigs(uts, p.seed_min_len, p.seed_min_kc_per_bp)
    keep_set: set = set()
    byname = {n: s for n, s, _ in uts}
    if strong:
        with prof.seg("seed.diamond_cand"):
            write_fasta(wd / "cand.fa", [(n, s) for n, s, _ in strong], width=0)
            hits = _hit_ids(wd / "cand.fa", p, wd, "cand")
        res.n_hit = len(hits)
        if hits:
            if use_tax:
                write_fasta(wd / "bait_all.fa", [(n, byname[n]) for n in sorted(hits)], width=0)
                with prof.seg("seed.taxon_vote"):
                    votes = taxon.taxon_vote(wd / "bait_all.fa", p.taxon, p, wd)
                keep_set = {n for n in hits if taxon.vote_of(votes, n).verdict == "in"}
                res.foreign_ids = sorted(n for n in hits if taxon.vote_of(votes, n).verdict == "out")
                if not keep_set:
                    g: dict = {}
                    for v in votes.values():
                        if v.best_taxon:
                            g[v.best_taxon] = g.get(v.best_taxon, 0) + v.n_total
                    res.groups = g
                    if not (p.seed_foreign_retry and retry):
                        res.status = "foreign_only"
                        return res
                    # R1-A (PLAN 7.1.1): only foreign strong seeds -> do not give up; a low-depth host mt may sit in the weak unitigs
                    keep_set = _weak_after_foreign(uts, byname, res.foreign_ids, p, wd, {n for n, _, _ in strong})
                    res.foreign_retry = "weak_in" if keep_set else "none"
                    if keep_set:
                        res.weak = True
                    else:
                        res.status = "foreign_only"
                        return res
            else:
                keep_set = set(hits)
    if not keep_set and not res.n_hit:
        weak = select_unitigs(uts, p.weak_min_len, p.weak_min_kc_per_bp)
        if weak:
            write_fasta(wd / "weak.fa", [(n, s) for n, s, _ in weak], width=0)
            hits = _hit_ids(wd / "weak.fa", p, wd, "weak")
            if hits and use_tax:
                write_fasta(wd / "weak_hit.fa", [(n, byname[n]) for n in sorted(hits)], width=0)
                votes = taxon.taxon_vote(wd / "weak_hit.fa", p.taxon, p, wd)
                hits = {n for n in hits if taxon.vote_of(votes, n).verdict == "in"}
            if hits:
                keep_set, res.weak = hits, True
    if not keep_set:
        res.status = "not_found"
        return res
    ids = sorted(keep_set)
    write_fasta(wd / "bait.fa", [(n, byname[n]) for n in ids], width=0)
    res.ids, res.bait_fa = ids, str(wd / "bait.fa")
    res.lengths = {n: len(byname[n]) for n in ids}
    return res


def _weak_after_foreign(uts: list, byname: dict, foreign_ids: list, p: Params, wd: Path, strong_ids: set = frozenset()) -> set:
    """R1-A: retry candidates = unitigs not in the strong set (already diamond-searched), len >= weak_min_len, KC/l >= max(weak_min_kc_per_bp,
    seed_retry_min_kc_per_bp) (PLAN 8.1 M3: band above syncasm -c; 0 = every weak unitig), minus the foreign unitigs and every unitig whose asm20
    cand_cov against them is >= p.seed_foreign_cand_cov (M4: asm20 only on the band); diamond + taxon vote on the rest; returns the ids judged "in"."""
    out = set(foreign_ids)
    min_kc = max(p.weak_min_kc_per_bp, p.seed_retry_min_kc_per_bp)
    weak = [(n, s, kc) for n, s, kc in select_unitigs(uts, p.weak_min_len, min_kc) if n not in out and n not in strong_ids]
    if not weak or not out:
        return set()
    write_fasta(wd / "foreign.fa", [(n, byname[n]) for n in sorted(out)], width=0)
    write_fasta(wd / "weak_retry_all.fa", [(n, s) for n, s, _ in weak], width=0)
    cov = _covered_by(wd / "weak_retry_all.fa", wd / "foreign.fa", wd, p, "weak_retry_vs_foreign")
    weak = [(n, s, kc) for n, s, kc in weak if cov.get(n, 0.0) < p.seed_foreign_cand_cov]
    if not weak:
        return set()
    write_fasta(wd / "weak_retry.fa", [(n, s) for n, s, _ in weak], width=0)
    hits = _hit_ids(wd / "weak_retry.fa", p, wd, "weak_retry")
    if not hits:
        return set()
    write_fasta(wd / "weak_retry_hit.fa", [(n, byname[n]) for n in sorted(hits)], width=0)
    votes = taxon.taxon_vote(wd / "weak_retry_hit.fa", p.taxon, p, wd)
    return {n for n in hits if taxon.vote_of(votes, n).verdict == "in"}


def seed_syncasm(reads, p: Params, wd, final: bool = True, fallback: bool = True) -> SeedResult:
    """syncasm on a <= p.syncasm_max_bases hash subset of the reads (fixed-seed read-id hash, own salt "synsub" so it is independent of the level-1 sample);
    a foreign_only / not_found verdict from the subset is re-checked on the full reads (the subset may miss a low-coverage host).
    A subset with frac >= 0.95 is taken as the full sample: no fallback (PLAN 8.1 M2). final=False (the caller can still escalate the sampling)
    disables the R1-A weak retry; rounds that are followed by a fallback never retry (M1).
    fallback=False (escalated seed, PLAN 8.2 E3): the subset verdict is final, no full-read re-run. PLAN 10.3 step 5: only a final round on a
    near-full subset retries in that round."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    info: dict = {}
    if p.syncasm_max_bases > 0 and os.path.exists(reads):      # a missing file fails in syncasm with its own message
        with prof.seg("seed.subset"):
            info = smp.sample([reads], wd / "synsub", p, max_bases=p.syncasm_max_bases, salt="synsub")
    if info.get("sampled"):
        near_full = info["frac"] >= 0.95
        res = _seed_syncasm_on(info["path"], p, wd / "synsub", retry=final and near_full)
        res.subset_frac = info["frac"]
        if res.status == "ok" or near_full or not fallback:
            return res
        src, wd2 = reads, wd
        if p.syncasm_fallback_gb > 0 and p.syncasm_fallback_gb * 1e9 > p.syncasm_max_bases:    # cap the fallback RSS: same salt => superset of the first subset
            with prof.seg("seed.subset2"):
                info2 = smp.sample([reads], wd / "synsub2", p, max_bases=int(p.syncasm_fallback_gb * 1e9), salt="synsub")
            if info2.get("sampled"):
                src, wd2 = info2["path"], wd / "synsub2"
        full = _seed_syncasm_on(src, p, wd2, retry=final)
        full.subset_frac, full.subset_fallback = info["frac"], res.status
        return full
    return _seed_syncasm_on(reads, p, wd, retry=final)


def seed_protein(reads, p: Params, wd) -> SeedResult:
    """--seed protein: diamond directly on a fixed-seed subsample of p.protein_seed_bases; hit reads are the bait."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    use_tax = bool(p.taxon) and not taxon.absent_in_db(p)
    res = SeedResult(mode="protein", taxon_unchecked=not use_tax)
    info = smp.sample([reads], wd / "psample", p, max_bases=p.protein_seed_bases, salt="psample")
    recs = list(read_fastx(info["path"]))
    write_fasta(wd / "psample.fa", [(r.name, r.seq) for r in recs], width=0)
    res.n_unitigs = len(recs)
    hits = _hit_ids(wd / "psample.fa", p, wd, "prot")
    res.n_hit = len(hits)
    seqs = {r.name: r.seq for r in recs}
    if hits and use_tax:
        write_fasta(wd / "prot_hit.fa", [(n, seqs[n]) for n in sorted(hits)], width=0)
        votes = taxon.taxon_vote(wd / "prot_hit.fa", p.taxon, p, wd)
        kept = {n for n in hits if taxon.vote_of(votes, n).verdict == "in"}
        if not kept:
            res.status = "foreign_only"
            return res
        hits = kept
    if not hits:
        res.status = "not_found"
        return res
    ids = sorted(hits, key=lambda n: (-len(seqs[n]), n))[: p.protein_seed_max_reads]
    write_fasta(wd / "bait.fa", [(n, seqs[n]) for n in ids], width=0)
    res.ids, res.bait_fa = ids, str(wd / "bait.fa")
    res.lengths = {n: len(seqs[n]) for n in ids}
    return res


def seed(reads, p: Params, wd, mode: str = "syncasm", final: bool = True, fallback: bool = True) -> SeedResult:
    if mode == "protein":
        res = seed_protein(reads, p, wd)
    else:
        try:
            res = seed_syncasm(reads, p, wd, final=final, fallback=fallback)
        except tools.ToolError as e:                       # A2 (T16a): syncasm failed without a usable unitig gfa -> protein seed, never fatal
            if "syncasm failed" not in str(e):
                raise
            res = seed_protein(reads, p, Path(wd) / "protein_fallback")
            res.warnings.append("syncasm_failed_protein_seed_fallback")
            res.evidence["syncasm_error"] = str(e)[:300]
    return _taxon_note(res, p)


def _taxon_note(res: SeedResult, p: Params) -> SeedResult:
    """A3 (T16a): a --taxon that occurs in no library lineage cannot be voted for; the seed / foreign votes treat it as unknown (see taxon.py)."""
    for w in (taxon.taxon_warnings(p) if p.taxon else []):
        if w not in res.warnings:
            res.warnings.append(w)
    return res
