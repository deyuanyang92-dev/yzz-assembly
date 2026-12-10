"""Function A pipeline (DESIGN 5 / 7 / 8): sample -> seed -> recruit -> core (assemble .. decide, polish, canon) -> export.
Resumable: work/<stage>/.done (Stage). The core stage's result is stored as work/core/result.json so export can be redone
without recomputation. Only clean terminal states exit 0; an internal failure writes status=error and exits 3."""
from __future__ import annotations
import dataclasses
import hashlib
import json
import os
import sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")    # before numpy import: BLAS spin threads burn CPU
import resource
import time
import traceback
from pathlib import Path
from mtasm import profile as prof, provenance, tools
from mtasm import __version__
from mtasm.config import Params, STAGE_FIELDS
from mtasm import genes
from mtasm.core import canon as cn, decide as dc, paths, polish as pl, taxon as taxon_mod
from mtasm.io.fastx import read_fastx, write_fasta
from mtasm.reads import recruit as rc, sample as smp, seed as sd
from mtasm.sdbg import graph as sg, thread as th
from mtasm.stage import Stage, atomic_write


def _cpu() -> float:
    a, b = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    return a.ru_utime + a.ru_stime + b.ru_utime + b.ru_stime


def _rss_mb() -> float:
    return max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / 1024.0


class Run:
    def __init__(self, outdir, p: Params, resume: bool, prefix: str, ignore_code: bool = False):
        self.out = Path(outdir)
        self.work = self.out / "work"
        self.work.mkdir(parents=True, exist_ok=True)
        self.p, self.resume, self.prefix = p, resume, prefix
        self.status: dict = {"status": "running", "kind": "none", "prefix": prefix, "reasons": [], "stages": {},
                             "param_hash": p.hash(), "stage_hashes": {}, "params": p.as_dict(), "evidence": {}}
        self.ignore_code = ignore_code
        self.code_hashes = provenance.stage_code_hashes()
        self.db = provenance.db_fingerprint(p)
        self.status.update(mtasm_version=__version__, code_hashes=dict(self.code_hashes), code_hash=provenance.code_hash_all(),
                           db=self.db, resume_ignore_code=bool(ignore_code))
        self.t0, self.c0 = time.time(), _cpu()
        self.inputs: list = []
        self._stages: dict = {}                      # name -> (Stage, fn) of every stage seen so far (producers for restore_pruned)

    def stage(self, name, inputs=(), outputs=(), extra: str = ""):
        """Step 6: the stage's .done holds p.stage_hash(name) (only the fields this stage and its upstream consume, config.STAGE_FIELDS).
        extra: stage-specific parameters that are not in Params (e.g. seed_mode); they join the params hash of this stage only.
        status.json 'stage_hashes' records each stage's hash (before a terminal suffix) for debugging --resume."""
        h = self.p.stage_hash(name)
        if "db_dir" in STAGE_FIELDS.get(name, ()) or name not in STAGE_FIELDS:      # P0-8: DB fingerprint (never ignorable)
            h = hashlib.sha1(f"{h}|db={self.db['fingerprint']}".encode()).hexdigest()[:12]
        h += f"|{extra}" if extra else ""
        self.status["stage_hashes"][name] = h
        code = self.code_hashes.get(name, self.code_hashes["core"])
        return Stage(self.work, name, inputs, outputs, h, code_hash=code, ignore_code=self.ignore_code)

    def _unprune(self) -> None:
        """Drop from work/PRUNED.json every path that exists again."""
        pj = self.work / "PRUNED.json"
        try:
            pr = json.loads(pj.read_text())
        except Exception:
            return
        keep = [q for q in pr if not Path(q).exists()]
        if len(keep) != len(pr):
            atomic_write(pj, json.dumps(sorted(keep)))

    def restore_pruned(self, st: Stage, depth: int = 0) -> None:
        """R4: st is about to run but an input was deleted by cleanup_work (listed in PRUNED.json). Invalidate and rerun the stage that
        produced it (found from the path: work/<stage>/...), recursively, instead of letting fn hit FileNotFoundError. Stages that
        read the regenerated file afterwards see a new mtime and rerun by themselves (Stage.done compares input stats)."""
        pr = st._pruned()
        for i in st.inputs:
            if i.exists() or str(i.resolve()) not in pr:
                continue
            try:
                prod = i.resolve().relative_to(self.work.resolve()).parts[0]
            except (ValueError, IndexError):
                continue
            reg = self._stages.get(prod)
            if reg is None or reg[0] is st or depth > 4:
                continue                             # unknown producer: let the stage fail honestly
            pst, pfn = reg
            self.restore_pruned(pst, depth + 1)
            gone = [str(x) for x in pst.inputs if not x.exists()]
            if gone:                                 # the original input (user reads / GFA) is gone too: nothing to regenerate from
                raise PrunedInputMissing(
                    f"cannot regenerate pruned file {i} for stage '{st.name}': stage '{prod}' needs input(s) that no longer exist: "
                    f"{', '.join(gone)}. Restore the original input file(s), or rerun without --resume.")
            t, c = time.time(), _cpu()
            pst.invalidate()
            with prof.seg(prod + ".restore"):
                pfn()
            pst.mark()
            self.status["stages"][prod] = {"regenerated_for": st.name, "wall": round(time.time() - t, 2), "cpu": round(_cpu() - c, 2)}
            self._unprune()

    def timed(self, name, fn, st: Stage):
        """Run fn unless st is done (resume). Records wall / cpu / rss; checks --max-cpu-sec."""
        self._stages[name] = (st, fn)
        if self.resume and st.done():
            self.status["stages"][name] = {"skipped": True}
            if st.code_mismatch is not None:
                was, now = st.code_mismatch, st.code_hash
                self.status["stages"][name]["code_mismatch_ignored"] = {"was": was, "now": now}
                msg = f"--resume-ignore-code: reusing stage '{name}' computed by other code ({was} != {now})"
                self.status.setdefault("warnings", []).append(msg)
                print(f"mtasm: warning: {msg}", file=sys.stderr, flush=True)
            return False
        self.restore_pruned(st)
        miss = [str(x) for x in st.inputs if not x.exists()]
        if miss:                                     # R5: say what is missing instead of a bare FileNotFoundError deep inside fn
            raise PrunedInputMissing(f"stage '{name}': input file(s) missing: {', '.join(miss)} "
                                     f"(deleted by --keep cleanup or by the user; restore the original input or rerun without --resume)")
        st.invalidate()
        t, c = time.time(), _cpu()
        with prof.seg(name):
            fn()
        self.status["stages"][name] = {"wall": round(time.time() - t, 2), "cpu": round(_cpu() - c, 2), "rss_mb": round(_rss_mb(), 1)}
        st.mark()
        self.flush()
        return True

    def flush(self):
        self.status["total_cpu"] = round(_cpu() - self.c0, 2)
        self.status["total_wall"] = round(time.time() - self.t0, 2)
        atomic_write(self.out / "status.json", json.dumps(self.status, indent=1, default=str))

    def over_budget(self) -> bool:
        m = self.p.max_cpu_sec
        return bool(m) and _cpu() - self.c0 > m


class PrunedInputMissing(RuntimeError):
    """--keep pruned a work file and the original input needed to regenerate it is missing."""


def cleanup_work(run: Run, level: int = 1) -> dict:
    """--keep (R3 Step 3.5). level 2 = keep everything (no-op). level 1 (default): delete the bulk files that are cheap to
    recompute (sampled reads, syncasm intermediates, PAFs, recruit/next) but record them in work/PRUNED.json, so --resume still
    skips every finished stage (Stage.done tolerates pruned paths). level 0: as 1, plus rec.fq, and every touched stage is
    invalidated (.done removed): --resume recomputes, only work/core/result.json (mtasm export) is guaranteed. Keeps work/core,
    work/export, *.json, logs. Logs to work/CLEANUP.log (time, path, bytes). Returns {"files": n, "bytes": b, "level": level}."""
    if level >= 2:
        return {"files": 0, "bytes": 0, "level": level}
    root = run.work.resolve()
    inputs = {Path(x).resolve() for x in getattr(run, "inputs", [])}
    cands: list = []
    sd_dir, sm_dir, rc_dir = root / "seed", root / "sample", root / "recruit"

    def walk(d):
        return sorted(d.rglob("*")) if d.is_dir() else []
    for f in walk(sm_dir):                                   # sampled reads (never the user's own input)
        if f.is_file() and f.name not in ("info.json", ".done") and f.suffix != ".json":
            cands.append(("sample", f))
    for d in sorted(root.glob("escalate*")):                 # P1 escalation: PAFs (+ rec.fq at level 0); esc.json kept
        for f in walk(d):
            if f.is_file() and (f.suffix == ".paf" or (level == 0 and f.name == "rec.fq")):
                cands.append((d.name, f))
            elif f.is_file() and f.parent.name == "sample" and f.suffix != ".json":        # E3: the escalated sample (the seed escalation's reads)
                cands.append((d.name, f))
            elif f.is_file() and "seed" in f.relative_to(d).parts[:1] and f.name != ".done" and f.suffix not in (".json", ".fa", ".log"):
                cands.append((d.name, f))                                                  # E3: syncasm intermediates of the escalated seed
    for f in walk(sd_dir):                                   # syncasm intermediates; keep seed.json, *.fa, .done
        if f.is_file() and f.name != ".done" and f.suffix not in (".json", ".fa", ".log"):
            cands.append(("seed", f))
    for f in walk(rc_dir):                                   # PAFs and next/ ; keep rec.fq, *.json, logs
        if f.is_file() and (f.suffix == ".paf" or "next" in f.relative_to(rc_dir).parts[:1]):
            cands.append(("recruit", f))
        elif level == 0 and f.is_file() and f.name == "rec.fq":
            cands.append(("recruit", f))
    n = b = 0
    touched: set = set()
    log = run.work / "CLEANUP.log"
    lines = []
    pruned: set = set()
    try:
        pruned = set(json.loads((root / "PRUNED.json").read_text()))
    except Exception:
        pass
    for stage, f in cands:
        try:
            rf = f.resolve()
            if not str(rf).startswith(str(root) + os.sep) or rf in inputs or f.is_symlink():
                continue
            sz = rf.stat().st_size
            rf.unlink()
        except OSError:
            continue
        n, b = n + 1, b + sz
        touched.add(stage)
        pruned.add(str(rf))
        lines.append(f"{time.strftime('%Y-%m-%dT%H:%M:%S')}\t{rf}\t{sz}\n")
    if level == 0:
        for q in pruned:                                     # a stage whose files were pruned earlier must rerun too (else resume feeds it a missing input)
            try:
                touched.add(Path(q).relative_to(root).parts[0])
            except (ValueError, IndexError):
                pass
        for stage in touched:
            d = root / stage / ".done"
            if d.exists():
                d.unlink()                                   # == Stage.invalidate() (done_file)
    if lines:
        atomic_write(root / "PRUNED.json", json.dumps(sorted(pruned)))
        with open(log, "a") as fh:
            fh.writelines(lines)
    return {"files": n, "bytes": b, "level": level}


def _tool_versions() -> dict:
    return {n: tools.version(n) for n in ("syncasm", "minimap2", "diamond")}


def _is_linear(r) -> bool:
    """A linear molecule (P2): its ends are the ITR, so the sequence must not be rotated to the COX1 start."""
    return getattr(r, "reason", "") == "linear_molecule" or getattr(getattr(r, "best", None), "kind", "") == "linear"


def _gc(d: dict) -> str:
    if not d:
        return "pcg0/13,rrna0/2"
    return f"pcg{d['pcg']},rrna{d['rrna']}"


def _polish_note(warns: list, r, st: dict) -> None:
    """A1 / R2: a polish round rejected by the evidence guard (polish_suspect:<id>:round<k>) or a replicon without enough assigned reads
    (polish_no_reads:<id>) is a status warning, never silent."""
    for k in st.get("suspect_rounds", []):
        warns.append(f"polish_suspect:{r.id}:round{k}")
    if st.get("no_reads"):
        warns.append(f"polish_no_reads:{r.id}")


def _polish_args(dec, reps) -> dict:
    """polish_all kwargs: excluded / foreign rings compete for reads (their reads are discarded); tie-break class of each polished replicon
    (circle > linear_molecule > other partial)."""
    extra = {f"x{i}": r.best.seq for i, r in enumerate(dec.excluded) if r.best is not None and r.best.seq}
    prio = {str(i): (pl.PRIO_CIRCLE if r.verdict == "circle" else pl.PRIO_LINEAR if r.verdict == "linear_molecule" else pl.PRIO_PARTIAL)
            for i, r in enumerate(reps)}
    return {"extra": extra, "prio": prio}


def _apply_core_notes(run, res: dict) -> None:
    """Core-stage warnings / counters (polish_suspect, dropped tiny circles) -> status.json warnings / evidence."""
    for w in res.get("warnings", []):
        ws = run.status.setdefault("warnings", [])
        if w not in ws:
            ws.append(w)
    if res.get("dropped_tiny_circles"):
        run.status["evidence"]["dropped_tiny_circles"] = res["dropped_tiny_circles"]


def _graph_cand(r):
    """Candidate whose graph path describes replicon r in the GFA diagnostics: r.best, or its sDBG graph twin (arbitrate.graph_twin)."""
    return getattr(r, "graph_cand", None) or r.best


def _rep_dict(r, names=None, ing=None) -> dict:
    c = r.circ
    gsegs = _graph_cand(r).segs
    segs = [f"{names[k]}{s}" for k, s in gsegs if names and k in names]
    if len(segs) != len(gsegs):
        segs = []
    return {"id": r.id, "segs": segs, "in_graph_path": int((ing or {}).get(r.id, 0)), "seq": r.best.seq, "length": r.best.length, "graph_length": int(getattr(r, "graph_length", r.best.length)), "role": r.role, "verdict": r.verdict, "reason": r.reason,
            "depth": round(r.depth, 2), "rel_copy": round(r.rel_copy, 3), "circular": c.circular,
            **({"foreign": r.foreign} if getattr(r, "foreign", None) else {}), "method": c.method,
            "span_reads": c.span_reads, "inverted_terminal": getattr(c, "inverted_terminal", 0), "repcheck": r.repcheck, "gene_completeness": r.gene_completeness,
            "n_genes": len(r.best.genes), "canon": getattr(r, "canon", ""),
            "variants": [{k: v for k, v in x.items()} for x in r.variants if isinstance(x, dict)],
            **({"end_pileup": list(r.end_pileup)} if r.end_pileup is not None else {}),
            **({"repeat_fill": r.best.repeat_fill} if getattr(r.best, "repeat_fill", None) else {}),
            **({"itr_span": c.itr_span} if getattr(c, "itr_span", None) else {})}


def _repeat_variant(q: dict) -> dict:
    """variants.tsv row of a bridge record: pos = repeat start (pre-polish ring coordinates), ref = start-end, alt = spanning
    length min/median/max (+ ;heterogeneous), reads = n_span, type repeat_fill | repeat_unspanned | repeat_masked_broken."""
    alt = f"len={q.get('len_min')}/{q.get('len_median')}/{q.get('len_max')};one_sided={q.get('n_one_sided')}"
    if q.get("heterogeneous"):
        alt += ";heterogeneous"
    return {"pos": q.get("start", 0), "ref": f"{q.get('start', '')}-{q.get('end', '')}", "alt": alt, "freq": "",
            "reads": q.get("n_span", 0), "type": "repeat_fill" if q.get("filled") else q.get("kind", "repeat_unspanned")}


def _foreign_probe(p: Params, wd):
    """R1-B: tool-backed evidence for decide's foreign_mt / relaxed-redundancy rules (None with --no-foreign-extra)."""
    if not p.foreign_extra:
        return None
    from mtasm.core.foreign import ForeignProbe
    return ForeignProbe(p, Path(wd) / "foreign")


def _core(run: Run, reads: str, assembler: str, comps_cache: dict, outjson: Path, terminal: str | None,
          seed_info: dict | None = None):
    p = run.p
    wd = run.work / "core"
    names, ing, gi_rows = None, {}, None
    warns: list = []
    graph = {"written": False, "reason": f"terminal:{terminal}" if terminal else ""}
    ec_info = {"ec": "off"} if p.sdbg_ec == "off" else {}
    arb_info = None
    if terminal:
        rs = paths.RepliconSet()
        dec = dc.decide(rs, p, has_reads=False, terminal=terminal)
        reps = []
    else:
        # D-err: corrected reads feed only graph construction/thread rescue.
        # Candidate evidence, variants, replicons and final polish below all
        # continue to use the original recruited FASTQ (`reads`).
        from mtasm.reads import ec
        ec_reads, ec_info = ec.correct(reads, p, wd / "ec")
        asm_reads = ec_reads or reads
        comps = comps_cache.get("comps") if ec_reads is None and p.sdbg_ec == "off" else None
        if comps is None:
            with prof.seg("core.sdbg"):
                comps = sg.assemble([r.seq for r in read_fastx(asm_reads)], p)
        span_info: dict = {}
        with prof.seg("core.thread_paths"):
            results = th.thread_assembly(comps, p)
            if p.repeat_mask != "off":                # DESIGN_repeat_span: lowcx-masked rerun / repfill (sdbg/bridge.py)
                from mtasm.sdbg import bridge
                results, span_info = bridge.rescue(results, lambda: [r.seq for r in read_fastx(asm_reads)], p)
            cands, unres = paths.candidates_from_sdbg(results, p, reads, wd)
        from mtasm.core import arbitrate as arb
        evd = (getattr(run, "status", None) or {}).get("evidence") or {}
        dep = [x for x in (evd.get("recruit_depth"), evd.get("recruit_cov_depth")) if x]
        low_depth = bool(dep) and p.arb_meta_depth > 0 and min(dep) < p.arb_meta_depth      # LC3: flye --meta candidate
        with prof.seg("core.arbitrate"):
            ordered, table = arb.arbitrate(cands, reads, seed_info, p, wd, **({"low_depth": True} if low_depth else {}))
        warns.extend(f"consensus_frameshift:{g}" for g in arb.consensus_frameshift(table))      # LC5
        legacy = bool(table and table[0].get("legacy_sdbg_only"))
        arb_fallback = None
        extra_dropped_info, extra_kept_info = {}, []
        # A vetoed best row means every row was vetoed (non-vetoed rows sort
        # first).  In that case arbitration has no admissible answer, so keep
        # the historical sDBG candidate ordering and decision path.
        if not legacy and cands and table and table[0].get("veto"):
            ordered = cands
            legacy = True
            arb_fallback = "all_vetoed"
        if legacy:
            with prof.seg("core.replicons_circ"):
                rs = paths.replicons(ordered, reads, p, workdir=wd, unresolved=unres)
            with prof.seg("core.decide"):
                dec = dc.decide(rs, p, has_reads=True, foreign_probe=_foreign_probe(p, wd))
            chosen = 0
        else:
            def _build(one):
                xrs = paths.replicons([one], reads, p, workdir=wd, unresolved=unres)
                xdec = dc.decide(xrs, p, has_reads=True, foreign_probe=_foreign_probe(p, wd))
                return xrs, xdec
            rs, dec, chosen = arb.try_ordered(ordered, _build, p)
            if rs is None:
                rs = paths.RepliconSet(unresolved=list(unres))
                dec = dc.decide(rs, p, has_reads=True, terminal="not_found")
            elif chosen >= 0:
                main = ordered[chosen]
                extra_sdbg = [c for i, c in enumerate(ordered)
                              if i != chosen and c.source == "sdbg" and not getattr(c, "_arb_veto", False)
                              and not getattr(c, "veto", [])]
                # Copies of the main (rotation / reverse complement / EC vs raw
                # near-identical versions) are removed by canonical k-mer
                # containment first; replicons()' own dedup does not catch them.
                extra_sdbg, extra_dropped = arb.dedup_extras(main, extra_sdbg, p)
                if extra_dropped:
                    extra_dropped_info = extra_dropped
                if extra_sdbg:
                    # Arbitration chooses the primary molecule.  Species may
                    # still have several distinct circles, so let the existing
                    # replicon containment/rotation logic retain genuine sDBG
                    # extras.
                    extra_kept_info = [c.id for c in extra_sdbg]
                    rs = paths.replicons([main, *extra_sdbg], reads, p, workdir=wd, unresolved=unres)
                    dec = dc.decide(rs, p, has_reads=True, foreign_probe=_foreign_probe(p, wd))
        missing = sorted({x for row in table for x in row.get("arb_source_missing", [])})
        arb_info = {"winner": ordered[chosen].id if ordered and chosen >= 0 else None,
                    "winner_rank": chosen + 1 if chosen >= 0 else None, "candidates": table}
        if arb_fallback:
            arb_info["arb_fallback"] = arb_fallback
        if extra_kept_info:
            arb_info["extra_kept"] = extra_kept_info
        if extra_dropped_info:
            arb_info["extra_dropped"] = extra_dropped_info
        if missing:
            arb_info["arb_source_missing"] = missing
        reps = dec.mt_circles + dec.mt_partial
        for r in reps:                                # bridge repfill / repeat_unspanned records -> variants.tsv rows
            for q in r.best.repeat_fill:
                r.variants.append(_repeat_variant(q))
        try:                                          # GFA is a diagnostic output: a failure here never fails the assembly
            twins = {}
            for r in reps:                            # D-arb winner from seed / flye has no sDBG path: borrow the path of the same molecule
                tw, tc = arb.graph_twin(r.best, cands, p)
                if tw is not None:
                    r.graph_cand = tw
                    twins[r.id] = {"cand": tw.id, "contain": round(tc, 3)}
            if twins and arb_info is not None:
                arb_info["graph_twin"] = twins
            from mtasm.export import writer as _w
            rn = _w.unit_names([(r.verdict, r.reason) for r in reps], run.prefix)
            gi = sg.export_graph(results, wd / "graph", {k for r in reps for k, _ in _graph_cand(r).segs}, reps, max_bases=_w.GFA_MAX_BASES,
                                 rep_names=rn)
            names, ing, gi_rows = gi["names"], gi["in_graph"], gi["rows"]
            graph = {"written": True, "reason": gi["reason"], "stats": gi["stats"], "files": gi["files"]}
        except Exception as e:
            graph = {"written": False, "reason": f"error: {e}"}
        finals: list = []
        for r in reps:
            r.graph_length = _graph_cand(r).length    # length of the path as spelled in the (pre-polish) graph
        with prof.seg("core.polish"):                 # A1: all replicons polished together, reads assigned to the best-matching one
            pol = pl.polish_all({str(i): r.best.seq for i, r in enumerate(reps)}, reads, p, wd, **_polish_args(dec, reps))
        for i, r in enumerate(reps):                  # canon (COX1 start); evidence is not recomputed here
            seq, st = pol[str(i)]
            _polish_note(warns, r, st)
            with prof.seg("core.canon"):
                cr = cn.CanonResult(seq=seq) if _is_linear(r) else cn.canon(seq, p, wd)   # linear molecule: ends are the ITR, never rotate
            r.best.seq, r.best.length = cr.seq, len(cr.seq)
            r.canon = cr.canon
            finals.append((len(cr.seq), st.get("changes", 0) > 0))
        if graph.get("written") and "mito.paths.tsv" in graph.get("files", []) and gi_rows is not None:
            try:                                      # mito.paths.tsv: add final_length / polished (the GFA itself stays the pre-polish graph)
                sg.write_paths_tsv(wd / "graph" / "mito.paths.tsv", gi_rows, finals)
            except Exception as e:
                graph["paths_tsv_final"] = f"error: {e}"
    allr = dec.mt_circles + dec.mt_partial + dec.excluded
    het = any(q.get("heterogeneous") for r in dec.mt_circles + dec.mt_partial for q in r.best.repeat_fill)
    res = {"decision": dec.summary(), "exit_code": dec.exit_code, "status": dec.status, "kind": dec.kind,
           "reasons": list(dec.reasons) + (["platform_experimental:ONT"] if p.platform == "ONT" else [])
           + (["repeat_len_heterogeneous"] if het else []), "replicons": [_rep_dict(r, names, ing) for r in allr], "graph": graph, "n_unresolved": dec.n_unresolved,
           "length_warnings": dec.length_warnings, "warnings": warns, "dropped_tiny_circles": dec.dropped_tiny}
    res["ec"] = ec_info
    if arb_info is not None:
        res["arbitration"] = arb_info
    if not terminal and span_info:
        res["repeat_span"] = span_info
    atomic_write(outjson, json.dumps(res))


def _export(run: Run, res: dict, rec: dict | None, mode: str):
    from mtasm.export import writer
    t, c = time.time(), _cpu()
    with prof.seg("export"):
        st = writer.export_run(run.out, run.prefix, run.p, res, run.status, rec, mode)
    st["export"].update(wall=round(time.time() - t, 2), cpu=round(_cpu() - c, 2))
    run.status = st


def run_export(outdir, annotate: str | None = None, prefix: str | None = None, taxon: str | None = None,
               gencode: int | None = None, threads: int | None = None, p: Params | None = None) -> int:
    """mtasm export OUT: redo the export stage of a finished run (e.g. with another annotation engine).
    p: base Params (None -> Params() built from the run's saved taxon / gencode / threads)."""
    err = mitom_required(annotate or "auto")
    if err:
        print(f"mtasm export: error: {err}", file=sys.stderr, flush=True)
        return 2
    out = Path(outdir)
    sj, cj = out / "status.json", out / "work" / "core" / "result.json"
    if not sj.exists() or not cj.exists():
        print(f"mtasm export: {out} is not a finished mtasm run (status.json / work/core/result.json missing)", flush=True)
        return 2
    old = json.loads(sj.read_text())
    op = old.get("params", {})
    if p is None:
        p = Params(taxon=taxon or op.get("taxon"), gencode=gencode or op.get("gencode", 5), threads=threads or op.get("threads", 4),
                   gencode_user=gencode or op.get("gencode_user"))
    else:
        p = dataclasses.replace(p, **{k: v for k, v in (("taxon", taxon), ("gencode", gencode), ("gencode_user", gencode),
                                                          ("threads", threads)) if v is not None})
    run = Run(out, p, True, prefix or old.get("prefix") or out.name)
    run.status = {k: v for k, v in old.items() if k not in ("replicons", "annotation", "fallbacks", "outputs", "exit_code", "warnings")}
    run.status["export_mtasm_version"] = __version__                       # P0-8: what code redid the (uncached) export
    run.status["export_code_hash"] = provenance.code_hash_all(only="export/*")
    rj = out / "work" / "recruit" / "recruit.json"
    rec = json.loads(rj.read_text()) if rj.exists() else None
    try:
        res = json.loads(cj.read_text())
        _export(run, res, rec, annotate or old.get("annotate", "auto"))
        run.status["annotate"] = annotate or old.get("annotate", "auto")
        run.flush()
        return run.status["exit_code"]
    except Exception as e:
        run.status.update(status="error", error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc())
        run.flush()
        print(f"mtasm export: error: {e}", flush=True)
        return 3


GENERIC_STEMS = {"rec", "reads", "read", "mt", "input", "sample", "all", "merged", "assembly", "asm", "assembly_graph",
                 "graph", "contigs", "scaffolds", "utg", "sa", "out", "output", "final", "hifi", "ccs", "ont", "subreads",
                 "hifiasm", "oatk", "flye", "syncasm", "mtasm", "getorganelle", "mitohifi", "himt", "pmat"}


def default_prefix(path) -> str:
    """R6 (ADVERSARIAL_R5 #6): the output prefix when --prefix is absent: the input file name before its first '.', unless
    that is a generic stem (rec.fq of a recruited sample, assembly_graph.gfa, sa.utg.final.gfa ...): then the first
    non-generic parent directory name before its first '.' (proto3/ERR14835533.0.25.s11/rec.fq -> ERR14835533)."""
    pth = Path(path).resolve()
    stem = pth.name.split(".")[0]
    if stem and stem.lower() not in GENERIC_STEMS:
        return stem
    for d in pth.parents:
        s = d.name.split(".")[0]
        if s and s.lower() not in GENERIC_STEMS and s.lower() not in {"work", "flye", "core", "recruit", "sample", "tmp"}:
            return s
    return stem or "mt"


def preflight(inputs, p: Params, need_tools=(), reads_for_contigs=None) -> str | None:
    """Fail-fast check before any temp dir / stage (< 0.05 s). Returns an error message or None.
    Inputs readable, $MTASM_DB/ann.dmnd present, needed tools findable. A missing rRNA HMM dir only warns."""
    from mtasm.core import genes
    for x in inputs:
        if not os.path.isfile(x) or not os.access(x, os.R_OK):
            return f"input not found or not readable: {x}"
    db = genes.db_dir(p) / "ann.dmnd"
    if not db.is_file():
        return f"diamond DB not found: {db} (set MTASM_DB to the directory holding ann.dmnd)"
    for t in need_tools:
        if tools.find(t) is None:
            return f"required tool not found: {t} (put it on PATH or set MTASM_{t.upper()})"
    if not genes.rrna_dir(p).is_dir():
        print(f"mtasm: warning: no rRNA HMM dir {genes.rrna_dir(p)} (set MTASM_RRNA_HMM); PCGs only", file=sys.stderr, flush=True)
    return None


def mitom_required(annotate: str) -> str | None:
    """Explicit --annotate mitom with no Mitom installed is an error before any work (auto falls back to fast, fast never needs it)."""
    if annotate == "mitom" and tools.find("mitom") is None:
        return "--annotate mitom: mitom not found (put it on PATH or set MTASM_MITOM, or use --annotate auto / fast)"
    return None


# ---------------------------------------------------------------------------------------------------------------------
# P1 auto escalation (docs/PLAN_beat_himt_20261209.md P1): a sampled run that is too shallow resamples at escalate_mult x the size.
# Level k sample = {reads with u(seed, id) < frac_k}; frac grows with the limit, so level k+1 is a superset of level k (same salt) and
# the new reads are exactly those with u >= frac_k (never a file prefix). Recruit runs on the new reads only and is merged into the
# reads recruited before; the core is rerun on the merged set. PLAN 8.2 (R2) triggers: E1 recruited depth < escalate_pre_depth (= min_depth, 5x)
# before the core; E2 after the core only when the result is not clean_complete and has a depth / repeat-span reason; E3 the seed is
# foreign_only / not_found (resample, rerun the seed on the larger sample, recruit from scratch). escalate_depth <= 0 (--no-escalate): off.
# ---------------------------------------------------------------------------------------------------------------------
# LC4 (t16d): a sample holding >= this fraction of the input is the input (same threshold as seed.seed_syncasm near_full):
# no escalation level (it would rerun on the same reads), and a foreign_only strong seed gets the weak retry automatically.
SAMPLE_EXHAUSTED_FRAC = 0.95


def _exhausted(info: dict) -> bool:
    return info.get("frac", 1.0) >= SAMPLE_EXHAUSTED_FRAC


def _next_limit(p: Params, info: dict) -> int:
    """Input size (bases) of the next escalation level, 0 when escalation is off, the data is already used in full
    (sample frac >= SAMPLE_EXHAUSTED_FRAC), or the cap is reached."""
    if p.escalate_depth <= 0 or _exhausted(info):
        return 0
    cur = int(info["limit"])
    nxt = min(int(cur * p.escalate_mult), int(p.max_input_bases_cap))
    return nxt if nxt > cur else 0


ESC_REASONS = frozenset({"repeat_unspanned", "repeat_masked_broken", "low_depth"})


def _mains(res: dict) -> list:
    return [r for r in res.get("replicons", []) if r.get("role") == "mt" and r.get("verdict") in ("circle", "linear_molecule")]


def clean_complete(res: dict, p: Params) -> bool:
    """E2: status complete / complete_with_partial and every main mt molecule (verdict circle | linear_molecule) has depth >= min_depth, a reason outside
    ESC_REASONS and, when a repeat check applies (repcheck != none), span_reads >= span_min_reads. No main molecule: False."""
    if res.get("status") not in ("complete", "complete_with_partial"):
        return False
    mains = _mains(res)
    if not mains:
        return False
    for r in mains:
        if (r.get("depth") or 0) < p.min_depth or r.get("reason") in ESC_REASONS:
            return False
        if r.get("repcheck") not in (None, "none") and (r.get("span_reads") or 0) < p.span_min_reads:
            return False
    return True


def _terminal_lowcx_needs_escalation(rep: dict, p: Params) -> bool:
    """F4: a terminal repeat is actionable only when genes are incomplete or
    the assembled end remains more than 200 bp from the repeat."""
    ev = [x for x in rep.get("repeat_fill", []) if x.get("kind") == "terminal_lowcx"]
    if not ev:
        return True
    gc = rep.get("gene_completeness") or {}
    complete = not gc.get("missing") and gc.get("pcg") == f"{p.n_pcg}/{p.n_pcg}"
    return not complete or any(float(x.get("distance", 10 ** 9)) > 200 for x in ev)


def _post_core_decision(res: dict, p: Params, end_depth_raw: dict | None = None) -> tuple:
    """E2 / E4: (trigger, skipped). clean_complete -> (None, "clean_complete depth=<min main depth>"). Otherwise escalate only for a depth /
    repeat-span reason (ESC_REASONS in the result or any replicon) or a main molecule below min_depth; structural reasons (no_unique_start,
    unresolved, ...) do not escalate -> (None, "no_depth_reason:<reasons>")."""
    mt = [r for r in res.get("replicons", []) if r.get("role") == "mt" and r.get("verdict") != "excluded"]
    main = max(mt, key=lambda r: (r.get("depth") or 0, r.get("length") or 0), default=None)
    noncirc = main is not None and main.get("verdict") not in ("circle", "linear_molecule")
    reasons = ({r.get("reason") for r in res.get("replicons", [])} | set(res.get("reasons", []))) - {None, ""}
    actionable = set(reasons) & (ESC_REASONS | {"broken"})
    if "repeat_unspanned" in actionable and main is not None and not _terminal_lowcx_needs_escalation(main, p):
        actionable.remove("repeat_unspanned")
    if noncirc and actionable:
        return "core:" + "+".join(sorted(actionable)), None
    if noncirc and end_depth_raw is not None:
        vals = [float(end_depth_raw.get(x, 0.0)) for x in ("left", "right")]
        if min(vals) < p.escalate_depth:
            return f"core:end_depth<{p.escalate_depth:g}", None
    if clean_complete(res, p):
        return None, "clean_complete depth=" + format(min(r["depth"] for r in _mains(res)), "g")
    hit = actionable & ESC_REASONS
    if hit:
        return "core:" + "+".join(sorted(hit)), None
    if any((r.get("depth") or 0) < p.min_depth for r in _mains(res)):
        return f"core:main_depth<{p.min_depth:g}", None
    return None, "no_depth_reason:" + ("+".join(sorted(str(x) for x in res.get("reasons", []))) or str(res.get("status")))


def _skip_reason(p: Params, info: dict, rec: dict | None, terminal, assembler: str, lvl: int, run) -> str:
    """A5 (T16a): why no escalation level was available (recorded in status.json escalation_skipped; the logic itself is unchanged)."""
    if p.escalate_depth <= 0:
        return "escalation_off"
    if assembler != "sdbg":
        return f"assembler:{assembler}"
    if terminal:
        return f"terminal:{terminal}"
    if rec is None:
        return "no_recruit"
    if lvl >= p.escalate_steps:
        return f"max_steps:{lvl}"
    if run.over_budget():
        return "over_budget"
    if _exhausted(info):
        return "full_input_used"
    return "no_next_limit"


def _post_core_trigger(res: dict, p: Params, end_depth_raw: dict | None = None) -> str | None:
    return _post_core_decision(res, p, end_depth_raw)[0]


def _escalate_seed(run: Run, n: int, nlim: int, trig: str, inputs: list, info: dict, seed_mode: str) -> dict:
    """E3, stage escalate<n>: the seed was foreign_only / not_found on a sample of info["limit"] bases. Resample the inputs at nlim bases (same seed /
    salt: superset of the first sample), rerun the seed on it with syncasm's subset limit raised to the new size (capped by
    syncasm_escalate_max_bases) and no subset fallback. The caller recruits from scratch on the new sample when the new seed is ok.
    Returns {"escalation", "seed", "sample", "path"}. When the seed is still not ok the big temporary files are deleted here."""
    p = run.p
    wd = run.work / f"escalate{n}"
    t0, c0 = time.time(), _cpu()
    i2 = smp.sample(inputs, wd / "sample", p, max_bases=nlim)
    cap = int(p.syncasm_escalate_max_bases)
    # no-subset when the sample fits under the cap (10% slack: the size estimate of the sample file is not exact)
    p2 = dataclasses.replace(p, syncasm_max_bases=cap if nlim > cap else int(nlim * 1.1), syncasm_fallback_gb=0.0)
    if _exhausted(i2):                                # LC4: the escalated sample is the whole input -> weak retry on foreign_only
        p2 = dataclasses.replace(p2, seed_foreign_retry=True)
    r = sd.seed(i2["path"], p2, wd / "seed", seed_mode, final=True, fallback=False)
    sd_json = json.loads(json.dumps(r.__dict__, default=str))
    (wd / "seed").mkdir(parents=True, exist_ok=True)
    atomic_write(wd / "seed" / "seed.json", json.dumps(sd_json))
    e = {"level": n, "trigger": trig, "limit_from": int(info["limit"]), "limit_to": nlim, "frac_from": info["frac"],
         "frac_to": i2["frac"], "seed_status": r.status, "seed_hit": r.n_hit, "seed_unitigs": r.n_unitigs, "syncasm_max_bases": p2.syncasm_max_bases,
         "wall": round(time.time() - t0, 2), "cpu": round(_cpu() - c0, 2)}
    if r.status != "ok":
        for f in list((wd / "sample").glob("*")) + [x for x in (wd / "seed").rglob("*") if x.is_file() and x.suffix not in (".json", ".fa", ".log")]:
            try:
                f.unlink()
            except OSError:
                pass
    return {"escalation": e, "seed": sd_json, "path": i2["path"],
            "sample": {k: i2[k] for k in ("est_bases", "exact", "limit", "seed", "salt", "frac")}}


def _escalate(run: Run, n: int, nlim: int, trig: str, inputs: list, info: dict, prev: dict, seed: dict) -> dict:
    """Stage escalate<n>: resample the inputs at nlim bases (same seed / salt: superset), keep the reads not in the previous sample,
    recruit from them with the seed bait (+ the round-2 bait when the first recruit used one) and merge with prev's recruited reads.
    The big temporary files (the superset sample, the new reads) are deleted here. Returns {"escalation", "rec", "sample"}."""
    p = run.p
    wd = run.work / f"escalate{n}"
    t0, c0 = time.time(), _cpu()
    i2 = smp.sample(inputs, wd, p, max_bases=nlim)
    src = Path(i2["path"])
    new_fq = wd / "new.fq"
    n_new, b_new = rc.write_new_reads(src, new_fq, p.seed, float(info["frac"]))
    if src.parent.resolve() == wd.resolve():
        src.unlink()
    baits = [seed["bait_fa"]]
    nb = run.work / "recruit" / "next" / "bait.fa"
    if prev["rounds"] > 1 and nb.exists():
        baits.append(str(nb))
    r = rc.recruit_more(new_fq, baits, prev["rec_fq"], prev["round_log"][-1]["bait_bp"], p, wd / "recruit")
    new_fq.unlink()
    rec = dict(prev)
    rec.update(rec_fq=r.rec_fq, n_reads=r.n_reads, bases=r.bases, depth=r.depth, low_depth=r.low_depth, subsampled=r.subsampled,
               round_log=list(prev["round_log"]) + r.round_log, end_depth_raw=r.end_depth_raw)
    e = {"level": n, "trigger": trig, "limit_from": int(info["limit"]), "limit_to": nlim, "frac_from": info["frac"], "frac_to": i2["frac"],
         "new_reads": n_new, "new_bases": b_new, "recruited_new": r.round_log[-1]["new"], "baits": len(baits),
         "rec_reads_before": prev["n_reads"], "rec_reads_after": r.n_reads, "depth_before": round(prev["depth"], 2),
         "depth_after": round(r.depth, 2), "wall": round(time.time() - t0, 2), "cpu": round(_cpu() - c0, 2)}
    return {"escalation": e, "rec": rec, "sample": {k: i2[k] for k in ("est_bases", "exact", "limit", "seed", "salt", "frac")}}


def run_reads(inputs, outdir, p: Params | None = None, resume=False, keep_work=False, keep: int = 1, prefix=None, assembler="sdbg", seed_mode="syncasm",
              annotate="auto", profile=False, resume_ignore_code=False) -> int:
    p = p if p is not None else Params()
    if assembler == "flye":
        from mtasm.asm import flye as fl
        if not fl.available():                       # clear error before any work (Step 4: flye path implemented)
            print(f"mtasm: --assembler flye: {fl.FLYE_HINT}", file=sys.stderr, flush=True)
            return 2
    keep = 2 if keep_work else keep                  # --keep-work = --keep 2 (backward compatible alias)
    inputs = [str(x) for x in inputs]
    for x in inputs:
        if not os.path.exists(x):
            print(f"mtasm: input not found: {x}", flush=True)
            return 2
    need = ["minimap2", "diamond"] + (["flye"] if assembler == "flye" else []) + (["syncasm"] if seed_mode == "syncasm" else [])
    err = preflight(inputs, p, need) or mitom_required(annotate)
    if err:
        print(f"mtasm: error: {err}", file=sys.stderr, flush=True)
        return 2
    prefix = prefix or default_prefix(inputs[0])
    run = Run(outdir, p, resume, prefix, ignore_code=resume_ignore_code)
    run.inputs = inputs
    if profile:
        prof.enable()
    ev = run.status["evidence"]
    tools.TRACE = run.status["tool_calls"] = []
    try:
        # ---- sample
        info: dict = {}
        st = run.stage("sample", inputs, [run.work / "sample" / "info.json"])

        def f_sample():
            i = smp.sample(inputs, run.work / "sample", p)
            atomic_write(run.work / "sample" / "info.json", json.dumps(i))
        run.timed("sample", f_sample, st)
        info = json.loads((run.work / "sample" / "info.json").read_text())
        reads = info["path"]
        ev["sample"] = {k: info[k] for k in ("est_bases", "sampled", "frac") if k in info}
        run.status["tool_versions"] = _tool_versions()
        # ---- seed
        sj = run.work / "seed" / "seed.json"
        auto_retry = _exhausted(info) and not p.seed_foreign_retry      # LC4: no escalation can follow -> weak retry on foreign_only
        st = run.stage("seed", [reads], [sj], extra=f"seed_mode={seed_mode}" + ("|auto_retry" if auto_retry else ""))

        def f_seed():
            ps = dataclasses.replace(p, seed_foreign_retry=True) if auto_retry else p
            r = sd.seed(reads, ps, run.work / "seed", seed_mode, final=(_next_limit(p, info) == 0))   # PLAN 10.3: the weak retry only when no further escalation can follow
            atomic_write(sj, json.dumps(r.__dict__, default=str))
        run.timed("seed", f_seed, st)
        seed = json.loads(sj.read_text())
        esc: list = []                               # escalation log (status.json "escalation"); E3 (seed level) and the core levels share the step count
        lvl = 0

        def seed_evidence(seed):
            ev.update(seed_mode=seed["mode"], seed_unitigs=seed["n_unitigs"], seed_hit=seed["n_hit"], seed_bait=len(seed["ids"]))
            if seed.get("subset_frac", 1.0) < 1.0:
                ev["seed_subset_frac"] = round(seed["subset_frac"], 4)
                if seed.get("subset_fallback"):
                    ev["seed_subset_fallback"] = seed["subset_fallback"]
            if seed["weak"]:
                ev["weak_seed"] = True
            if seed["taxon_unchecked"]:
                ev["taxon_unchecked"] = True
            if seed["groups"]:
                ev["foreign_groups"] = seed["groups"]
            ev.update(seed.get("evidence") or {})                # A2: syncasm_exit ...
            for w in seed.get("warnings") or []:                 # A2 / A3: syncasm_crash_after_utg, taxon_absent_in_db ...
                ws = run.status.setdefault("warnings", [])
                if w not in ws:
                    ws.append(w)
        seed_evidence(seed)
        terminal = seed["status"] if seed["status"] != "ok" else None
        # ---- E3 (PLAN 8.2): seed foreign_only / not_found on a sample (frac < 1): resample at escalate_mult x, rerun the seed there (syncasm on the
        # larger sample, no subset fallback), at most once (shares escalate_steps with the core levels); an ok seed is recruited from scratch below.
        if terminal in ("foreign_only", "not_found") and assembler == "sdbg" and not run.over_budget():
            nlim = _next_limit(p, info) if lvl < p.escalate_steps else 0
            if nlim:
                trig3 = f"seed_{terminal}"
                ej = run.work / "escalate1" / "esc.json"
                est = run.stage("escalate1", [reads], [ej], extra=f"limit={nlim}|seed_mode={seed_mode}")
                run.status["escalation"] = esc

                def f_escalate_seed():
                    atomic_write(ej, json.dumps(_escalate_seed(run, 1, nlim, trig3, inputs, info, seed_mode)))
                run.timed("escalate1", f_escalate_seed, est)
                ejd = json.loads(ej.read_text())
                esc.append(ejd["escalation"])
                lvl = 1
                info, seed = ejd["sample"], ejd["seed"]
                reads = ejd["path"]
                seed_evidence(seed)
                terminal = seed["status"] if seed["status"] != "ok" else None
        cache: dict = {}
        rec: dict | None = None
        rec_fq = reads
        if not terminal:
            # ---- recruit (early stop: the sDBG of the recruited reads already holds a closed ring)
            rj = run.work / "recruit" / "recruit.json"
            st = run.stage("recruit", [reads, seed["bait_fa"]], [rj, run.work / "recruit" / "rec.fq"])

            def check(rec_fq_):
                with prof.seg("recruit.sdbg"):
                    comps = sg.assemble([r.seq for r in read_fastx(rec_fq_)], p)
                cache["comps"] = comps
                if any(c.cyclic and c.total_len >= p.screen_min for c in comps):
                    return True, None
                with prof.seg("recruit.next_bait"):
                    return _next_bait(comps)

            def _next_bait(comps):
                results = th.thread_assembly(comps, p)
                cands, _ = paths.candidates_from_sdbg(results, p)
                wd = run.work / "recruit" / "next"
                wd.mkdir(parents=True, exist_ok=True)
                paths.annotate_cands(cands, p, workdir=wd)
                bait = [(c.id, c.seq) for c in cands if c.genes]
                if not bait:
                    return False, None
                write_fasta(wd / "bait.fa", bait, width=0)
                return False, str(wd / "bait.fa")

            def f_recruit():
                r = rc.recruit(reads, seed["bait_fa"], p, run.work / "recruit", check if assembler == "sdbg" else None)
                atomic_write(rj, json.dumps(r.__dict__))
            run.timed("recruit", f_recruit, st)
            rec = json.loads(rj.read_text())
            rec_fq = rec["rec_fq"]
            ev.update(recruit_rounds=rec["rounds"], recruit_reads=rec["n_reads"], recruit_depth=round(rec["depth"], 1))
            if rec.get("cov_depth"):
                ev["recruit_cov_depth"] = round(rec["cov_depth"], 1)
            if rec.get("walk_rounds"):
                ev["recruit_walk_rounds"] = rec["walk_rounds"]
            if rec["low_depth"]:
                ev["low_depth"] = True
            if rec["n_reads"] == 0:
                terminal = "not_found"
        if run.over_budget():
            terminal = terminal or "resource_limit"
        # ---- core
        cj = run.work / "core" / "result.json"
        if assembler == "flye" and not terminal:
            # ---- flye (DESIGN_GFA §3.5): recruit -> flye -> parse_gfa -> candidates_from_graph -> replicons -> decide
            from mtasm.asm import flye as fl
            fgfa = run.work / "flye" / "assembly_graph.gfa"
            st = run.stage("flye", [rec_fq], [fgfa])
            run.timed("flye", lambda: fl.run_flye(rec_fq, p, run.work / "flye"), st)
            st = run.stage("core", [fgfa], [cj], extra="flye")

            def f_core_flye():
                from mtasm.contigs.load import flye_circular_edges
                from mtasm.io.gfa import parse_gfa
                fi = run.work / "flye" / "assembly_info.txt"
                circ = flye_circular_edges(fi) if fi.exists() else {}
                g = parse_gfa(fgfa, circular={k: v for k, v in circ.items() if k != "__paths__"})
                g.circ_paths = circ.get("__paths__", [])
                g.has_reads = True
                ev["flye"] = {"segments": len(g.nodes), "links": len(g.edges), "circ_paths": len(g.circ_paths)}
                _core_graph(run, g, None, rec_fq, cj, utg_src=fgfa, terminal=None if g.nodes else "not_found")
            run.timed("core", f_core_flye, st)
            run.status["escalation_skipped"] = "assembler:flye"                  # A5
        else:
            run.status["escalation"] = esc
            while True:
                trig = None
                nlim = _next_limit(p, info) if (rec is not None and not terminal and assembler == "sdbg" and lvl < p.escalate_steps
                                                and not run.over_budget()) else 0
                ej = run.work / f"escalate{lvl + 1}" / "esc.json"
                if nlim:                                 # P1: a larger superset sample is available
                    est = run.stage(f"escalate{lvl + 1}", [rec_fq, seed["bait_fa"]], [ej, run.work / f"escalate{lvl + 1}" / "recruit" / "rec.fq"],
                                    extra=f"limit={nlim}")
                    if run.resume and est.done():        # the same escalation was already done by the earlier run: reuse it
                        trig = "resume"
                    elif rec["depth"] < (p.escalate_pre_depth or p.min_depth):        # E1: hard floor only; shallow-but-ok depth is judged after the core
                        trig = f"pre:depth<{(p.escalate_pre_depth or p.min_depth):g}"
                if not nlim and trig is None:
                    run.status["escalation_skipped"] = _skip_reason(p, info, rec, terminal, assembler, lvl, run)      # A5: never silent
                if trig is None:
                    st = run.stage("core", [rec_fq] if not terminal else [], [cj])
                    if terminal:
                        st.params_hash += "|" + terminal
                    run.timed("core", lambda: _core(run, rec_fq, assembler, cache, cj, terminal, seed), st)
                    if nlim:
                        trig, skipped = _post_core_decision(json.loads(cj.read_text()), p, rec.get("end_depth_raw"))       # E2 / E4
                        if trig is None:
                            run.status["escalation_skipped"] = skipped
                if trig is None:
                    break
                prev = rec

                def f_escalate():
                    atomic_write(ej, json.dumps(_escalate(run, lvl + 1, nlim, trig, inputs, info, prev, seed)))
                run.timed(f"escalate{lvl + 1}", f_escalate, est)
                ejd = json.loads(ej.read_text())
                esc.append(ejd["escalation"])
                rec = ejd["rec"]
                rec_fq, lvl = rec["rec_fq"], lvl + 1
                info = ejd["sample"]
                cache.pop("comps", None)                 # the cached sDBG is of the previous (smaller) recruited set
                d0 = prev.get("depth") or 0.0
                if ev.get("recruit_cov_depth") and d0 > 0:      # LC3: the seed-window depth scales with the merged read set
                    ev["recruit_cov_depth"] = round(ev["recruit_cov_depth"] * rec["depth"] / d0, 1)
                ev.update(recruit_reads=rec["n_reads"], recruit_depth=round(rec["depth"], 1))
                ev.pop("low_depth", None)
                if rec["low_depth"]:
                    ev["low_depth"] = True
        res = json.loads(cj.read_text())
        if not profile:
            tools.TRACE = None              # --profile keeps tracing so export (mitom) calls are timed too
        run.status.update(status=res["status"], kind=res["kind"], reasons=res["reasons"])
        _apply_core_notes(run, res)
        if res["length_warnings"]:
            ev["length_warnings"] = res["length_warnings"]
        if res.get("repeat_span"):                  # DESIGN_repeat_span: masked rerun / repfill summary (absent when off)
            ev["repeat_span"] = res["repeat_span"]
        # ---- export
        run.status["annotate"] = annotate
        _export(run, res, rec, annotate)
        if profile:
            run.status["profile"] = prof.RECORDS
            atomic_write(run.out / "profile.md", prof.table() + "\n")
        run.flush()
        if keep < 2 and res["exit_code"] == 0:
            run.status["work_cleaned"] = cleanup_work(run, keep)
            run.flush()
        return res["exit_code"]
    except Exception as e:                       # internal failure: error status, exit 3 (DESIGN 7)
        run.status.update(status="error", kind="none", error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc())
        run.flush()
        print(f"mtasm: error: {e}", flush=True)
        return 3


# ------------------------------------------------------------------------------------------------ function B / flye (Step 4)
def _contig_cands(contigs: dict, p: Params, wd: Path) -> tuple:
    """FASTA input (DESIGN_GFA §3.6 step 3): locate_pcg on contigs with screen_min <= len <= max_mt_len (plus longer ones while the
    total stays <= SCREEN_MAX_BASES, for numt_flag); gene-bearing ones -> paths.candidates_from_contigs. A long contig flagged by
    numt_flag -> unres {"reason": "numt_candidate"}, no candidate. Returns (cands, unres, info)."""
    from mtasm.contigs.load import numt_flag
    from mtasm.core.screen import fasta_screen_sets
    first, fallback, mode = fasta_screen_sets(contigs, p)
    info = {"n_contigs": len(contigs), "screen_mode": mode, "screened": len(first), "long": sum(1 for s in contigs.values() if len(s) > p.max_mt_len),
            "fallback": False, "short_ignored": sum(1 for s in contigs.values() if len(s) < p.screen_min)}
    todo = list(first)
    unres: list = []
    by: dict = {}

    def run(items):
        if not items:
            return
        wd.mkdir(parents=True, exist_ok=True)
        fa = wd / "screen_contigs.fa"
        write_fasta(fa, items, width=0)
        for h in genes.locate_pcg(fa, p, wd):
            by.setdefault(h.node, []).append(h)
    run(first)
    if not by and fallback:                 # R6: 0 PCG hits on the <= SCREEN_FIRST_MAX_LEN pass -> the long contigs too
        run(fallback)
        todo += fallback
        info["fallback"] = True
    keep = []
    for n, s in todo:
        hs = by.get(n)
        if not hs:
            continue
        if len(s) > p.max_mt_len:
            if numt_flag(len(s), hs, p):
                unres.append({"reason": "numt_candidate", "contig": n, "length": len(s), "n_genes": len(hs)})
                continue
        keep.append((n, s))
    info["with_genes"] = len(keep)
    return paths.candidates_from_contigs(keep, p), unres, info


def _core_graph(run: Run, g, contigs: dict | None, reads, outjson: Path, utg_src=None, terminal: str | None = None):
    """Function B core and --assembler flye core (DESIGN_GFA §3.5-3.6): screen_graph -> candidates_from_graph (GFA) or
    _contig_cands (FASTA) -> replicons -> decide -> GFA export (input graph's mt components) -> polish (with reads) -> canon.
    result.json has the same keys as _core plus "unresolved" (candidates_from_graph diagnostics) and "input"."""
    from mtasm.core.screen import mt_subgraph, prefilter, screen_graph
    from mtasm.core.graphcand import candidates_from_graph
    p = run.p
    wd = run.work / "core"
    warns: list = []
    wd.mkdir(parents=True, exist_ok=True)
    has_reads = reads is not None
    names, ing, gi_rows, comps = None, {}, None, []
    cands, unres = [], []
    inp: dict = {}
    if terminal is None and g is not None:
        inp = {"type": "gfa", "segments": len(g.nodes), "links": len(g.edges), "bases": sum(n.length for n in g.nodes.values()),
               "circ_paths": len(getattr(g, "circ_paths", None) or [])}
        with prof.seg("core.screen"):
            seeds, _ = screen_graph(g, p, wd / "screen")
            inp["prefilter"] = prefilter(g, p)[1]
        inp["seeds"] = len(seeds)
        if seeds:
            with prof.seg("core.graphcand"):
                cands, unres = candidates_from_graph(g, p, reads=reads, workdir=wd)
            comps = mt_subgraph(g, seeds, p)
            inp["mt_components"] = [len(c) for c in comps]
    elif terminal is None:
        with prof.seg("core.screen"):
            cands, unres, info = _contig_cands(contigs or {}, p, wd / "screen")
        inp = dict(type="fasta", **info)
    if terminal is None and not cands:
        terminal = "numt_only" if any(u.get("reason") == "numt_candidate" for u in unres) else "not_found"
    if cands:
        with prof.seg("core.replicons_circ"):
            rs = paths.replicons(cands, reads, p, workdir=wd, unresolved=unres)
    else:
        rs = paths.RepliconSet(unresolved=list(unres))
    with prof.seg("core.decide"):
        dec = dc.decide(rs, p, has_reads=has_reads, terminal=terminal, foreign_probe=_foreign_probe(p, wd))
    reps = dec.mt_circles + dec.mt_partial
    graph = {"written": False, "reason": "fasta_input" if g is None else (f"terminal:{terminal}" if not reps else "")}
    if g is not None and reps:
        try:                                          # diagnostic output: never fails the run
            from mtasm.contigs.graphout import export_input_graph
            from mtasm.export import writer as _w
            rn = _w.unit_names([(r.verdict, r.reason) for r in reps], run.prefix)
            gi = export_input_graph(g, comps, reps, wd / "graph", rep_names=rn, utg_src=utg_src, max_bases=_w.GFA_MAX_BASES)
            names, ing, gi_rows = gi["names"], gi["in_graph"], gi["rows"]
            graph = {"written": bool(gi["files"]), "reason": gi["reason"], "stats": gi["stats"], "files": gi["files"]}
        except Exception as e:
            graph = {"written": False, "reason": f"error: {e}"}
    finals: list = []
    for r in reps:
        r.graph_length = r.best.length
    with prof.seg("core.polish"):
        pol = pl.polish_all({str(i): r.best.seq for i, r in enumerate(reps)}, reads, p, wd, **_polish_args(dec, reps))      # reads None: no-op; A1 competitive assignment
    for i, r in enumerate(reps):
        seq, st = pol[str(i)]
        _polish_note(warns, r, st)
        with prof.seg("core.canon"):
            cr = cn.CanonResult(seq=seq) if _is_linear(r) else cn.canon(seq, p, wd)   # linear molecule: never rotate
        r.best.seq, r.best.length = cr.seq, len(cr.seq)
        r.canon = cr.canon
        finals.append((len(cr.seq), st.get("changes", 0) > 0))
    if graph.get("written") and "mito.paths.tsv" in graph.get("files", []) and gi_rows is not None:
        try:
            sg.write_paths_tsv(wd / "graph" / "mito.paths.tsv", gi_rows, finals)
        except Exception as e:
            graph["paths_tsv_final"] = f"error: {e}"
    allr = dec.mt_circles + dec.mt_partial + dec.excluded
    res = {"decision": dec.summary(), "exit_code": dec.exit_code, "status": dec.status, "kind": dec.kind,
           "reasons": list(dec.reasons) + (["platform_experimental:ONT"] if p.platform == "ONT" else []),
           "replicons": [_rep_dict(r, names, ing) for r in allr], "graph": graph, "n_unresolved": dec.n_unresolved,
           "length_warnings": dec.length_warnings, "unresolved": unres, "input": inp, "warnings": warns, "dropped_tiny_circles": dec.dropped_tiny}
    atomic_write(outjson, json.dumps(res, default=str))


def _combine_reads(paths: list, out) -> str:
    """R7 H5: stream several FASTA/FASTQ read files into one FASTA (minimap2 / racon accept it). Names get a file index
    prefix so duplicates across files stay distinct. Always rewritten (the read set may differ from a previous run)."""
    from mtasm.io.fastx import read_fastx, write_fasta
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".fa.tmp")

    def recs():
        for k, f in enumerate(paths):
            for r in read_fastx(f):
                yield (f"f{k}_{r.name}", r.seq)
    with open(tmp, "w") as fh:
        write_fasta(fh, recs())
    os.replace(tmp, out)
    return str(out)


def run_contigs(inp, outdir, p: Params | None = None, reads=None, resume=False, keep_work=False, keep: int = 1, prefix=None, annotate="auto",
                profile=False, resume_ignore_code=False) -> int:
    """mtasm contigs -i <gfa|fasta> [--reads ...] -o OUT (function B, DESIGN_GFA §3.6). Without reads graph rings are not
    read-verified (evidence circ_evidence=graph_only) and repeats are never guessed (unresolved_part, repeat_conflict)."""
    p = p if p is not None else Params()
    from mtasm.contigs.load import InputError, load_input
    inp = str(inp)
    reads = [str(x) for x in reads] if reads else None
    for x in [inp] + (reads or []):
        if not os.path.exists(x):
            print(f"mtasm: input not found: {x}", flush=True)
            return 2
    err = preflight([inp] + (reads or []), p, ["diamond"] + (["minimap2"] if reads else [])) or mitom_required(annotate)
    if err:
        print(f"mtasm: error: {err}", file=sys.stderr, flush=True)
        return 2
    try:
        g, contigs = load_input(inp, Path(outdir) / "work" / "input")
    except InputError as e:
        print(f"mtasm contigs: {e}", file=sys.stderr, flush=True)
        return 2
    keep = 2 if keep_work else keep
    rd = reads[0] if reads and len(reads) == 1 else reads
    prefix = prefix or default_prefix(inp)
    run = Run(outdir, p, resume, prefix, ignore_code=resume_ignore_code)
    run.inputs = [inp] + (reads or [])
    if profile:
        prof.enable()
    ev = run.status["evidence"]
    ev["input_type"] = "gfa" if g is not None else "fasta"
    if rd is None:
        ev["circ_evidence"] = "graph_only" if g is not None else "sequence_only"     # G4: no read check of any junction
        ev["evidence"] = "e1_only(no_reads)"        # R6: candidates.tsv / summary.txt / headers: E1 only, no E2
    tools.TRACE = run.status["tool_calls"] = []
    try:
        run.status["tool_versions"] = _tool_versions()
        cj = run.work / "core" / "result.json"
        st = run.stage("core", run.inputs, [cj], extra="contigs")
        if isinstance(rd, list):                     # R7 H5: several read files -> one combined FASTA (core takes one path)
            rd = _combine_reads(rd, run.work / "input" / "reads.fa")
        run.timed("core", lambda: _core_graph(run, g, contigs, rd, cj), st)
        res = json.loads(cj.read_text())
        if not profile:
            tools.TRACE = None
        run.status.update(status=res["status"], kind=res["kind"], reasons=res["reasons"])
        _apply_core_notes(run, res)
        _apply_core_notes(run, {"warnings": taxon_mod.taxon_warnings(p) if p.taxon else []})     # R4: taxon_resolved_to / taxon_absent_in_db
        ev["graph_input"] = res.get("input", {})
        if res.get("unresolved"):
            ev["unresolved"] = res["unresolved"]
        if res["length_warnings"]:
            ev["length_warnings"] = res["length_warnings"]
        run.status["annotate"] = annotate
        _export(run, res, None, annotate)
        if profile:
            run.status["profile"] = prof.RECORDS
            atomic_write(run.out / "profile.md", prof.table() + "\n")
        run.flush()
        return res["exit_code"]
    except Exception as e:
        run.status.update(status="error", kind="none", error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc())
        run.flush()
        print(f"mtasm: error: {e}", flush=True)
        return 3
