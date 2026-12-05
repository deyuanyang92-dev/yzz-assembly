"""Function A pipeline (DESIGN 5 / 7 / 8): sample -> seed -> recruit -> core (assemble .. decide, polish, canon) -> export.
Resumable: work/<stage>/.done (Stage). The core stage's result is stored as work/core/result.json so export can be redone
without recomputation. Only clean terminal states exit 0; an internal failure writes status=error and exits 3."""
from __future__ import annotations
import json
import os
import sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")    # before numpy import: BLAS spin threads burn CPU
import resource
import time
import traceback
from pathlib import Path
from mtasm import profile as prof, tools
from mtasm.config import Params
from mtasm.core import canon as cn, decide as dc, genes, paths, polish as pl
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
    def __init__(self, outdir, p: Params, resume: bool, prefix: str):
        self.out = Path(outdir)
        self.work = self.out / "work"
        self.work.mkdir(parents=True, exist_ok=True)
        self.p, self.resume, self.prefix = p, resume, prefix
        self.status: dict = {"status": "running", "kind": "none", "prefix": prefix, "reasons": [], "stages": {},
                             "param_hash": p.hash(), "params": p.as_dict(), "evidence": {}}
        self.t0, self.c0 = time.time(), _cpu()
        self.inputs: list = []
        self._stages: dict = {}                      # name -> (Stage, fn) of every stage seen so far (producers for restore_pruned)

    def stage(self, name, inputs=(), outputs=(), extra: str = ""):
        """extra: stage-specific parameters that are not in Params (e.g. seed_mode); they join the params hash of this stage only."""
        return Stage(self.work, name, inputs, outputs, self.p.hash() + (f"|{extra}" if extra else ""))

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


def _gc(d: dict) -> str:
    if not d:
        return "pcg0/13,rrna0/2"
    return f"pcg{d['pcg']},rrna{d['rrna']}"


def _rep_dict(r, names=None, ing=None) -> dict:
    c = r.circ
    segs = [f"{names[k]}{s}" for k, s in r.best.segs if names and k in names]
    if len(segs) != len(r.best.segs):
        segs = []
    return {"id": r.id, "segs": segs, "in_graph_path": int((ing or {}).get(r.id, 0)), "seq": r.best.seq, "length": r.best.length, "graph_length": int(getattr(r, "graph_length", r.best.length)), "role": r.role, "verdict": r.verdict, "reason": r.reason,
            "depth": round(r.depth, 2), "rel_copy": round(r.rel_copy, 3), "circular": c.circular, "method": c.method,
            "span_reads": c.span_reads, "repcheck": r.repcheck, "gene_completeness": r.gene_completeness,
            "n_genes": len(r.best.genes), "canon": getattr(r, "canon", ""),
            "variants": [{k: v for k, v in x.items()} for x in r.variants if isinstance(x, dict)]}


def _core(run: Run, reads: str, assembler: str, comps_cache: dict, outjson: Path, terminal: str | None):
    p = run.p
    wd = run.work / "core"
    names, ing, gi_rows = None, {}, None
    graph = {"written": False, "reason": f"terminal:{terminal}" if terminal else ""}
    if terminal:
        rs = paths.RepliconSet()
        dec = dc.decide(rs, p, has_reads=False, terminal=terminal)
        reps = []
    else:
        comps = comps_cache.get("comps")
        if comps is None:
            with prof.seg("core.sdbg"):
                comps = sg.assemble([r.seq for r in read_fastx(reads)], p)
        with prof.seg("core.thread_paths"):
            results = th.thread_assembly(comps, p)
            cands, unres = paths.candidates_from_sdbg(results, p, reads, wd)
        with prof.seg("core.replicons_circ"):
            rs = paths.replicons(cands, reads, p, workdir=wd, unresolved=unres)
        with prof.seg("core.decide"):
            dec = dc.decide(rs, p, has_reads=True)
        reps = dec.mt_circles + dec.mt_partial
        try:                                          # GFA is a diagnostic output: a failure here never fails the assembly
            from mtasm.export import writer as _w
            rn = _w.unit_names([(r.verdict, r.reason) for r in reps], run.prefix)
            gi = sg.export_graph(results, wd / "graph", {k for r in reps for k, _ in r.best.segs}, reps, max_bases=_w.GFA_MAX_BASES,
                                 rep_names=rn)
            names, ing, gi_rows = gi["names"], gi["in_graph"], gi["rows"]
            graph = {"written": True, "reason": gi["reason"], "stats": gi["stats"], "files": gi["files"]}
        except Exception as e:
            graph = {"written": False, "reason": f"error: {e}"}
        finals: list = []
        for r in reps:                                # polish then canon (COX1 start); evidence is not recomputed here
            r.graph_length = r.best.length            # length of the path as spelled in the (pre-polish) graph
            with prof.seg("core.polish"):
                seq, st = pl.polish(r.best.seq, reads, p, wd)
            with prof.seg("core.canon"):
                cr = cn.canon(seq, p, wd)
            r.best.seq, r.best.length = cr.seq, len(cr.seq)
            r.canon = cr.canon
            finals.append((len(cr.seq), st.get("changes", 0) > 0))
        if graph.get("written") and "mito.paths.tsv" in graph.get("files", []) and gi_rows is not None:
            try:                                      # mito.paths.tsv: add final_length / polished (the GFA itself stays the pre-polish graph)
                sg.write_paths_tsv(wd / "graph" / "mito.paths.tsv", gi_rows, finals)
            except Exception as e:
                graph["paths_tsv_final"] = f"error: {e}"
    allr = dec.mt_circles + dec.mt_partial + dec.excluded
    res = {"decision": dec.summary(), "exit_code": dec.exit_code, "status": dec.status, "kind": dec.kind,
           "reasons": list(dec.reasons) + (["platform_experimental:ONT"] if p.platform == "ONT" else []), "replicons": [_rep_dict(r, names, ing) for r in allr], "graph": graph, "n_unresolved": dec.n_unresolved,
           "length_warnings": dec.length_warnings}
    atomic_write(outjson, json.dumps(res))


def _export(run: Run, res: dict, rec: dict | None, mode: str):
    from mtasm.export import writer
    t, c = time.time(), _cpu()
    with prof.seg("export"):
        st = writer.export_run(run.out, run.prefix, run.p, res, run.status, rec, mode)
    st["export"].update(wall=round(time.time() - t, 2), cpu=round(_cpu() - c, 2))
    run.status = st


def run_export(outdir, annotate: str | None = None, prefix: str | None = None, taxon: str | None = None,
               gencode: int | None = None, threads: int | None = None) -> int:
    """mtasm export OUT: redo the export stage of a finished run (e.g. with another annotation engine)."""
    out = Path(outdir)
    sj, cj = out / "status.json", out / "work" / "core" / "result.json"
    if not sj.exists() or not cj.exists():
        print(f"mtasm export: {out} is not a finished mtasm run (status.json / work/core/result.json missing)", flush=True)
        return 2
    old = json.loads(sj.read_text())
    op = old.get("params", {})
    p = Params(taxon=taxon or op.get("taxon"), gencode=gencode or op.get("gencode", 5), threads=threads or op.get("threads", 4))
    run = Run(out, p, True, prefix or old.get("prefix") or out.name)
    run.status = {k: v for k, v in old.items() if k not in ("replicons", "annotation", "fallbacks", "outputs", "exit_code", "warnings")}
    rj = out / "work" / "recruit" / "recruit.json"
    rec = json.loads(rj.read_text()) if rj.exists() else None
    try:
        res = json.loads(cj.read_text())
        _export(run, res, rec, annotate or old.get("annotate", "mitom"))
        run.status["annotate"] = annotate or old.get("annotate", "mitom")
        run.flush()
        return run.status["exit_code"]
    except Exception as e:
        run.status.update(status="error", error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc())
        run.flush()
        print(f"mtasm export: error: {e}", flush=True)
        return 3


def run_reads(inputs, outdir, p: Params, resume=False, keep_work=False, keep: int = 1, prefix=None, assembler="sdbg", seed_mode="syncasm",
              annotate="fast", profile=False) -> int:
    if assembler == "flye":
        print("mtasm: --assembler flye is not implemented yet", file=sys.stderr, flush=True)
        return 2
    keep = 2 if keep_work else keep                  # --keep-work = --keep 2 (backward compatible alias)
    inputs = [str(x) for x in inputs]
    for x in inputs:
        if not os.path.exists(x):
            print(f"mtasm: input not found: {x}", flush=True)
            return 2
    prefix = prefix or Path(inputs[0]).name.split(".")[0]
    run = Run(outdir, p, resume, prefix)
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
        st = run.stage("seed", [reads], [sj], extra=f"seed_mode={seed_mode}")

        def f_seed():
            r = sd.seed(reads, p, run.work / "seed", seed_mode)
            atomic_write(sj, json.dumps(r.__dict__, default=str))
        run.timed("seed", f_seed, st)
        seed = json.loads(sj.read_text())
        ev.update(seed_mode=seed["mode"], seed_unitigs=seed["n_unitigs"], seed_hit=seed["n_hit"], seed_bait=len(seed["ids"]))
        if seed.get("subset_frac", 1.0) < 1.0:
            ev["seed_subset_frac"] = round(seed["subset_frac"], 4)
            if seed.get("subset_fallback"):
                ev["seed_subset_fallback"] = seed["subset_fallback"]
        if seed["weak"]:
            ev["weak_seed"] = True
        if seed["taxon_unchecked"]:
            ev["taxon_unchecked"] = True
        terminal = seed["status"] if seed["status"] != "ok" else None
        if seed["groups"]:
            ev["foreign_groups"] = seed["groups"]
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
            if rec["low_depth"]:
                ev["low_depth"] = True
            if rec["n_reads"] == 0:
                terminal = "not_found"
        if run.over_budget():
            terminal = terminal or "resource_limit"
        # ---- core
        cj = run.work / "core" / "result.json"
        st = run.stage("core", [rec_fq] if not terminal else [], [cj])
        if terminal:
            st.params_hash += "|" + terminal
        run.timed("core", lambda: _core(run, rec_fq, assembler, cache, cj, terminal), st)
        res = json.loads(cj.read_text())
        if not profile:
            tools.TRACE = None              # --profile keeps tracing so export (mitom) calls are timed too
        run.status.update(status=res["status"], kind=res["kind"], reasons=res["reasons"])
        if res["length_warnings"]:
            ev["length_warnings"] = res["length_warnings"]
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
