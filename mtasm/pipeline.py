"""Function A pipeline (DESIGN 5 / 7 / 8): sample -> seed -> recruit -> core (assemble .. decide, polish, canon) -> export.
Resumable: work/<stage>/.done (Stage). The core stage's result is stored as work/core/result.json so export can be redone
without recomputation. Only clean terminal states exit 0; an internal failure writes status=error and exits 3."""
from __future__ import annotations
import json
import os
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

    def stage(self, name, inputs=(), outputs=()):
        return Stage(self.work, name, inputs, outputs, self.p.hash())

    def timed(self, name, fn, st: Stage):
        """Run fn unless st is done (resume). Records wall / cpu / rss; checks --max-cpu-sec."""
        if self.resume and st.done():
            self.status["stages"][name] = {"skipped": True}
            return False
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


def _tool_versions() -> dict:
    return {n: tools.version(n) for n in ("syncasm", "minimap2", "diamond")}


def _gc(d: dict) -> str:
    if not d:
        return "pcg0/13,rrna0/2"
    return f"pcg{d['pcg']},rrna{d['rrna']}"


def _rep_dict(r) -> dict:
    c = r.circ
    return {"id": r.id, "seq": r.best.seq, "length": r.best.length, "role": r.role, "verdict": r.verdict, "reason": r.reason,
            "depth": round(r.depth, 2), "rel_copy": round(r.rel_copy, 3), "circular": c.circular, "method": c.method,
            "span_reads": c.span_reads, "repcheck": r.repcheck, "gene_completeness": r.gene_completeness,
            "n_genes": len(r.best.genes), "canon": getattr(r, "canon", ""),
            "variants": [{k: v for k, v in x.items()} for x in r.variants if isinstance(x, dict)]}


def _core(run: Run, reads: str, assembler: str, comps_cache: dict, outjson: Path, terminal: str | None):
    p = run.p
    wd = run.work / "core"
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
        for r in reps:                                # polish then canon (COX1 start); evidence is not recomputed here
            with prof.seg("core.polish"):
                seq, st = pl.polish(r.best.seq, reads, p, wd)
            with prof.seg("core.canon"):
                cr = cn.canon(seq, p, wd)
            r.best.seq, r.best.length = cr.seq, len(cr.seq)
            r.canon = cr.canon
    allr = dec.mt_circles + dec.mt_partial + dec.excluded
    res = {"decision": dec.summary(), "exit_code": dec.exit_code, "status": dec.status, "kind": dec.kind,
           "reasons": dec.reasons, "replicons": [_rep_dict(r) for r in allr], "n_unresolved": dec.n_unresolved,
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


def run_reads(inputs, outdir, p: Params, resume=False, keep_work=False, prefix=None, assembler="sdbg", seed_mode="syncasm",
              annotate="fast", profile=False) -> int:
    inputs = [str(x) for x in inputs]
    for x in inputs:
        if not os.path.exists(x):
            print(f"mtasm: input not found: {x}", flush=True)
            return 2
    prefix = prefix or Path(inputs[0]).name.split(".")[0]
    run = Run(outdir, p, resume, prefix)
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
        st = run.stage("seed", [reads], [sj])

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
        if not keep_work and False:
            pass
        return res["exit_code"]
    except Exception as e:                       # internal failure: error status, exit 3 (DESIGN 7)
        run.status.update(status="error", kind="none", error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc())
        run.flush()
        print(f"mtasm: error: {e}", flush=True)
        return 3
