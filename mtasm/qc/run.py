"""mtasm qc orchestration (DESIGN_asmqc 6): load -> genes (1 diamond) -> struct -> [ref] -> pre-classify -> [reads: sample -> map level
by level -> readqc.analyze] -> classify / verdict -> write.
Outputs in OUTDIR/qc/: qc.json, qc.tsv, qc_genes.tsv, suggest/<label>__<seq>.trimmed.fa, stages/ (resume cache). qc never modifies its inputs.
Resume (DESIGN 6.3): sub-stages genes / struct / ref / sample / map_<label>_<set>_L<k> each keep stages/<name>/{.done, stage.json,
data.pkl}; key = input fingerprint (candidate sequences sha1; reads path + size + mtime via Stage inputs) + QcParams sub-group + core
Params + DB fingerprint, code hash = in-package import closure of the stage's qc module (provenance, as P0-8). readqc.analyze and the
verdict always rerun. The sampled read buckets are deleted at the end (the sample stage keeps only its meta; it reruns when a map level
is missing)."""
from __future__ import annotations
import dataclasses
import hashlib
import json
import os
import pickle
import re
import shutil
import tempfile
from pathlib import Path

import numpy as np

from .. import provenance
from ..config import Params, preset
from ..core import circ, polish
from ..io.fastx import write_fasta
from ..stage import Stage, atomic_write
from . import geneqc, inputs, readqc, refcmp, structqc
from .params import QcParams, qc_stage_params
from .verdict import EXIT, RANK, Reason, SeqEv, classify, judge_run, main_key, worst

QC_VERSION = "2"
TSV_COLS = ["label", "seq", "length", "declared", "class", "status", "reasons", "pcg", "pcg_frac", "best_group", "in_frac", "cox1_pident",
            "best_acc", "overlap", "trimmed_len", "ref_identity", "len_delta", "depth_med", "depth_min", "zero_gaps", "span_reads",
            "clip_conflict", "topology_reads", "indel_clusters", "breakpoints", "uncrossed", "corrected_len"]
GRADED = ("mt_main", "mt_extra", "foreign")
STAGE_CODE = {"genes": ["qc/geneqc.py"], "struct": ["qc/structqc.py"], "ref": ["qc/refcmp.py"], "sample": ["qc/readqc.py"],
              "map": ["qc/readqc.py"]}


def _sha(obj) -> str:
    return hashlib.sha1(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:16]


def _code_hash(stage: str) -> str:
    root = provenance.PKG
    files = set(provenance._all_files(root))
    if not any(f.endswith(".py") for f in files):
        from mtasm import __version__
        return "v:" + __version__
    return provenance._hash_files(root, provenance._closure(root, STAGE_CODE[stage], files))


class _Cache:
    """qc sub-stage cache: stages/<name>/{.done (mtasm.stage.Stage), stage.json (the key, readable), data.pkl}."""

    def __init__(self, root: Path, resume: bool, ignore_code: bool):
        self.root, self.resume, self.ignore_code = Path(root), resume, ignore_code
        self.log: dict = {}

    def stage(self, name: str, key: dict, code_stage: str, inputs=()) -> Stage:
        d = self.root / name
        return Stage(self.root, name, inputs=inputs, outputs=[d / "data.pkl"], params_hash=_sha(key), code_hash=_code_hash(code_stage),
                     ignore_code=self.ignore_code)

    def get(self, st: Stage):
        # data.pkl is written only by this class into the user's own OUTDIR/qc/stages (same trust as the rest of the run dir);
        # it holds plain dataclasses (SeqGenes / StructEv / dicts), never data from reads or third parties.
        if self.resume and st.done():
            try:
                with open(st.dir / "data.pkl", "rb") as fh:
                    data = pickle.load(fh)
                self.log[st.name] = "reused" + (f" (code {st.code_mismatch})" if st.code_mismatch else "")
                return data
            except Exception:
                pass
        st.invalidate()
        return None

    def put(self, st: Stage, key: dict, data) -> None:
        atomic_write(st.dir / "data.pkl", pickle.dumps(data))
        atomic_write(st.dir / "stage.json", json.dumps({"stage": st.name, "key": key, "code_hash": st.code_hash}, indent=1, default=str))
        st.mark()
        self.log[st.name] = "computed"

    def run(self, name: str, key: dict, code_stage: str, fn, inputs=()):
        st = self.stage(name, key, code_stage, inputs)
        data = self.get(st)
        if data is None:
            data = fn()
            self.put(st, key, data)
        return data


def _redundant_flags(evs: list, seqs: dict, tmp: str, p: Params, qp: QcParams) -> None:
    """Marks e.redundant_of_main for non-main candidates that align >= redundant_min_aln at >= redundant_id to the main candidate
    (chosen with verdict.main_key, the same key classify() uses; REVIEW_asmqc12 LOW-1), and records e.main_identity."""
    from .verdict import class_of
    cands = [e for e in evs if class_of(e, p, qp) == "mt_candidate"]
    if len(cands) < 2:
        return
    main = max(cands, key=main_key)
    others = {e.name: seqs[e.name] for e in cands if e is not main}
    per, _ = refcmp.align(others, seqs[main.name], tmp)
    for e in cands:
        if e is main:
            continue
        a = per.get(e.name)
        if a and a[2]:
            e.main_identity = round(a[1] / a[2], 4)
        if a and a[0] >= qp.redundant_min_aln and a[2] and a[1] / a[2] >= qp.redundant_id:
            e.redundant_of_main = True


def _taxon_hint(runs: dict, taxon: str | None, qp: QcParams) -> list:
    """REVIEW_asmqc12 MED-4: every candidate of every run is foreign, they agree on one best_group and are close to library records:
    the --taxon is probably wrong (or the whole sample is a contaminant). Reported, status unchanged."""
    if not taxon:
        return []
    allc = [e for res, evs in runs.values() for e in evs if e.cls in ("mt_main", "mt_extra", "foreign", "mt_conflict")]
    fr = [e for e in allc if e.cls == "foreign"]
    if not fr or len(fr) != len(allc):
        return []
    groups = {e.genes.best_group for e in fr}
    pid = sorted(e.genes.median_pident for e in fr if e.genes.median_pident is not None)
    if len(groups) != 1 or not pid or pid[len(pid) // 2] < qp.hint_min_pident:
        return []
    return [Reason("taxon_mismatch_or_contamination", None, {"taxon": taxon, "best_group": next(iter(groups)),
                                                             "median_pident": pid[len(pid) // 2], "n_seqs": len(fr)},
                   f"all candidates foreign, one best_group, median pident>={qp.hint_min_pident}: check --taxon", "foreign")]


def _depth_med(pafs: list, L: int, qp: QcParams) -> float:
    """Median folded coverage of the alignments readqc keeps (cheap: no cs parsing); used for the escalation check and non-graded depth."""
    keep = [(a.tstart, a.tend - a.tstart) for a in pafs if a.alen >= qp.min_aln_len and a.identity >= qp.min_read_id]
    if not keep or L <= 0:
        return 0.0
    return float(np.median(polish.coverage_from_ranges(L, keep)))


def _read_evidence(runs_evs: dict, reads: list, cache: _Cache, stdir: Path, p: Params, qp: QcParams, threads: int) -> dict:
    """Maps the reads level by level and fills e.reads / e.depth. runs_evs: label -> (evs, seqs) after the pre-classification.
    Returns the qc.json 'reads' block."""
    rpaths = [str(Path(x).resolve()) for x in reads]
    skey = {"reads": rpaths, "qp": qc_stage_params(qp, "sample"), "seed": p.seed}
    sample_dir = stdir / "sample"

    def do_sample():
        return readqc.sample_levels(rpaths, sample_dir / "buckets", p, qp)

    meta = cache.run("sample", skey, "sample", do_sample, inputs=rpaths)
    pad = max(p.rotate_pad, int(meta["pad_len"]))
    resampled = [False]

    def bucket(k):
        b = meta["buckets"][k]
        if not os.path.isfile(b):                     # deleted after an earlier run: redo the (deterministic) sample once
            if not resampled[0]:
                meta.update(readqc.sample_levels(rpaths, sample_dir / "buckets", p, qp))
                resampled[0] = True
        return meta["buckets"][k]

    plan = {}                                         # label -> list of (set name, {ref name: (ev, seq)})
    for label, (evs, seqs) in runs_evs.items():
        graded = [e for e in evs if e.cls in GRADED]
        sets = []
        if graded:
            sets.append(("A", graded))
        if len(graded) < len(evs):
            sets.append(("B", evs))                   # every sequence: depth of the non-graded ones (NUMT depth ratio)
        plan[label] = [(nm, {f"s{i}": (e, seqs[e.name]) for i, e in enumerate(lst)}) for nm, lst in sets]
    pafs = {(label, nm): {} for label, sets in plan.items() for nm, _ in sets}
    used = 0
    for k in range(len(meta["levels"])):
        used = k + 1
        for label, sets in plan.items():
            safe = re.sub(r"[^A-Za-z0-9._-]", "_", label)
            for nm, refs in sets:
                rk = {n: [e.name, e.declared, hashlib.sha1(s.encode()).hexdigest()] for n, (e, s) in refs.items()}
                key = {"refs": rk, "pad": pad, "level": k, "sample": _sha(skey), "preset": p.map_preset, "qp": qc_stage_params(qp, "map")}
                name = f"map_{safe}_{nm}_L{k}"
                out = stdir / name / "aln.paf"

                def do_map(refs=refs, out=out, k=k):
                    ext = {n: circ.ext_seq(s, pad) for n, (e, s) in refs.items()}
                    readqc.map_bucket(ext, bucket(k), out, p, threads, stdir / name)
                    return {"paf": str(out)}

                st = cache.stage(name, key, "map", inputs=rpaths)
                d = cache.get(st)
                if d is None or not os.path.isfile(d["paf"]):
                    d = do_map()
                    cache.put(st, key, d)
                for n, lst in readqc.load_pafs([d["paf"]], list(refs)).items():
                    pafs[(label, nm)].setdefault(n, []).extend(lst)
        # escalate only while some mt_main is below the target depth
        low = False
        for label, sets in plan.items():
            for nm, refs in sets[:1]:
                for n, (e, s) in refs.items():
                    if e.cls == "mt_main" and _depth_med(pafs[(label, nm)].get(n, []), len(s), qp) < qp.qc_target_depth:
                        low = True
        if not low:
            break
    for label, sets in plan.items():
        for nm, refs in sets:
            for n, (e, s) in refs.items():
                al = pafs[(label, nm)].get(n, [])
                if nm == "A":
                    e.reads = readqc.analyze(s, e.declared, al, len(s) + pad, e.genes.hits if e.genes else [], p, qp)
                    e.depth = e.reads.depth_median
                elif e.cls not in GRADED:
                    e.depth = round(_depth_med(al, len(s), qp), 1)
    shutil.rmtree(sample_dir / "buckets", ignore_errors=True)
    return {"checked": True, "source": rpaths, "est_bases": meta["est_bases"], "sample_bases": meta["sample_bases"],
            "levels": meta["levels"], "levels_used": used, "bases_used": int(sum(meta["bucket_bases"][:used])),
            "pad": pad, "seed": meta["seed"], "salt": meta["salt"],
            "median_depth_main": {label: next((e.depth for e in evs if e.cls == "mt_main"), None) for label, (evs, _) in runs_evs.items()}}


def run_qc(files: list, outdir, taxon: str | None = None, gencode: int | None = None, db: str | None = None, threads: int = 4,
           ref: str | None = None, p: Params | None = None, qp: QcParams | None = None, reads=None, exit_by: str = "best",
           resume: bool = False, ignore_code: bool = False) -> tuple:
    """files: [(fasta path, label)]. reads: list of read files (None / [] = no R evidence: status capped at unverified,
    read_qc_unchecked). Returns (qc dict, exit code). Raises tools.ToolError when diamond / minimap2 fails.
    exit_by: 'best' (default) = top-level status / exit code of the best run (a comparison where one tool produced nothing is not
    no_output), 'worst' = of the worst run (REVIEW_asmqc12 MED-6). Both are written to qc.json (status_best / status_worst).
    resume / ignore_code: reuse sub-stages under OUTDIR/qc/stages (see module doc)."""
    if exit_by not in ("best", "worst"):
        raise ValueError(f"exit_by must be best or worst, not {exit_by!r}")
    p = dataclasses.replace(p) if p else preset("HIFI")          # never mutate the caller's Params
    qp = qp or QcParams()
    reads = [r for r in (reads or []) if r]
    resume = resume or ignore_code
    p.threads, p.taxon = threads, taxon
    p.gencode = 5                                   # detection code (DESIGN 4.1); the inferred code is only reported
    out = Path(outdir) / "qc"
    (out / "suggest").mkdir(parents=True, exist_ok=True)
    work = out / "work"
    work.mkdir(exist_ok=True)
    cands = []
    for path, label in files:
        cands.extend(inputs.load(path, label))
    qfa = work / "cands.fa"
    write_fasta(str(qfa), [(c.qid, c.seq) for c in cands]) if cands else None
    dbp = Path(db) if db else geneqc.db_dir(p)
    taxon_used, taxon_from = geneqc.normalise_taxon(taxon, geneqc.db_index(dbp), qp.taxon_min_acc)
    stdir = out / "stages"
    cache = _Cache(stdir, resume, ignore_code)
    cfp = _sha([[c.qid, c.declared, hashlib.sha1(c.seq.encode()).hexdigest()] for c in cands])
    pcore = {k: v for k, v in p.as_dict().items() if k not in ("threads", "taxon")}
    dbfp = provenance.db_fingerprint(p, dbp)["fingerprint"]
    gkey = {"cands": cfp, "taxon": taxon_used, "qp": qc_stage_params(qp, "genes"), "p": pcore, "db": dbfp}
    genes = cache.run("genes", gkey, "genes",
                      lambda: geneqc.run(str(qfa), {c.qid: len(c.seq) for c in cands}, taxon_used, p, qp, work, dbp)) if cands else {}
    skey = {"cands": cfp, "qp": qc_stage_params(qp, "struct"), "p": pcore}
    structs = cache.run("struct", skey, "struct", lambda: {c.qid: structqc.analyze(c.seq, p, qp) for c in cands}) if cands else {}
    all_hits = [h for g in genes.values() for h in g.hits]
    code, code_src = geneqc.infer_gencode(all_hits, taxon, gencode, qp)
    ref_seq = None
    refs_cmp = {}
    if ref and cands:
        recs = refcmp.read_fa(ref)[0]
        ref_seq = "".join(recs.values()) if recs else None
        if ref_seq:
            def do_ref():
                o = {}
                for c in cands:
                    with tempfile.TemporaryDirectory(prefix="qc_ref_") as t:
                        o[c.qid] = refcmp.compare(c.seq, ref_seq, t)
                return o
            refs_cmp = cache.run("ref", {"cands": cfp, "ref": hashlib.sha1(ref_seq.encode()).hexdigest()}, "ref", do_ref)
    runs, seq_rows, gene_rows = {}, [], []
    labels = list(dict.fromkeys(l for _, l in files))
    pre = {}
    for label in labels:
        cs = [c for c in cands if c.label == label]
        evs = []
        seqs = {}
        for c in cs:
            seqs[c.name] = c.seq
            e = SeqEv(label, c.name, len(c.seq), c.declared, genes[c.qid], structs[c.qid])
            e.ref = refs_cmp.get(c.qid)
            evs.append(e)
        if evs:
            with tempfile.TemporaryDirectory(prefix="qc_red_") as t:
                _redundant_flags(evs, seqs, t, p, qp)
            classify(evs, p, qp)                     # pre-classification (no depth): which sequences are graded / mapped as such
        pre[label] = (evs, seqs)
    reads_doc = {"checked": False, "note": "no --reads: R evidence not checked, status capped at unverified (read_qc_unchecked)"}
    if reads and any(evs for evs, _ in pre.values()):
        reads_doc = _read_evidence({l: v for l, v in pre.items() if v[0]}, reads, cache, stdir, p, qp, threads)
    for label in labels:
        evs = pre[label][0]
        res = judge_run(evs, p, qp, taxon_used, reads_checked=bool(reads_doc["checked"]))
        runs[label] = (res, evs)
    # ------------------------------------------------------------------ write
    sts = [r[0]["status"] for r in runs.values()]
    st_worst = worst(sts)
    st_best = max(sts, key=RANK.__getitem__) if sts else st_worst
    hints = _taxon_hint(runs, taxon_used, qp)
    nfused = sum(len(g.fused_split) for g in genes.values())
    doc = {"qc_version": QC_VERSION, "status": st_best if exit_by == "best" else st_worst, "status_best": st_best,
           "status_worst": st_worst, "exit_by": exit_by, "hints": [r.as_dict() for r in hints],
           "taxon": {"given": taxon, "used": taxon_used, "normalised_from": taxon_from, "source": "--taxon" if taxon else None,
                     "min_acc": qp.taxon_min_acc},
           "db": {"dir": str(dbp), "fused_records_split": nfused,
                  "note": "run 'mtasm dbcheck' on the library to find fused records" if nfused else None},
           "gencode": {"value": code, "source": code_src},
           "reads": reads_doc, "resume": {"enabled": resume, "ignore_code": ignore_code, "stages": cache.log},
           "runs": {}, "sequences": [],
           "params": {"qc": qp.__dict__, "diamond_gencode": 5, "threads": threads},
           "skipped": ["rrna (nhmmer)", "repcheck (tandem indels: flank k-mer test instead)", "gfa", "--emit-depth"] +
                      ([] if reads_doc["checked"] else ["readqc (R, no --reads)"]) + ([] if ref else ["ref (F, no --ref)"])}
    for label, (res, evs) in runs.items():
        doc["runs"][label] = {"status": res["status"], "reasons": [r.as_dict() for r in res["reasons"]],
                              "recommended": res["recommended"], "classes": res["classes"], "extra": res["extra"],
                              "summary": res.get("summary", {})}
        for e in evs:
            g, s = e.genes, e.struct
            doc["sequences"].append({"label": label, "id": e.name, "length": e.length, "declared_topology": e.declared, "class": e.cls,
                                     "status": e.status, "reasons": [r.as_dict() for r in e.reasons],
                                     "genes": {"pcg": f"{len(g.pcg)}/{g.n_expected}", "pcg_found": g.pcg, "pcg_frac": round(g.pcg_frac, 3),
                                               "best_group": g.best_group, "best_acc": g.best_acc, "cox1_pident": g.cox1_pident,
                                               "median_pident": g.median_pident, "in_frac": g.in_frac, "dup": g.dup, "frame_warn": g.frame_warn,
                                               "missing": g.missing, "rescued": g.rescued, "n_primary": g.n_primary,
                                               "fused_split": g.fused_split},
                                     "main_identity": e.main_identity,
                                     "struct": {"overlap": s.overlap, "overlap_identity": s.overlap_identity,
                                                "overlap_method": s.overlap_method, "trimmed_length": s.trimmed_length, "concatemer": s.concatemer,
                                                "dimer": s.dimer, "period": s.period, "copies": s.copies, "itr": s.itr},
                                     "ref": e.ref, "depth": e.depth, "reads": e.reads.as_dict() if e.reads is not None else None,
                                     "skipped_checks": (list(e.reads.skipped_checks) if e.reads is not None
                                                        else (["all read checks (no reads mapped)"] if reads_doc["checked"] else
                                                              ["all read checks (no --reads)"]))})
            rv = e.reads
            rc = ",".join(r.code for r in e.reasons)
            seq_rows.append([label, e.name, e.length, e.declared, e.cls, e.status, rc or "-", f"{len(g.pcg)}/{g.n_expected}",
                             f"{g.pcg_frac:.3f}", g.best_group or "NA", "NA" if g.in_frac is None else f"{g.in_frac:.3f}",
                             "NA" if g.cox1_pident is None else f"{g.cox1_pident:.1f}", g.best_acc or "NA",
                             s.overlap if s.overlap else (s.period if s.concatemer else 0), s.trimmed_length or "NA",
                             "NA" if not e.ref else f"{e.ref['nt_identity']:.4f}", "NA" if not e.ref else e.ref["len_delta"],
                             "NA" if e.depth is None else e.depth, "NA" if rv is None else rv.depth_min,
                             "NA" if rv is None else len(rv.zero_gaps), "NA" if rv is None else rv.span_reads,
                             "NA" if rv is None else int(rv.clip_conflict), (rv.topology_reads or "NA") if rv is not None else "NA",
                             "NA" if rv is None else ";".join(f"{c['kind']}{c['len']}@{c['pos']}:{c['support']}/{c['cover']}"
                                                              for c in rv.indel_clusters) or "-",
                             "NA" if rv is None else ";".join(f"{b['side']}@{b['pos']}:{b['support']}/{b['cover']}" for b in rv.breakpoints) or "-",
                             "NA" if rv is None else ";".join(f"{u['pos']}:{u['depth']}" for u in rv.uncrossed) or "-",
                             "NA" if rv is None or rv.corrected_length is None else rv.corrected_length])
            for h in g.hits:
                gene_rows.append([label, e.name, h.gene or "NA", h.acc, f"{h.pident:.1f}", h.qstart, h.qend, "+" if h.strand > 0 else "-",
                                  h.stops, int(h.frameshift), ";".join(h.lineage[:6]), h.slen, int(h.rescued)])
            if s.suggest_seq and e.cls in ("mt_main", "mt_extra", "foreign"):
                write_fasta(str(out / "suggest" / f"{re.sub(r'[^A-Za-z0-9._-]', '_', label)}__{re.sub(r'[^A-Za-z0-9._-]', '_', e.name)}.trimmed.fa"),
                            [(f"{e.name} suggest_trimmed from {e.length}", s.suggest_seq)])
    atomic_write(out / "qc.json", json.dumps(doc, indent=1, default=str))
    atomic_write(out / "qc.tsv", "\t".join(TSV_COLS) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in seq_rows) +
                 "".join(f"#run\t{l}\t{r[0]['status']}\t{','.join(x.code for x in r[0]['reasons']) or '-'}\trecommended={','.join(r[0]['recommended']) or '-'}\n"
                         for l, r in runs.items()) +
                 f"#status\t{doc['status']}\tbest={st_best}\tworst={st_worst}\texit_by={exit_by}\n" +
                 "".join(f"#hint\t{h.code}\t{h.value}\n" for h in hints))
    atomic_write(out / "qc_genes.tsv", "label\tseq\tgene\tacc\tpident\tqstart\tqend\tstrand\tstops\tframeshift\tlineage\tslen\trescued\n" +
                 "".join("\t".join(str(x) for x in r) + "\n" for r in gene_rows))
    shutil.rmtree(work, ignore_errors=True)
    return doc, EXIT[doc["status"]]
