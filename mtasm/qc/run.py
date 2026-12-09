"""mtasm qc orchestration (steps so far: load -> genes (1 diamond) -> struct -> classify / verdict -> write). DESIGN_asmqc 6.
Outputs in OUTDIR/qc/: qc.json, qc.tsv, qc_genes.tsv, suggest/<label>__<seq>.trimmed.fa. qc never modifies its inputs."""
from __future__ import annotations
import json
import os
import re
import shutil
import tempfile
from pathlib import Path

from ..config import Params, preset
from ..io.fastx import write_fasta
from ..stage import atomic_write
from . import geneqc, inputs, refcmp, structqc
from .params import QcParams
from .verdict import EXIT, RANK, Reason, SeqEv, judge_run, main_key, worst

QC_VERSION = "1"
TSV_COLS = ["label", "seq", "length", "declared", "class", "status", "reasons", "pcg", "pcg_frac", "best_group", "in_frac", "cox1_pident",
            "best_acc", "overlap", "trimmed_len", "ref_identity", "len_delta"]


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


def run_qc(files: list, outdir, taxon: str | None = None, gencode: int | None = None, db: str | None = None, threads: int = 4,
           ref: str | None = None, p: Params | None = None, qp: QcParams | None = None, reads=None, exit_by: str = "best") -> tuple:
    """files: [(fasta path, label)]. Returns (qc dict, exit code). Raises tools.ToolError when diamond fails.
    exit_by: 'best' (default) = top-level status / exit code of the best run (a comparison where one tool produced nothing is not
    no_output), 'worst' = of the worst run (REVIEW_asmqc12 MED-6). Both are written to qc.json (status_best / status_worst)."""
    if exit_by not in ("best", "worst"):
        raise ValueError(f"exit_by must be best or worst, not {exit_by!r}")
    p = p or preset("HIFI")
    qp = qp or QcParams()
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
    genes = geneqc.run(str(qfa), {c.qid: len(c.seq) for c in cands}, taxon_used, p, qp, work, dbp) if cands else {}
    all_hits = [h for g in genes.values() for h in g.hits]
    code, code_src = geneqc.infer_gencode(all_hits, taxon, gencode, qp)
    ref_seq = None
    if ref:
        recs = refcmp.read_fa(ref)[0]
        ref_seq = "".join(recs.values()) if recs else None
    runs, seq_rows, gene_rows = {}, [], []
    labels = list(dict.fromkeys(l for _, l in files))
    for label in labels:
        cs = [c for c in cands if c.label == label]
        evs = []
        seqs = {}
        for c in cs:
            seqs[c.name] = c.seq
            e = SeqEv(label, c.name, len(c.seq), c.declared, genes[c.qid], structqc.analyze(c.seq, p, qp))
            if ref_seq:
                with tempfile.TemporaryDirectory(prefix="qc_ref_") as t:
                    e.ref = refcmp.compare(c.seq, ref_seq, t)
            evs.append(e)
        if evs:
            with tempfile.TemporaryDirectory(prefix="qc_red_") as t:
                _redundant_flags(evs, seqs, t, p, qp)
        res = judge_run(evs, p, qp, taxon_used, reads_checked=False)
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
           "reads": {"checked": False, "note": "read evidence (R) not implemented in this version"},
           "runs": {}, "sequences": [],
           "params": {"qc": qp.__dict__, "diamond_gencode": 5, "threads": threads},
           "skipped": ["readqc (R)", "rrna (nhmmer)", "repcheck", "gfa", "fail:>=2 fatal rule"] + ([] if ref else ["ref (F, no --ref)"])}
    for label, (res, evs) in runs.items():
        doc["runs"][label] = {"status": res["status"], "reasons": [r.as_dict() for r in res["reasons"]],
                              "recommended": res["recommended"], "classes": res["classes"], "extra": res["extra"]}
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
                                     "ref": e.ref})
            rc = ",".join(r.code for r in e.reasons)
            seq_rows.append([label, e.name, e.length, e.declared, e.cls, e.status, rc or "-", f"{len(g.pcg)}/{g.n_expected}",
                             f"{g.pcg_frac:.3f}", g.best_group or "NA", "NA" if g.in_frac is None else f"{g.in_frac:.3f}",
                             "NA" if g.cox1_pident is None else f"{g.cox1_pident:.1f}", g.best_acc or "NA",
                             s.overlap if s.overlap else (s.period if s.concatemer else 0), s.trimmed_length or "NA",
                             "NA" if not e.ref else f"{e.ref['nt_identity']:.4f}", "NA" if not e.ref else e.ref["len_delta"]])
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
