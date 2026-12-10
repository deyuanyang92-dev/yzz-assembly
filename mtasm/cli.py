"""mtasm command line: reads / contigs / export / table / doctor, plus the thin tool wrappers genes and circ (Phase 2)."""
from __future__ import annotations
import argparse
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # numpy BLAS threads only burn CPU on these small matrices (S8: core stage 30 s CPU in 2 s wall)

from . import __version__, tools


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="mtasm", description="mt genome assembler / extractor")
    ap.add_argument("--version", action="version", version=f"mtasm {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("-o", "--outdir", required=True)
        p.add_argument("-t", "--threads", type=int, default=4)
        p.add_argument("--taxon", default=None)
        p.add_argument("--gencode", type=int, default=None,
                       help="genetic code. Not given: diamond / fast annotation use 5, Mitom decides itself (--clade auto); given: also passed to Mitom --genetic_code")
        p.add_argument("--platform", choices=["HIFI", "ONT"], default="HIFI")
        p.add_argument("--resume", action="store_true")
        p.add_argument("--resume-ignore-code", action="store_true",
                       help="debug: with --resume, reuse stages computed by other mtasm code; params, DB fingerprint and inputs are still checked, reused stages are marked in status.json (implies --resume)")
        p.add_argument("--keep", type=int, choices=[0, 1, 2], default=1,
                       help="work/ cleanup after a clean run: 0 = prune bulk + rec.fq, --resume recomputes; 1 (default) = prune bulk, --resume still skips done stages; 2 = keep all")
        p.add_argument("--keep-work", action="store_true", help="alias of --keep 2")
        p.add_argument("--annotate", choices=["auto", "mitom", "fast"], default="auto",
                       help="auto (default): Mitom when installed, else fast (uncurated PCG + rRNA only, INFO + status warning); mitom: required, exit 2 when missing; fast: never call Mitom")
        p.add_argument("--prefix", default=None)
        p.add_argument("--no-qc", action="store_true",
                       help="skip the qc stage after export (default: on; mtasm qc of the exported replicons with qc's own fixed-seed sample "
                            "of the input reads, OUT/qc/qc.json, status.json qc_status + evidence.qc; never changes the run's status / "
                            "exit code). With --no-qc nothing qc-related is run or written")
        p.add_argument("--max-cpu-sec", type=float, default=None)
        p.add_argument("--syncasm-threads", default="auto", help="auto (1 thread on small inputs, -t on big ones) or N; 1 = pre-S10 behaviour")
        p.add_argument("--annotate-partial", action="store_true", help="also annotate partial / linear replicons when no circle was found (default: skipped, saves CPU)")
        p.add_argument("--profile", action="store_true", help="record per-segment wall / CPU / peak RSS (status.json 'profile', profile.md); results unchanged")
        p.add_argument("--repeat-mask", choices=["auto", "off", "always"], default="auto",
                       help="lowcx syncmer masking (DESIGN_repeat_span): auto (default) reruns the sDBG masked only when no ring closed and keeps it only when better; off = pre-repeat-span behaviour (also no ITR span count)")
        p.add_argument("--foreign-extra", dest="foreign_extra", action="store_true", default=True,
                       help="R1-B (default on): a non-main replicon that is nucleotide-unrelated to the complete ring, has same-named PCGs <70%% aa identical and differs in GC / depth / taxon is written to extras/foreign_mt.fasta (reason foreign_mt) and does not count in status; --no-foreign-extra = old behaviour")
        p.add_argument("--no-foreign-extra", dest="foreign_extra", action="store_false", help=argparse.SUPPRESS)
        p.add_argument("--no-repfill", action="store_true", help="do not replace a masked ring's repeat with the median spanning read")
        p.add_argument("--no-itr-span-check", action="store_true",
                       help="do not count reads across the inverted terminal repeat of a linear replicon (diagnosis only; off with --repeat-mask off)")
        p.add_argument("--linear-solver", choices=["on", "off"], default="on",
                       help="on (default): a linear mt with inverted terminal repeats is solved as an open path (sdbg/linear.py); off = old behaviour")
        p.add_argument("--sample-workers", type=int, default=-1, help="python sampler workers: -1 auto, 0 = old serial path")
        p.add_argument("--sample-backend", choices=["c", "python"], default="c",
                       help="c (S11 default: decompressor | C filter, same reads as python) or python (S10 path)")
        p.add_argument("--sample-decomp", choices=["auto", "rapidgzip", "isal", "pigz", "gzip"], default="auto",
                       help="gzip decompressor for --sample-backend c")

    r = sub.add_parser("reads", help="function A: reads -> mt circles / mtgenes")
    r.add_argument("-i", "--input", nargs="+", required=True)
    r.add_argument("--seed", choices=["syncasm", "protein"], default="syncasm")
    r.add_argument("--syncasm-fallback-gb", type=float, default=None, help="fallback syncasm (after a foreign_only / not_found subset verdict) sees at most this many Gb (default 1.5; 0 = no cap, whole sample)")
    r.add_argument("--seed-foreign-retry", dest="seed_foreign_retry", action="store_true", default=False,
                   help="when every strong seed is foreign (taxon vote), on the final sampling round still try weak seeds in the KC/l band that are not foreign-like before foreign_only (default OFF, PLAN 10.2 a; opt-in)")
    r.add_argument("--seed-retry-min-kc", type=float, default=None, help="--seed-foreign-retry: minimum unitig KC/l (default 2.5 = syncasm -c + 0.5; 0 = every weak unitig)")
    r.add_argument("--no-seed-foreign-retry", dest="seed_foreign_retry", action="store_false", help=argparse.SUPPRESS)
    r.add_argument("--syncasm-gb", type=float, default=None, help="syncasm seed sees a fixed-seed hash subset of at most this many Gb (default 1; 0 = whole sample). foreign_only / 0 seeds fall back to the whole sample")
    r.add_argument("--assembler", choices=["sdbg", "flye"], default="sdbg")
    r.add_argument("--sdbg-ec", choices=["hifiasm", "off"], default="hifiasm",
                   help="self-correct recruited reads for sDBG assembly only (default: hifiasm; failures fall back to raw reads)")
    r.add_argument("--ec-min-reads", type=int, default=3)
    r.add_argument("--arb-sources", default="sdbg,seed,flye",
                   help="comma-separated arbitration sources (sdbg,seed,flye)")
    r.add_argument("--sample-gb", type=float, default=None,
                   help="target input size in Gb for fixed-seed random sampling (default: Params.max_input_bases = 1 Gb)")
    r.add_argument("--no-escalate", action="store_true",
                   help="do not auto-resample at a larger size when the recruited mt depth is too low (pre-P1 behaviour; = --escalate-depth 0)")
    r.add_argument("--escalate-depth", type=float, default=None,
                   help="auto-escalation: resample at 4x the size (up to 2 times, cap 8 Gb) when the recruited mt depth is below this (default 25; 0 = off)")
    common(r)

    c = sub.add_parser("contigs", help="function B: contigs FASTA/GFA -> mt contigs")
    c.add_argument("-i", "--input", required=True)
    c.add_argument("--reads", nargs="*", default=None)
    common(c)

    e = sub.add_parser("export", help="re-export outputs from a finished run (e.g. with another annotation engine)")
    e.add_argument("rundir")
    e.add_argument("--annotate", choices=["auto", "mitom", "fast"], default=None)
    e.add_argument("--prefix", default=None)
    e.add_argument("--taxon", default=None)
    e.add_argument("--gencode", type=int, default=None)
    e.add_argument("-t", "--threads", type=int, default=None)

    t = sub.add_parser("table", help="one TSV row per run directory, read from status.json")
    t.add_argument("rundirs", nargs="+", metavar="RUN_DIR")
    t.add_argument("--fields", default=None, help="comma-separated fields (a.b = nested key; lengths / depths = per replicon); default set if omitted")
    t.add_argument("--header", action="store_true", help="print a header line")
    t.add_argument("--strict", action="store_true", help="exit 2 when a run directory has no readable status.json")

    g = sub.add_parser("genes", help="locate mt PCGs (diamond) and rRNAs (nhmmer) on any FASTA; TSV out",
                       description="Thin wrapper of mtasm.genes.locate_genes. Output TSV columns: seq gene start end strand score qcov "
                                   "source nfrag. start/end are 1-based, inclusive (internal GeneHit coordinates are 0-based half-open: "
                                   "start = GeneHit.start + 1, end = GeneHit.end). strand + / -. score: diamond bitscore (PCG) or summed "
                                   "nhmmer score (rRNA); qcov: subject coverage (PCG) or HMM column cover (rRNA). Needs the diamond DB "
                                   "ann.dmnd in $MTASM_DB (or Params.db_dir) and rRNA HMMs in $MTASM_RRNA_HMM (missing HMMs: PCGs only, warning).")
    g.add_argument("-i", "--input", required=True, help="FASTA (or FASTQ, .gz ok)")
    g.add_argument("-o", "--out", default=None, help="TSV path (default: stdout)")
    g.add_argument("--taxon", default=None, help="phylum for the rRNA HMM set (default Params.rrna_default_phylum)")
    g.add_argument("--gencode", type=int, default=5)
    g.add_argument("-t", "--threads", type=int, default=4)
    g.add_argument("--workdir", default=None, help="keep diamond / nhmmer files here (default: a temporary directory, removed)")
    g.add_argument("--platform", choices=["HIFI", "ONT"], default="HIFI")

    ci = sub.add_parser("circ", help="per-sequence circularity (terminal overlap / tandem), trimmed FASTA + report",
                        description="Thin wrapper of mtasm.core.circ: circularize() (tandem multimer -> one monomer, terminal direct "
                                    "overlap -> sequence without it) and circ_evidence() (with --reads: minimap2 junction-spanning reads, "
                                    "as in the assembly pipeline). status: circular (evidence 'yes'), unresolved (an overlap / hint whose "
                                    "reads do not confirm it, evidence 'unverified' / 'hint'), linear (evidence 'no'). Only circular "
                                    "sequences are written trimmed; the others are written unchanged.")
    ci.add_argument("-i", "--input", required=True, help="FASTA (or FASTQ, .gz ok)")
    ci.add_argument("-o", "--out", default=None, help="output FASTA (circular ones trimmed)")
    ci.add_argument("--reads", nargs="*", default=None, help="reads FASTA/FASTQ for junction evidence (minimap2)")
    ci.add_argument("--report", default=None, help="report TSV (default: stdout)")
    ci.add_argument("-t", "--threads", type=int, default=4)
    ci.add_argument("--platform", choices=["HIFI", "ONT"], default="HIFI")
    ci.add_argument("--workdir", default=None, help="directory for minimap2 temporaries (default: system temp)")

    q = sub.add_parser("qc", help="independent QC of candidate mt sequences from any tool (genes / taxon / structure / reads)",
                       description="DESIGN_asmqc. T (one diamond vs metasm.dmnd: genes, taxon vote, nearest accession), S (terminal overlap, "
                                   "concatemer / dimer, ITR), R (--reads: depth-driven fixed-seed sample 0.25 -> 2 Gb, minimap2; coverage gaps, junction / "
                                   "linear ends, indel clusters, breakpoints, consensus frameshifts), F (--ref, warnings only), verdict + run aggregation. "
                                   "Without --reads a clean result is 'unverified' (exit 2, read_qc_unchecked). Output OUTDIR/qc/{qc.json,qc.tsv,qc_genes.tsv,suggest/}. Exit: 0 pass, 2 unverified, 3 suspect_*, 4 fail / no_output, "
                                   "taken from the best run (--exit-by best, default) or the worst (--exit-by worst); qc.json has both (status_best / status_worst). "
                                   "Without --taxon no foreign check is possible (status capped, warning taxon_unchecked). A --taxon with fewer than 5 library "
                                   "accessions is climbed to its first ancestor that has 5 (qc.json taxon.used / normalised_from). Library problems: mtasm dbcheck.")
    q.add_argument("--fasta", action="append", required=True, help="candidate FASTA (repeatable; pair each with --label)")
    q.add_argument("--label", action="append", default=None, help="label of the preceding --fasta (default: file stem; labels must match the --fasta count)")
    q.add_argument("--reads", nargs="*", default=None, help="HiFi reads (FASTA/FASTQ[.gz], several allowed) for the R evidence")
    q.add_argument("--qc-max-bases", type=float, default=None, help="read sample cap in Gb (default 2; start 0.25, x4 until main depth >= 20)")
    q.add_argument("--resume", action="store_true", help="reuse sub-stages in OUTDIR/qc/stages (genes / struct / ref / sample / map)")
    q.add_argument("--resume-ignore-code", action="store_true", help="debug: with --resume, also reuse stages computed by other qc code (implies --resume)")
    q.add_argument("--ref", default=None, help="reference FASTA (F evidence, warnings only)")
    q.add_argument("--taxon", default=None, help="host taxon (a lineage token, e.g. Annelida); needed for the foreign check")
    q.add_argument("--gencode", type=int, default=None)
    q.add_argument("--db", default=None, help="directory with metasm.dmnd (+ metasm.faa); default $MTASM_DB / Params.db_dir")
    q.add_argument("-o", "--outdir", required=True)
    q.add_argument("-t", "--threads", type=int, default=4)
    q.add_argument("--exit-by", choices=["best", "worst"], default="best",
                   help="top-level status / exit code from the best run (default; one empty tool does not make the comparison no_output) or the worst")

    dc = sub.add_parser("dbcheck", help="library health check: protein records that look fused (part explained only by another gene)",
                        description="Each record of FASTA (acc|gene|gencode|lineage headers) is searched with diamond blastp against one sub-library per "
                                    "gene. Flagged: >= --min-extra-aa residues and >= --min-extra-frac of the record covered only by other-gene hits "
                                    "(e.g. NC_062036.1|cox1 = cox1+cox2). Writes a TSV; with --write-clean also a FASTA without the flagged records "
                                    "(rebuild the .dmnd yourself: diamond makedb --in CLEAN.faa -d NAME). Never edits the input.")
    dc.add_argument("faa")
    dc.add_argument("-o", "--out", required=True, help="report TSV")
    dc.add_argument("--write-clean", default=None, help="write FASTA without the flagged records here")
    dc.add_argument("--workdir", default=None)
    dc.add_argument("--min-extra-aa", type=int, default=50)
    dc.add_argument("--min-extra-frac", type=float, default=0.15)
    dc.add_argument("-t", "--threads", type=int, default=4)

    d = sub.add_parser("doctor", help="list external programs and versions")
    d.add_argument("--json", action="store_true")
    return ap


def cmd_doctor(args) -> int:
    info = tools.doctor()
    missing = [n for n, v in info.items() if v["required"] and not v["path"]]
    if args.json:
        print(json.dumps(info, indent=1))
    else:
        for n, v in info.items():
            tag = "" if v["required"] else " (optional)"
            print(f"{n:10s} {v['version'] or 'MISSING':12s} {v['path'] or ''}{tag}")
    return 1 if missing else 0


def _err(msg: str) -> int:
    print(f"mtasm: error: {msg}", file=sys.stderr)
    return 2


def _out(path):
    return open(path, "w") if path else sys.stdout


GENES_COLS = ("seq", "gene", "start", "end", "strand", "score", "qcov", "source", "nfrag")


def cmd_genes(args) -> int:
    """mtasm genes: locate_genes on any FASTA -> TSV (1-based inclusive). rc 2 on missing input / DB / tool."""
    import shutil
    import tempfile
    from pathlib import Path
    from . import genes
    from .config import preset
    if not os.path.isfile(args.input):
        return _err(f"input not found: {args.input}")
    p = preset(args.platform)
    p.threads, p.taxon, p.gencode = args.threads, args.taxon, args.gencode
    db = genes.db_dir(p) / "ann.dmnd"
    if not db.is_file():
        return _err(f"diamond DB not found: {db} (set MTASM_DB to the directory holding ann.dmnd)")
    if tools.find("diamond") is None:
        return _err("diamond not found (conda env hifi_mt has it; or put it on PATH)")
    rdir = genes.rrna_dir(p)
    if not (rdir.is_dir() and any(rdir.glob("*.hmm"))):
        print(f"mtasm genes: warning: no rRNA HMMs in {rdir} (set MTASM_RRNA_HMM); PCGs only", file=sys.stderr)
    wd = Path(args.workdir) if args.workdir else Path(tempfile.mkdtemp(prefix="mtasm_genes_"))
    try:
        hits = genes.locate_genes(args.input, p, wd)
    except tools.ToolError as e:
        return _err(str(e))
    finally:
        if not args.workdir:
            shutil.rmtree(wd, ignore_errors=True)
    hits = sorted(hits, key=lambda h: (h.node, h.start, h.end, h.gene))
    fh = _out(args.out)
    try:
        fh.write("\t".join(GENES_COLS) + "\n")
        for h in hits:
            fh.write("\t".join(str(x) for x in (h.node, h.gene, h.start + 1, h.end, "+" if h.strand >= 0 else "-",
                                                 f"{h.score:g}", f"{h.qcov:.4f}", h.source, h.nfrag)) + "\n")
    finally:
        if fh is not sys.stdout:
            fh.close()
    return 0


CIRC_COLS = ("seq", "length", "out_length", "status", "evidence", "method", "overlap", "identity", "period", "copies",
             "span_reads", "clipped", "conflict")
_CIRC_STATUS = {"yes": "circular", "unverified": "unresolved", "hint": "unresolved", "no": "linear"}


def cmd_circ(args) -> int:
    """mtasm circ: per sequence circ.circularize + circ.circ_evidence (as core.paths.replicons does) -> report TSV + FASTA."""
    from .config import preset
    from .core import circ
    from .io.fastx import read_fastx, write_fasta
    if not os.path.isfile(args.input):
        return _err(f"input not found: {args.input}")
    for r in args.reads or []:
        if not os.path.isfile(r):
            return _err(f"reads not found: {r}")
    p = preset(args.platform)
    p.threads = args.threads
    try:
        recs = [(r.name, r.seq) for r in read_fastx(args.input)]
    except (ValueError, OSError) as e:
        return _err(f"cannot read {args.input}: {e}")
    cuts = {}
    for name, seq in recs:
        cuts[name] = circ.circularize(seq, p)            # (cut_seq, method 'tandem' | 'overlap' | '', SelfOv | Tandem | None)
    pafs, refs = None, {}
    if args.reads:
        recs_r = [r for f in args.reads for r in read_fastx(f)]       # Rec list: map_reads / _reads_list accept it as is
        pad = circ.pad_for(circ._reads_list(recs_r), p)
        refs = {n: circ.ext_seq(c[0], pad) for n, c in cuts.items() if c[1]}
        if refs:
            try:
                pafs = circ.map_reads(refs, recs_r, p, workdir=args.workdir)
            except tools.ToolError as e:
                return _err(str(e))
    rows, out = [], []
    for name, seq in recs:
        cut, method, obj = cuts[name]
        if method:
            ev = circ.circ_evidence(cut, pafs[name] if pafs is not None else None, p, e1=method,
                                    ext_len=len(refs[name]) if name in refs else None)
        else:
            ev = circ.circ_evidence(seq, None, p)       # linear: no junction to test (core.paths.replicons does the same)
        status = _CIRC_STATUS.get(ev.circular, "unresolved")
        ov = len(seq) - len(cut) if method else ev.overlap
        ident = obj.identity if obj is not None else ev.identity
        period = obj.period if method == "tandem" else ev.period
        copies = obj.copies if obj is not None else ev.copies
        oseq = cut if status == "circular" else seq
        out.append((name, oseq))
        rows.append((name, len(seq), len(oseq), status, ev.circular, method or "-", ov, f"{ident:.4f}", period, f"{copies:.2f}",
                     "NA" if ev.span_reads is None else ev.span_reads, ev.clipped, int(ev.conflict)))
    if args.out:
        write_fasta(args.out, out)
    fh = _out(args.report)
    try:
        fh.write("\t".join(CIRC_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    finally:
        if fh is not sys.stdout:
            fh.close()
    return 0


def cmd_qc(args) -> int:
    from pathlib import Path
    from .config import preset
    from .core import genes
    from .qc import run as qcrun
    labels = args.label or []
    if labels and len(labels) != len(args.fasta):
        return _err("--label must be given once per --fasta")
    labels = labels or [Path(f).stem for f in args.fasta]
    if len(set(labels)) != len(labels):
        return _err("labels must be unique")
    for f in args.fasta:
        if not os.path.isfile(f):
            print(f"mtasm qc: warning: not found: {f} (reported as no_output)", file=sys.stderr)
    if args.ref and not os.path.isfile(args.ref):
        return _err(f"reference not found: {args.ref}")
    for f in args.reads or []:
        if not os.path.isfile(f):
            return _err(f"reads not found: {f}")
    if args.reads and tools.find("minimap2") is None:
        return _err("minimap2 not found (needed for --reads)")
    from .qc.params import QcParams
    qp = QcParams()
    if args.qc_max_bases is not None:
        qp.qc_max_bases = int(args.qc_max_bases * 1e9)
        qp.qc_start_bases = min(qp.qc_start_bases, qp.qc_max_bases)
    p = preset("HIFI")
    db = Path(args.db) if args.db else genes.db_dir(p)
    if not (db / "metasm.dmnd").is_file():
        return _err(f"diamond DB not found: {db / 'metasm.dmnd'} (--db or MTASM_DB)")
    if tools.find("diamond") is None:
        return _err("diamond not found")
    try:
        doc, rc = qcrun.run_qc(list(zip(args.fasta, labels)), args.outdir, taxon=args.taxon, gencode=args.gencode, db=str(db),
                               threads=args.threads, ref=args.ref, p=p, qp=qp, reads=args.reads, exit_by=args.exit_by,
                               resume=args.resume or args.resume_ignore_code, ignore_code=args.resume_ignore_code)
    except tools.ToolError as e:
        return _err(str(e))
    for label, r in doc["runs"].items():
        print(f"{label}\t{r['status']}\t{','.join(x['code'] for x in r['reasons']) or '-'}\trecommended={','.join(r['recommended']) or '-'}")
    print(f"#status\t{doc['status']}\tbest={doc['status_best']}\tworst={doc['status_worst']}\texit_by={doc['exit_by']}")
    for h in doc["hints"]:
        print(f"#hint\t{h['code']}\t{h['value']}")
    if doc["taxon"]["normalised_from"]:
        print(f"mtasm qc: --taxon {doc['taxon']['normalised_from']} has < {doc['taxon']['min_acc']} library accessions; voted with {doc['taxon']['used']}",
              file=sys.stderr)
    return rc


def cmd_dbcheck(args) -> int:
    from .qc import dbcheck
    if not os.path.isfile(args.faa):
        return _err(f"not found: {args.faa}")
    if tools.find("diamond") is None:
        return _err("diamond not found")
    try:
        fl = dbcheck.check_faa(args.faa, args.workdir, args.threads, min_extra_aa=args.min_extra_aa, min_extra_frac=args.min_extra_frac)
    except tools.ToolError as e:
        return _err(str(e))
    dbcheck.write_report(fl, args.out)
    for d in fl:
        print(f"{d['record']}\textra={d['extra_aa']}aa ({d['extra_frac']})\tother={d['other_genes']}")
    if args.write_clean:
        n = dbcheck.write_clean(args.faa, args.write_clean, {d["record"] for d in fl})
        print(f"mtasm dbcheck: {n} record(s) removed -> {args.write_clean}", file=sys.stderr)
    print(f"mtasm dbcheck: {len(fl)} suspect record(s); report {args.out}", file=sys.stderr)
    return 1 if fl else 0


def _post_qc(args, p, reads: list) -> None:
    """qc stage after a reads / contigs run (DESIGN_asmqc 6.3; --no-qc: nothing is run or written). qc samples the user's own read
    files (export/qchook.py); it never changes the run's exit code."""
    if args.no_qc:
        return
    from .export import qchook
    qchook.after_run(args.outdir, p, reads=reads, resume=args.resume or args.resume_ignore_code, ignore_code=args.resume_ignore_code)


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if getattr(args, "resume_ignore_code", False) and not args.resume:
        print("mtasm: --resume-ignore-code implies --resume", file=sys.stderr)
        args.resume = True
    if args.cmd == "doctor":
        return cmd_doctor(args)
    if args.cmd == "genes":
        return cmd_genes(args)
    if args.cmd == "circ":
        return cmd_circ(args)
    if args.cmd == "qc":
        return cmd_qc(args)
    if args.cmd == "dbcheck":
        return cmd_dbcheck(args)
    if args.cmd == "table":
        from .table import table
        return table(args.rundirs, args.fields.split(",") if args.fields else None, args.header, args.strict)
    if args.cmd == "reads":
        from . import pipeline
        from .config import preset
        p = preset(args.platform)
        p.threads, p.taxon, p.max_cpu_sec = args.threads, args.taxon, args.max_cpu_sec
        if args.gencode is not None:
            p.gencode = p.gencode_user = args.gencode
        p.syncasm_threads = 0 if args.syncasm_threads == "auto" else int(args.syncasm_threads)
        p.sample_workers = args.sample_workers
        p.annotate_partial = args.annotate_partial
        p.repeat_mask, p.repfill = args.repeat_mask, not args.no_repfill
        p.linear_solver = args.linear_solver == "on"
        p.itr_span_check = not args.no_itr_span_check and args.repeat_mask != "off"
        p.foreign_extra = args.foreign_extra
        p.seed_foreign_retry = args.seed_foreign_retry
        p.sdbg_ec, p.ec_min_reads, p.arb_sources = args.sdbg_ec, args.ec_min_reads, args.arb_sources
        if args.seed_retry_min_kc is not None:
            p.seed_retry_min_kc_per_bp = args.seed_retry_min_kc
        if args.syncasm_fallback_gb is not None:
            p.syncasm_fallback_gb = args.syncasm_fallback_gb
        if args.syncasm_gb is not None:
            p.syncasm_max_bases = int(args.syncasm_gb * 1e9)
        p.sample_backend, p.sample_decomp = args.sample_backend, args.sample_decomp
        if args.sample_gb is not None:
            p.max_input_bases = int(args.sample_gb * 1e9)
        if args.escalate_depth is not None:
            p.escalate_depth = args.escalate_depth
        if args.no_escalate:
            p.escalate_depth = 0.0
        rc = pipeline.run_reads(args.input, args.outdir, p, resume=args.resume, keep_work=args.keep_work, keep=args.keep,
                                prefix=args.prefix, assembler=args.assembler, seed_mode=args.seed, annotate=args.annotate,
                                profile=args.profile, resume_ignore_code=args.resume_ignore_code)
        _post_qc(args, p, list(args.input))
        return rc
    if args.cmd == "export":
        from . import pipeline
        return pipeline.run_export(args.rundir, args.annotate, args.prefix, args.taxon, args.gencode, args.threads)
    if args.cmd == "contigs":
        from . import pipeline
        from .config import preset
        p = preset(args.platform)
        p.threads, p.taxon, p.max_cpu_sec = args.threads, args.taxon, args.max_cpu_sec
        if args.gencode is not None:
            p.gencode = p.gencode_user = args.gencode
        p.annotate_partial = args.annotate_partial
        p.foreign_extra = args.foreign_extra
        rc = pipeline.run_contigs(args.input, args.outdir, p, reads=(args.reads or None), resume=args.resume,
                                  keep_work=args.keep_work, keep=args.keep, prefix=args.prefix, annotate=args.annotate,
                                  profile=args.profile, resume_ignore_code=args.resume_ignore_code)
        _post_qc(args, p, list(args.reads or []))
        return rc
    print(f"mtasm {args.cmd}: not implemented yet", file=sys.stderr)
    return 3
