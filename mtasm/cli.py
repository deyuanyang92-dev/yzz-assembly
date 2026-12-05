"""mtasm command line (S0: argument parsing + doctor only)."""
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
        p.add_argument("--gencode", type=int, default=5)
        p.add_argument("--platform", choices=["HIFI", "ONT"], default="HIFI")
        p.add_argument("--resume", action="store_true")
        p.add_argument("--keep", type=int, choices=[0, 1, 2], default=1,
                       help="work/ cleanup after a clean run: 0 = prune bulk + rec.fq, --resume recomputes; 1 (default) = prune bulk, --resume still skips done stages; 2 = keep all")
        p.add_argument("--keep-work", action="store_true", help="alias of --keep 2")
        p.add_argument("--annotate", choices=["mitom", "fast"], default="mitom")
        p.add_argument("--prefix", default=None)
        p.add_argument("--max-cpu-sec", type=float, default=None)
        p.add_argument("--syncasm-threads", default="auto", help="auto (1 thread on small inputs, -t on big ones) or N; 1 = pre-S10 behaviour")
        p.add_argument("--annotate-partial", action="store_true", help="also annotate partial / linear replicons when no circle was found (default: skipped, saves CPU)")
        p.add_argument("--profile", action="store_true", help="record per-segment wall / CPU / peak RSS (status.json 'profile', profile.md); results unchanged")
        p.add_argument("--sample-workers", type=int, default=-1, help="python sampler workers: -1 auto, 0 = old serial path")
        p.add_argument("--sample-backend", choices=["c", "python"], default="c",
                       help="c (S11 default: decompressor | C filter, same reads as python) or python (S10 path)")
        p.add_argument("--sample-decomp", choices=["auto", "rapidgzip", "isal", "pigz", "gzip"], default="auto",
                       help="gzip decompressor for --sample-backend c")

    r = sub.add_parser("reads", help="function A: reads -> mt circles / mtgenes")
    r.add_argument("-i", "--input", nargs="+", required=True)
    r.add_argument("--seed", choices=["syncasm", "protein"], default="syncasm")
    r.add_argument("--syncasm-gb", type=float, default=None, help="syncasm seed sees a fixed-seed hash subset of at most this many Gb (default 1; 0 = whole sample). foreign_only / 0 seeds fall back to the whole sample")
    r.add_argument("--assembler", choices=["sdbg", "flye"], default="sdbg")
    r.add_argument("--sample-gb", type=float, default=None,
                   help="target input size in Gb for fixed-seed random sampling (default: Params.max_input_bases = 1 Gb)")
    common(r)

    c = sub.add_parser("contigs", help="function B: contigs FASTA/GFA -> mt contigs")
    c.add_argument("-i", "--input", required=True)
    c.add_argument("--reads", nargs="*", default=None)
    common(c)

    e = sub.add_parser("export", help="re-export outputs from a finished run (e.g. with another annotation engine)")
    e.add_argument("rundir")
    e.add_argument("--annotate", choices=["mitom", "fast"], default=None)
    e.add_argument("--prefix", default=None)
    e.add_argument("--taxon", default=None)
    e.add_argument("--gencode", type=int, default=None)
    e.add_argument("-t", "--threads", type=int, default=None)

    t = sub.add_parser("table", help="one TSV row per run directory, read from status.json")
    t.add_argument("rundirs", nargs="+", metavar="RUN_DIR")
    t.add_argument("--fields", default=None, help="comma-separated fields (a.b = nested key; lengths / depths = per replicon); default set if omitted")
    t.add_argument("--header", action="store_true", help="print a header line")
    t.add_argument("--strict", action="store_true", help="exit 2 when a run directory has no readable status.json")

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


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if args.cmd == "doctor":
        return cmd_doctor(args)
    if args.cmd == "table":
        from .table import table
        return table(args.rundirs, args.fields.split(",") if args.fields else None, args.header, args.strict)
    if args.cmd == "reads":
        from . import pipeline
        from .config import preset
        p = preset(args.platform)
        p.threads, p.taxon, p.gencode, p.max_cpu_sec = args.threads, args.taxon, args.gencode, args.max_cpu_sec
        p.syncasm_threads = 0 if args.syncasm_threads == "auto" else int(args.syncasm_threads)
        p.sample_workers = args.sample_workers
        p.annotate_partial = args.annotate_partial
        if args.syncasm_gb is not None:
            p.syncasm_max_bases = int(args.syncasm_gb * 1e9)
        p.sample_backend, p.sample_decomp = args.sample_backend, args.sample_decomp
        if args.sample_gb is not None:
            p.max_input_bases = int(args.sample_gb * 1e9)
        return pipeline.run_reads(args.input, args.outdir, p, resume=args.resume, keep_work=args.keep_work, keep=args.keep,
                                  prefix=args.prefix, assembler=args.assembler, seed_mode=args.seed, annotate=args.annotate,
                                  profile=args.profile)
    if args.cmd == "export":
        from . import pipeline
        return pipeline.run_export(args.rundir, args.annotate, args.prefix, args.taxon, args.gencode, args.threads)
    if args.cmd == "contigs":
        from . import pipeline
        from .config import preset
        p = preset(args.platform)
        p.threads, p.taxon, p.gencode, p.max_cpu_sec = args.threads, args.taxon, args.gencode, args.max_cpu_sec
        p.annotate_partial = args.annotate_partial
        return pipeline.run_contigs(args.input, args.outdir, p, reads=(args.reads or None), resume=args.resume,
                                    keep_work=args.keep_work, keep=args.keep, prefix=args.prefix, annotate=args.annotate,
                                    profile=args.profile)
    print(f"mtasm {args.cmd}: not implemented yet", file=sys.stderr)
    return 3
