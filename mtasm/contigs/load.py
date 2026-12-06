"""Function B input (DESIGN_GFA_AND_GRAPH.md §3.1, §3.6, §3.8 G5/G6): GFA or FASTA -> AsmGraph / contigs; Flye assembly_info
circular hints; numt_flag for long gene-bearing FASTA contigs."""
from __future__ import annotations
import gzip
from pathlib import Path
from mtasm.config import Params
from mtasm.io.fastx import read_fastx
from mtasm.io.gfa import parse_gfa


class InputError(ValueError):
    """Unusable function B input (exit 2): unreadable / empty, or a GFA whose segments carry no sequence (G6)."""


def _open(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def is_gfa(path) -> bool:
    """Suffix .gfa / .gfa.gz, or the first non-empty line starts with 'H' or 'S' followed by a TAB."""
    n = str(path).lower()
    if n.endswith(".gfa") or n.endswith(".gfa.gz"):
        return True
    with _open(path) as f:
        for line in f:
            if line.strip():
                return line[:2] in ("H\t", "S\t")
    return False


def read_flye_info(path) -> list:
    """flye assembly_info.txt -> [{name, length, circular, graph_path: [(edge, '+'|'-') or None for '*' gaps]}]."""
    out = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            x = line.rstrip("\n").split("\t")
            if len(x) < 8:
                continue
            gp = []
            for t in x[7].split(","):
                t = t.strip()
                if not t or t == "*" or t == "??":
                    gp.append(None)
                else:
                    gp.append((f"edge_{t.lstrip('-')}", "-" if t.startswith("-") else "+"))
            out.append({"name": x[0], "length": int(x[1]) if x[1].isdigit() else 0, "circular": x[3].strip().upper() == "Y",
                        "graph_path": gp})
    return out


def flye_circular_edges(info) -> dict:
    """§3.1: circ.=Y rows whose graph_path is exactly one edge -> {edge_N: True}; multi-edge circular paths (no '*' gap) go under
    '__paths__' as [[(edge, '+'|'-'), ...]] (candidates_from_graph form 3, still checked against L edges). info: path or
    read_flye_info() rows."""
    rows = read_flye_info(info) if isinstance(info, (str, Path)) else info
    out: dict = {}
    paths = []
    for r in rows:
        if not r["circular"] or not r["graph_path"] or any(s is None for s in r["graph_path"]):
            continue
        if len(r["graph_path"]) == 1:
            out[r["graph_path"][0][0]] = True
        else:
            paths.append(list(r["graph_path"]))
    if paths:
        out["__paths__"] = paths
    return out


def load_input(path, workdir=None) -> tuple:
    """(AsmGraph, {}) for a GFA, (None, {name: seq}) for FASTA/FASTQ. A Flye assembly_info.txt next to the GFA adds circ_flag
    (single-edge circular contigs) and g.circ_paths (multi-edge). .gz inputs are read through a decompressed copy in workdir.
    Raises InputError for an unusable input (G6: S lines with '*' and no sequence)."""
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        raise InputError(f"input missing or empty: {path}")
    if is_gfa(path):
        src = path
        if str(path).endswith(".gz"):
            wd = Path(workdir or path.parent)
            wd.mkdir(parents=True, exist_ok=True)
            src = wd / path.name[:-3]
            with gzip.open(path, "rt") as fi, open(src, "w") as fo:
                for line in fi:
                    fo.write(line)
        circ: dict = {}
        info = path.parent / "assembly_info.txt"
        if info.exists():
            circ = flye_circular_edges(info)
        side = None            # sidecar FASTA is looked up next to the ORIGINAL file, not the decompressed copy in workdir
        if str(path).endswith(".gz"):
            from mtasm.io.gfa import sidecar_candidates
            side = next((c for c in sidecar_candidates(path.with_name(path.name[:-3])) if c.is_file()), None)
        try:
            g = parse_gfa(src, fasta=side, circular={k: v for k, v in circ.items() if k != "__paths__"})
        except ValueError as e:
            if "no sequence" in str(e):
                raise InputError(f"GFA without sequences ({e}); give a GFA with S-line sequences") from e
            raise InputError(str(e)) from e
        g.circ_paths = circ.get("__paths__", [])
        if not g.nodes:
            raise InputError(f"GFA has no segments: {path}")
        return g, {}
    seqs = {}
    try:
        for r in read_fastx(str(path)):
            seqs[r.name.split()[0]] = r.seq.upper()
    except Exception as e:
        raise InputError(f"cannot read {path} as GFA or FASTA/FASTQ: {e}") from e
    if not seqs:
        raise InputError(f"no sequences in {path}")
    return None, seqs


def _covered(hits) -> int:
    iv = sorted((min(h.start, h.end), max(h.start, h.end)) for h in hits)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if cs is None or s > ce:
            if cs is not None:
                tot += ce - cs
            cs, ce = s, e
        else:
            ce = max(ce, e)
    if cs is not None:
        tot += ce - cs
    return tot


def numt_flag(seq_len: int, genes: list, p: Params) -> bool:
    """DESIGN v1 §5.4: len > p.max_mt_len and gene-covered fraction < p.numt_gene_frac and both flanks >= p.numt_flank."""
    if seq_len <= p.max_mt_len or not genes:
        return False
    lo = min(min(h.start, h.end) for h in genes)
    hi = max(max(h.start, h.end) for h in genes)
    return _covered(genes) / seq_len < p.numt_gene_frac and lo >= p.numt_flank and seq_len - hi >= p.numt_flank
