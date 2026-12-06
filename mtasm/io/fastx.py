"""Streaming FASTA/FASTQ(.gz) reading and FASTA writing (no Biopython)."""
from __future__ import annotations
import gzip
from collections import namedtuple
from pathlib import Path

Rec = namedtuple("Rec", "name desc seq qual")
_COMP = str.maketrans("ACGTUMRWSYKVHDBNacgtumrwsykvhdbn", "TGCAAKYWSRMBDHVNtgcaakywsrmbdhvn")


def _open(path):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def open_binary(path: str):
    """Binary read handle; .gz through ISA-L igzip when the isal package is installed (inflate ~3.7x faster than zlib on a
    single-stream gz, S10 measured 650 vs 175 MB/s; pigz -d is no faster), else gzip. (Was reads.sample._open_gz.)"""
    if path.endswith(".gz"):
        try:
            from isal import igzip
            return igzip.open(path, "rb")
        except ImportError:
            return gzip.open(path, "rb")
    return open(path, "rb")


def read_fastx(path):
    """Yield Rec(name, desc, seq, qual); qual is None for FASTA. Auto-detects format."""
    with _open(path) as f:
        first = f.readline()
        while first and not first.strip():
            first = f.readline()
        if not first:
            return
        if first[0] == ">":
            name, desc = _split(first[1:])
            parts = []
            for line in f:
                if line[0] == ">":
                    yield Rec(name, desc, "".join(parts), None)
                    name, desc = _split(line[1:])
                    parts = []
                else:
                    parts.append(line.strip())
            yield Rec(name, desc, "".join(parts), None)
        elif first[0] == "@":
            line = first
            while line:
                if not line.strip():
                    line = f.readline()
                    continue
                name, desc = _split(line[1:])
                seq = f.readline().strip()
                f.readline()
                qual = f.readline().strip()
                if len(qual) != len(seq):
                    raise ValueError(f"FASTQ record {name}: seq/qual length differ")
                yield Rec(name, desc, seq, qual)
                line = f.readline()
        else:
            raise ValueError(f"{path}: neither FASTA nor FASTQ")


def _split(s):
    s = s.rstrip("\n")
    parts = s.split(None, 1)
    if not parts:
        return "", ""
    return parts[0], parts[1] if len(parts) > 1 else ""


def write_fasta(path_or_handle, records, width: int = 80):
    """records: iterable of (header_without_gt, seq). Atomic when given a path."""
    def _w(fh):
        for h, s in records:
            fh.write(">" + h + "\n")
            if width and width > 0:
                for i in range(0, len(s), width):
                    fh.write(s[i:i + width] + "\n")
                if not s:
                    fh.write("\n")
            else:
                fh.write(s + "\n")
    if hasattr(path_or_handle, "write"):
        _w(path_or_handle)
        return
    import os
    p = Path(path_or_handle)
    tmp = p.with_name(p.name + ".tmp")
    with open(tmp, "w") as fh:
        _w(fh)
    os.replace(tmp, p)


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def n_stats(seq: str) -> dict:
    """Length, number of N/n, longest N run."""
    n = 0
    run = best = 0
    for ch in seq:
        if ch in "Nn":
            n += 1
            run += 1
            if run > best:
                best = run
        else:
            run = 0
    return {"length": len(seq), "n": n, "max_n_run": best}
