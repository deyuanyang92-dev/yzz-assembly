"""Candidate input: FASTA reading with the declared topology parsed from the header (DESIGN_asmqc 1.4). The declared topology only
decides which checks apply; it is never evidence."""
from __future__ import annotations
import os
import re
from dataclasses import dataclass

from ..io.fastx import read_fastx


@dataclass
class Cand:
    label: str
    name: str
    seq: str
    header: str
    declared: str          # circular | linear | unknown

    @property
    def qid(self) -> str:
        return f"{self.label}:{self.name}"


def parse_topology(header: str, path: str | None = None) -> str:
    h = header.lower()
    if re.search(r"circular\s*=\s*(yes|true)|topology\s*=\s*circular", h):
        return "circular"
    if re.search(r"circular\s*=\s*(no|false)|topology\s*=\s*linear|\blinear\b", h):
        return "linear"
    if path and os.path.basename(path).lower().startswith("final_mitogenome"):     # MitoHiFi convention
        return "circular"
    return "unknown"


def load(path: str, label: str) -> list[Cand]:
    """All records of path (sequence upper-cased). Missing / unreadable / empty file -> []."""
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return []
    out = []
    for r in read_fastx(path):
        seq = r.seq.upper()
        if not seq:
            continue
        hdr = (r.name + " " + (r.desc or "")).strip()
        out.append(Cand(label, r.name, seq, hdr, parse_topology(hdr, path)))
    return out
