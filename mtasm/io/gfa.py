"""GFA1 parser -> AsmGraph. Handles S/L lines (P lines ignored; W lines not produced by our tools).

Depth tag priority: dp > DP > rd > SC (per-base) > KC/LN > RC/LN; none -> 1.0 with depth_src='none'.
rd:i:0 (hifiasm p_ctg) is 'no depth': falls through to KC/RC, else 1.0 with depth_src='rd0' (treat like none).
Self-loop L line => circ_flag. hifiasm 'c' name suffix and flye assembly_info circular=Y also set it.
S with '*' sequence needs a fasta dict (name -> seq), else ValueError (LN tag only gives length).
"""
from __future__ import annotations
import re

from ..core.model import AsmGraph, Edge, Node

_CIG = re.compile(r"(\d+)([MIDNSHP=X])")
_HIFIASM_C = re.compile(r"^([pahu]tg|ctg)\d+c$")   # utg/ptg/atg/htg + old ctg; trailing c = circular


def cigar_overlap(cig: str) -> int:
    if cig in ("*", "0M", ""):
        return 0
    return sum(int(n) for n, op in _CIG.findall(cig) if op in "M=X")


def _tags(fields):
    t = {}
    for f in fields:
        p = f.split(":", 2)
        if len(p) == 3:
            t[p[0]] = (p[1], p[2])
    return t


def _num(t, key):
    if key not in t:
        return None
    typ, v = t[key]
    try:
        return float(v)
    except ValueError:
        return None


def _depth(tags, length):
    rd0 = False
    for k in ("dp", "DP", "rd", "SC"):
        v = _num(tags, k)
        if v is not None:
            if k == "rd" and v == 0:
                rd0 = True
                continue
            return v, k
    if length > 0:
        for k in ("KC", "RC"):
            v = _num(tags, k)
            if v is not None:
                return v / length, k
    return 1.0, ("rd0" if rd0 else "none")


def read_assembly_info(path) -> dict:
    """flye assembly_info.txt -> {seq_name: circular(bool)} (column 4 'Y'/'N')."""
    out = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            x = line.split("\t")
            if len(x) >= 4:
                out[x[0]] = x[3].strip().upper() == "Y"
    return out


def parse_gfa(path, fasta: dict | None = None, circular: dict | None = None) -> AsmGraph:
    g = AsmGraph(source="gfa", has_reads=False)
    selfloops = set()
    with open(path) as f:
        for line in f:
            if not line or line[0] not in "SL":
                continue
            x = line.rstrip("\n").split("\t")
            if x[0] == "S":
                if len(x) < 3:
                    raise ValueError(f"{path}: malformed S line")
                name, seq = x[1], x[2]
                tags = _tags(x[3:])
                ln = int(tags["LN"][1]) if "LN" in tags else None
                if seq == "*":
                    if fasta is None or name not in fasta:
                        raise ValueError(f"{path}: segment {name} has no sequence; give fasta")
                    seq = fasta[name]
                length = len(seq)
                if ln is not None and ln != length:
                    raise ValueError(f"{path}: {name} LN {ln} != len {length}")
                d, src = _depth(tags, length)
                g.nodes[name] = Node(id=name, seq=seq, length=length, depth=d, depth_src=src)
            else:
                if len(x) < 6:
                    raise ValueError(f"{path}: malformed L line")
                e = Edge(x[1], 1 if x[2] == "+" else 0, x[3], 1 if x[4] == "+" else 0,
                         cigar_overlap(x[5]))
                g.edges.append(e)
                if e.u == e.v:
                    selfloops.add(e.u)
    for n in g.nodes.values():
        if n.id in selfloops or _HIFIASM_C.match(n.id) or (circular and circular.get(n.id)):
            n.circ_flag = True
    return g
