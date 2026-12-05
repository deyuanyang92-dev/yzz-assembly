"""GFA1 parser -> AsmGraph. Handles S/L lines (P lines ignored; W lines not produced by our tools).

Depth tag priority: dp > DP > rd > SC (per-base) > KC/LN > RC/LN; none -> 1.0 with depth_src='none'.
rd:i:0 (hifiasm p_ctg) is 'no depth': falls through to KC/RC, else 1.0 with depth_src='rd0' (treat like none).
Self-loop L line u+ -> u+ (or u- -> u-) => circ_flag; a hairpin self edge u+ -> u- / u- -> u+ is NOT a loop (DESIGN_GFA §7.2 H1)
and only goes into g.edges. hifiasm 'c' name suffix and flye assembly_info circular=Y also set it.
S with '*' sequence needs a fasta dict (name -> seq), else ValueError (LN tag only gives length).
"""
from __future__ import annotations
import os
import re

from ..model import AsmGraph, Edge, Node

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
                if e.u == e.v and e.us == e.vs:      # H1: only a same-strand self edge is a loop; u+ -> u- is a hairpin
                    selfloops.add(e.u)
    for n in g.nodes.values():
        if n.id in selfloops or _HIFIASM_C.match(n.id) or (circular and circular.get(n.id)):
            n.circ_flag = True
    return g


def write_gfa(graph: AsmGraph, path, seqs: dict | None = None, paths: list | None = None, extra_tags: dict | None = None) -> dict:
    """GFA 1.0. seqs: node id -> sequence (None/missing -> '*'); paths: [(name, [(seg, '+'|'-'), ...])];
    extra_tags: node id -> {tag: int | float | str} (written as i / f / Z: GFA 1.0 string type code is upper-case Z only; e.g. xe, xc, CL, LB). Atomic write (tmp + rename).
    Returns stats {"segments": n, "links": n, "paths": n, "bases": n}.
    A node with circ_flag and no self edge (u + u +) gets one 0M self-loop, so that parse_gfa gives the flag back.
    No 'll' tag is written. S line depth tags (R3): LN, KC = round(depth * LN) (Oatk path.c:2426 reads only KC / FC, as an integer
    KC / LN), SC (per-base, Unicycler / Bandage style) and dp (this project); parse_gfa takes dp first, so nothing is counted twice."""
    seqs = seqs or {}
    lines = ["H\tVN:Z:1.0"]
    bases = 0
    for n in graph.nodes.values():
        s = seqs.get(n.id)
        ln = len(s) if s else n.length
        bases += ln
        dp = round(n.depth, 3)
        f = ["S", n.id, s if s else "*", f"LN:i:{ln}", f"KC:i:{round(n.depth * ln)}", f"SC:f:{dp:.3f}", f"dp:f:{dp:.3f}"]
        for k, v in (extra_tags or {}).get(n.id, {}).items():
            f.append(f"{k}:{'i' if isinstance(v, int) else 'f' if isinstance(v, float) else 'Z'}:{v}")
        lines.append("\t".join(f))
    nl = 0
    loops = {e.u for e in graph.edges if e.u == e.v and e.us == 1 and e.vs == 1}
    for e in graph.edges:
        lines.append("\t".join(("L", e.u, "+" if e.us else "-", e.v, "+" if e.vs else "-", f"{e.overlap}M")))
        nl += 1
    for n in graph.nodes.values():
        if n.circ_flag and n.id not in loops:
            lines.append("\t".join(("L", n.id, "+", n.id, "+", "0M")))
            nl += 1
    for name, segs in paths or []:
        lines.append("\t".join(("P", name, ",".join(f"{k}{s}" for k, s in segs), "*")))
    path = str(path)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    os.replace(tmp, path)
    return {"segments": len(graph.nodes), "links": nl, "paths": len(paths or []), "bases": bases}


def parse_gfa_unitigs(gfa) -> list:
    """[(name, seq, kc)] from S lines (KC:i: tag; 0 when absent)."""
    out = []
    with open(gfa) as f:
        for l in f:
            if l[0] != "S":
                continue
            t = l.rstrip("\n").split("\t")
            kc = 0
            for x in t[3:]:
                if x.startswith("KC:i:"):
                    kc = int(x[5:])
            out.append((t[1], t[2], kc))
    return out
