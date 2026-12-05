"""PAF iterator with tag and cs-string parsing."""
from __future__ import annotations
import re
from dataclasses import dataclass, field

_CS = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[=+\-][A-Za-z]+|~[a-z]{2}[0-9]+[a-z]{2})")


@dataclass
class Paf:
    qname: str
    qlen: int
    qstart: int
    qend: int
    strand: str
    tname: str
    tlen: int
    tstart: int
    tend: int
    nmatch: int
    alen: int
    mapq: int
    tags: dict = field(default_factory=dict)

    @property
    def identity(self) -> float:
        return self.nmatch / self.alen if self.alen else 0.0

    @property
    def qcov(self) -> float:
        return (self.qend - self.qstart) / self.qlen if self.qlen else 0.0


def parse_tags(fields):
    tags = {}
    for f in fields:
        k, t, v = f.split(":", 2)
        tags[k] = int(v) if t == "i" else float(v) if t == "f" else v
    return tags


def parse_line(line: str) -> Paf:
    x = line.rstrip("\n").split("\t")
    if len(x) < 12:
        raise ValueError("PAF line has <12 fields")
    return Paf(x[0], int(x[1]), int(x[2]), int(x[3]), x[4], x[5], int(x[6]),
               int(x[7]), int(x[8]), int(x[9]), int(x[10]), int(x[11]), parse_tags(x[12:]))


def read_paf(path_or_handle):
    fh = open(path_or_handle) if not hasattr(path_or_handle, "read") else path_or_handle
    try:
        for line in fh:
            if line.strip():
                yield parse_line(line)
    finally:
        if fh is not path_or_handle:
            fh.close()


def parse_cs(cs: str):
    """Yield (op, arg): ':' int length, '=' str (long), '*' (ref,alt) , '+' ins str, '-' del str."""
    pos = 0
    while pos < len(cs):
        m = _CS.match(cs, pos)
        if not m:
            raise ValueError(f"bad cs string at {pos}: {cs[pos:pos+10]}")
        tok = m.group(1)
        pos = m.end()
        c = tok[0]
        if c == ":":
            yield ":", int(tok[1:])
        elif c == "*":
            yield "*", (tok[1].upper(), tok[2].upper())
        elif c in "+-=":
            yield c, tok[1:].upper()
        else:
            yield "~", tok[1:]
