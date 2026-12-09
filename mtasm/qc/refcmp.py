"""F evidence: rotation- and strand-invariant comparison of a candidate with a reference (DESIGN_asmqc 4.6).

Migrated from bench/metrics.py (read_fa, align, gene_order, same_order are verbatim copies; bench/ is gitignored in this repository and
lives outside the worktree, so bench/metrics.py itself is untouched and keeps its own copy). compare() is new: ref_cov, cand_cov,
nt_identity, len_delta and the largest unaligned block. A reference NEVER gates a verdict on its own (warnings only, see verdict.py).
"""
from __future__ import annotations
import os
import re
import subprocess

from .. import tools


def _mm() -> str:
    return os.environ.get("MINIMAP2") or tools.find("minimap2") or "minimap2"


def read_fa(path):
    d = {}; n = None; hdr = {}
    if not os.path.exists(path): return d, hdr
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('>'):
            n = l[1:].split()[0]; d[n] = []; hdr[n] = l
        elif n: d[n].append(l.strip())
    return {k: ''.join(v).upper() for k, v in d.items() if ''.join(v)}, hdr


def align(seqs, truth, tmp):
    """returns per-seq stats {name: (truth_bp_aligned, matches, block)} and truth coverage (circular-aware)."""
    tl = len(truth)
    t2 = os.path.join(tmp, 't2.fa'); q = os.path.join(tmp, 'q.fa')
    open(t2, 'w').write('>t\n' + truth + truth + '\n')
    with open(q, 'w') as f:
        for n, s in seqs.items(): f.write('>' + n + '\n' + s + '\n')
    out = subprocess.run([_mm(), '-cx', 'asm5', '--secondary=no', t2, q], capture_output=True, text=True).stdout
    per = {}; cov = bytearray(tl)
    for l in out.splitlines():
        p = l.split('\t')
        if int(p[10]) < 200: continue
        a, b = int(p[7]), int(p[8])
        for i in range(a, b): cov[i % tl] = 1
        x = per.setdefault(p[0], [0, 0, 0]); x[0] += b - a; x[1] += int(p[9]); x[2] += int(p[10])
    return per, sum(cov) / tl


def gene_order(gbf):
    g = []
    if not os.path.exists(gbf): return g
    inside = False
    for l in open(gbf):
        if re.match(r'^ {5}gene\s', l): inside = True; continue
        if re.match(r'^ {5}\S', l): inside = False
        m = re.search(r'/gene="([^"]+)"', l)
        if inside and m: g.append(m.group(1).upper()); inside = False
    return g


def same_order(a, b):
    if not a or not b or len(a) != len(b): return False
    for x in (a, a[::-1]):
        d = x + x
        if any(d[i:i + len(b)] == b for i in range(len(x))): return True
    return False


def compare(cand: str, ref: str, tmp: str, min_block: int = 200) -> dict:
    """cand vs ref (both strings): minimap2 asm20 of cand against ref+ref (rotation) in both orientations (minimap2 maps either strand).
    Returns ref_cov, cand_cov, nt_identity (matches / alignment block), len_delta (len(cand) - len(ref)), max_unaligned (largest
    stretch of the candidate, circular-agnostic, not covered by any alignment >= min_block). Empty alignment: identity 0, coverage 0."""
    ref, cand = ref.upper(), cand.upper()
    t2 = os.path.join(tmp, "ref2.fa"); q = os.path.join(tmp, "cand.fa")
    open(t2, "w").write(">r\n" + ref + ref + "\n")
    open(q, "w").write(">c\n" + cand + "\n")
    out = subprocess.run([_mm(), "-cx", "asm20", "--secondary=no", t2, q], capture_output=True, text=True).stdout
    rl, cl = len(ref), len(cand)
    rcov, ccov = bytearray(rl), bytearray(cl)
    match = block = 0
    for l in out.splitlines():
        x = l.split("\t")
        if int(x[10]) < min_block: continue
        for i in range(int(x[7]), int(x[8])): rcov[i % rl] = 1
        for i in range(int(x[2]), int(x[3])): ccov[i] = 1
        match += int(x[9]); block += int(x[10])
    gap = best = 0
    for v in ccov:
        gap = 0 if v else gap + 1
        best = max(best, gap)
    return {"ref_cov": sum(rcov) / rl if rl else 0.0, "cand_cov": sum(ccov) / cl if cl else 0.0,
            "nt_identity": match / block if block else 0.0, "len_delta": cl - rl, "max_unaligned": best}
