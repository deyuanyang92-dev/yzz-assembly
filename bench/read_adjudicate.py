#!/usr/bin/env python3
"""Read adjudication of a published truth (stopgap promoted to a tool; spec: truth_adj REPORT 2026-12-10).

Published mt genomes sometimes carry errors relative to their own reads (homopolymer indels, a 44 bp duplicate) and tandem-repeat arrays are
heteroplasmic. Reads decide: every difference between the truth and any candidate assembly is a site; reads vote for the allele (truth or
one of the candidates) they match best; the winning candidate allele is patched into the truth, sites without a winner are masked.

usage: read_adjudicate.py --truth truth.fa --cand a.fa[,b.fa] --reads reads.fq.gz --out PREFIX [--min-votes 10 --min-frac 0.7 -t 64]
outputs: PREFIX.fa (patched truth), PREFIX.evidence.tsv, PREFIX.mask.bed (coordinates of PREFIX.fa), PREFIX.residual.txt (samtools consensus check)

Method
 - reads: minimap2 map-hifi --secondary=no to truth x3 (circular), drop 0x904, NM/alen <= 0.03, alen >= 1000.
 - sites: edlib global alignment truth vs each candidate (rotation / strand aware), differences merged when <= 5 bp apart, union over candidates.
 - sites closer than 300 bp are one tandem-repeat region; its core is extended outward to unique flanks (second-best flank hit > 15 edits of 60),
   and judged alignment-free: a read votes for an allele only if its core is within max(2, 1 percent) edits of that allele.
 - single site: per read edit distance of the read segment to each allele haplotype window (+-W bp of truth flank), smallest wins, ties dropped.
 - winner: >= min_frac of the votes with >= min_votes spanning reads. Winner is a candidate allele -> patched; truth allele -> kept; no winner ->
   truth allele kept and the site is written to the mask (region: whole core).
 - sites whose window crosses the sequence origin are reported (verdict skipped_origin) and neither patched nor masked.
 - mask allele lengths: for every mask region, the length of the sequence between its two 60-bp unique flanks (edlib HW, <= 6 edits, either
   strand) in every read that holds both flanks; PREFIX.mask_len.tsv gets n / min / q05 / median / q95 / max per region. accuracy.py takes
   [q05, q95] as the admissible length of an assembly's mask segment (truth-table columns mask_len_lo / mask_len_hi, ';' per BED region;
   --table TSV --run RUN writes them). --mask-len-only recomputes this from an existing PREFIX.fa + PREFIX.mask.bed without re-adjudicating.
"""
import argparse, bisect, gzip, os, re, shutil, subprocess, sys
from multiprocessing import Pool
import edlib

_MITGARD = '/home/cody/miniforge3/envs/mitgard/bin'
def _tool(name):
    return shutil.which(name) or (os.path.exists(os.path.join(_MITGARD, name)) and os.path.join(_MITGARD, name)) or name

def read_fa(p):
    return ''.join(l.strip() for l in open(p) if not l.startswith('>')).upper()
def read_fa_name(p):
    for l in open(p):
        if l.startswith('>'): return l[1:].split()[0]
    return 'truth'
def rc(s): return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))

# ---- truth vs candidate -----------------------------------------------------------------------------------------------------------------
def orient_to_truth(t, c):
    """(oriented/rotated candidate, strand) with minimal global edit distance to t; raises ValueError when no probe of t is found in c."""
    best = None
    for strand, cc in (('+', c), ('-', rc(c))):
        for k in range(0, max(1, len(t) - 60), 997):
            r = edlib.align(t[k:k + 60], cc + cc[:100], mode='HW', task='locations', k=3)
            if r['editDistance'] >= 0:
                s = r['locations'][0][0]; sh = (s - k) % len(cc)
                rot = cc[sh:] + cc[:sh]
                ed = edlib.align(rot, t, task='distance')['editDistance']
                if best is None or ed < best[0]: best = (ed, strand, rot)
                break
    if best is None: raise ValueError('candidate does not match truth')
    ed, strand, o = best
    for sh in range(-30, 31):
        rot = o[sh % len(o):] + o[:sh % len(o)]
        e = edlib.align(rot, t, task='distance')['editDistance']
        if e < ed: ed, o = e, rot
    return o, strand

def diff_events(t, o, merge=5):
    """events (dict t0 t1 c0 c1) between truth t and oriented candidate o plus bmap (len(t)+1): bmap[i] = candidate position aligned at the
    start of truth position i (before any insertion there)."""
    a = edlib.align(o, t, task='path'); nice = edlib.getNiceAlignment(a, o, t)
    q, m, r = nice['query_aligned'], nice['matched_aligned'], nice['target_aligned']
    bmap = [0] * (len(t) + 1); seen = -1
    ev = []; tp = cp = 0; cur = None
    for i in range(len(m)):
        if tp > seen and tp <= len(t): bmap[tp] = cp; seen = tp
        if m[i] != '|':
            if cur and tp - cur['t1'] <= merge:
                cur['t1'] = tp + (1 if r[i] != '-' else 0); cur['c1'] = cp + (1 if q[i] != '-' else 0)
            else:
                if cur: ev.append(cur)
                cur = dict(t0=tp, t1=tp + (1 if r[i] != '-' else 0), c0=cp, c1=cp + (1 if q[i] != '-' else 0))
        if r[i] != '-': tp += 1
        if q[i] != '-': cp += 1
    if cur: ev.append(cur)
    bmap[len(t)] = len(o)
    return ev, bmap

# ---- reads ------------------------------------------------------------------------------------------------------------------------------
def map_reads(truth3, reads, threads, mm2):
    """list of (blocks, seq): blocks = sorted [(ref_start, query_start, len)] of M columns on truth x3; filtered."""
    p = subprocess.Popen([mm2, '-ax', 'map-hifi', '--secondary=no', '-t', str(threads), truth3, reads], stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, text=True)
    out = []
    for l in p.stdout:
        if l[0] == '@': continue
        f = l.split('\t')
        if int(f[1]) & 0x904: continue
        cig = re.findall(r'(\d+)([MIDNSHP=X])', f[5])
        nm = re.search(r'NM:i:(\d+)', l); alen = sum(int(n) for n, o in cig if o in 'MI=XD')
        if alen < 1000 or not nm or int(nm.group(1)) / alen > 0.03: continue
        rp = int(f[3]) - 1; qp = 0; blocks = []
        for n, o in cig:
            n = int(n)
            if o in 'M=X': blocks.append((rp, qp, n)); rp += n; qp += n
            elif o in 'IS': qp += n
            elif o in 'DN': rp += n
        out.append((blocks, f[9]))
    p.wait()
    return out

def _q_at(blocks, starts, pos, down):
    """query position of reference position pos; if pos is not inside an M block take the nearest block edge (down: previous block end)."""
    i = bisect.bisect_right(starts, pos) - 1
    if i >= 0 and pos < blocks[i][0] + blocks[i][2]: return blocks[i][1] + pos - blocks[i][0]
    if down: return blocks[i][1] + blocks[i][2] - 1 if i >= 0 else None
    return blocks[i + 1][1] if i + 1 < len(blocks) else None

def segment(rd, L, lo, hi):
    """read sequence spanning truth window [lo, hi) (any of the 3 copies); None when the read does not span it with 15 bp margin."""
    blocks, seq = rd; starts = [b[0] for b in blocks]
    rs = blocks[0][0]; re_ = blocks[-1][0] + blocks[-1][2]
    for k in range(3):
        a, b = lo + k * L, hi + k * L
        if a - 15 >= rs and b + 15 <= re_:
            qa = _q_at(blocks, starts, a - 10, True); qb = _q_at(blocks, starts, b + 10, False)
            if qa is None or qb is None or qb <= qa: return None
            return seq[qa:qb + 1]
    return None

_G = {}
def _vote_chunk(idx):
    """worker: per window counters for reads[idx]"""
    reads, L, wins = _G['reads'], _G['L'], _G['wins']
    res = [dict(span=0, tie=0, neither=0, votes=[0] * len(w['haps'])) for w in wins]
    for i in range(idx[0], idx[1]):
        for wi, w in enumerate(wins):
            seg = segment(reads[i], L, w['lo'], w['hi'])
            if seg is None: continue
            R = res[wi]; R['span'] += 1
            # symmetric: hap as infix of the segment + trimmed segment as infix of hap (a shorter allele is otherwise an exact infix of a
            # longer tandem-duplicated read, and vice versa)
            inner = seg[22:-22] if len(seg) > 60 else seg
            d = [edlib.align(h, seg, mode='HW', task='distance')['editDistance'] + edlib.align(inner, h, mode='HW', task='distance')['editDistance']
                 for h in w['haps']]
            m = min(d)
            if w['region']:
                if m > w['tol']: R['neither'] += 1; continue
            if d.count(m) > 1: R['tie'] += 1; continue
            R['votes'][d.index(m)] += 1
    return res

# ---- flank uniqueness -------------------------------------------------------------------------------------------------------------------
def _second_best(t, s, pos, F):
    """best edit distance of flank s (taken at truth pos..pos+F) to the rest of the truth (circular, both strands); 99 = no hit within 20."""
    m = t[:pos % len(t)] + 'N' * F + t[pos % len(t) + F:]
    best = 99
    for ref in (m + m[:F], rc(m + m[:F])):
        r = edlib.align(s, ref, mode='HW', task='distance', k=20)
        if r['editDistance'] >= 0: best = min(best, r['editDistance'])
    return best

def circ(s, a, b):
    n = len(s); return ''.join(s[i % n] for i in range(a, b))

# ---- mask allele lengths ----------------------------------------------------------------------------------------------------------------
MASK_FLANK = 60

def mask_flanks(t, a, b, flank=MASK_FLANK):
    """(left, right) unique flanks of mask region [a, b) of truth t (circular)."""
    return circ(t, a - flank, a), circ(t, b, b + flank)

def flank_segment_len(s, lf, rf, k=6, max_len=5000):
    """length of the sequence between the end of flank lf and the start of the next rf in s (same strand); None if either flank is missing."""
    x = edlib.align(lf, s, mode='HW', task='locations', k=k)
    if x['editDistance'] < 0: return None
    st = x['locations'][0][1] + 1
    y = edlib.align(rf, s[st:st + max_len + len(rf)], mode='HW', task='locations', k=k)
    if y['editDistance'] < 0: return None
    return y['locations'][0][0]

def _fastx(p):
    """sequences of a fasta / fastq (optionally gzipped)."""
    op = gzip.open if p.endswith('.gz') else open
    with op(p, 'rt') as f:
        first = f.read(1)
        if not first: return
        f.seek(0)
        if first == '@':
            while True:
                h = f.readline()
                if not h: break
                s = f.readline().strip(); f.readline(); f.readline()
                yield s.upper()
        else:
            buf = []
            for l in f:
                if l.startswith('>'):
                    if buf: yield ''.join(buf).upper()
                    buf = []
                else: buf.append(l.strip())
            if buf: yield ''.join(buf).upper()

def _q(L, p): return L[int(p * (len(L) - 1))]

def mask_len_range(t, regions, reads_fq, flank=MASK_FLANK, min_reads=10):
    """per mask region [a, b) of truth t: dict(n, min, q05, median, q95, max) of the allele length (sequence between the region's unique flanks)
    in reads holding both flanks (either strand); None for a region with fewer than min_reads such reads."""
    fl = [mask_flanks(t, a, b, flank) for a, b in regions]
    mx = [max(5000, 4 * (b - a)) for a, b in regions]
    L = [[] for _ in regions]
    for s in _fastx(reads_fq):
        r = rc(s)
        for i, (lf, rf) in enumerate(fl):
            for ss in (s, r):
                v = flank_segment_len(ss, lf, rf, max_len=mx[i])
                if v is not None: L[i].append(v); break
    out = []
    for x in L:
        x.sort()
        out.append(dict(n=len(x), min=x[0], q05=_q(x, .05), median=_q(x, .5), q95=_q(x, .95), max=x[-1]) if len(x) >= min_reads else None)
    return out

def read_bed(p):
    """[(chrom, start, end), ...] of a BED file (comments / track lines skipped)."""
    out = []
    for l in open(p):
        if l.startswith(('#', 'track')) or not l.strip(): continue
        f = l.rstrip('\n').split('\t')
        out.append((f[0], int(f[1]), int(f[2])))
    return out

def write_mask_len(prefix, name, regions, ranges):
    with open(prefix + '.mask_len.tsv', 'w') as f:
        f.write('chrom\tstart\tend\tmask_len\tn_reads\tmin\tq05\tmedian\tq95\tmax\n')
        for (a, b), r in zip(regions, ranges):
            f.write('%s\t%d\t%d\t%d\t' % (name, a, b, b - a) + ('\t'.join(str(r[k]) for k in ('n', 'min', 'q05', 'median', 'q95', 'max'))
                                                              if r else '0\tNA\tNA\tNA\tNA\tNA') + '\n')

def mask_len_cols(ranges):
    """truth-table values (mask_len_lo, mask_len_hi): q05 / q95 per region joined by ';' (NA for a region without enough reads)."""
    return (';'.join(str(r['q05']) if r else 'NA' for r in ranges), ';'.join(str(r['q95']) if r else 'NA' for r in ranges))

def update_table(table, run, cols):
    """set columns (dict name -> value) of the row of run in a TSV truth table, adding missing columns at the end; comment lines kept."""
    lines = open(table).read().split('\n')
    if lines and lines[-1] == '': lines.pop()
    hi = next(i for i, l in enumerate(lines) if l.strip() and not l.startswith('#'))
    hdr = lines[hi].split('\t')
    for c in cols:
        if c not in hdr: hdr.append(c)
    lines[hi] = '\t'.join(hdr); found = False
    for i in range(hi + 1, len(lines)):
        if not lines[i].strip() or lines[i].startswith('#'): continue
        f = lines[i].split('\t'); f += [''] * (len(hdr) - len(f))
        if f[0] == run:
            for c, v in cols.items(): f[hdr.index(c)] = v
            found = True
        lines[i] = '\t'.join(f)
    if not found: raise ValueError('run %s not in %s' % (run, table))
    open(table, 'w').write('\n'.join(lines) + '\n')

def mask_len_from_prefix(prefix, reads_fq, table=None, run=None):
    """recompute PREFIX.mask_len.tsv (and optionally the truth-table columns) from PREFIX.fa + PREFIX.mask.bed."""
    t = read_fa(prefix + '.fa'); name = read_fa_name(prefix + '.fa')
    regions = [(a, b) for _, a, b in read_bed(prefix + '.mask.bed')]
    ranges = mask_len_range(t, regions, reads_fq) if regions else []
    write_mask_len(prefix, name, regions, ranges)
    if table and run:
        lo, hi = mask_len_cols(ranges)
        update_table(table, run, {'mask_len_lo': lo, 'mask_len_hi': hi})
    return regions, ranges

# ---- main -------------------------------------------------------------------------------------------------------------------------------
def read_adjudicate(truth_fa, cand_fas, reads_fq, out_prefix, min_votes=10, min_frac=0.7, W=40, threads=64, flank=60, region_gap=300,
                    check=True, mm2=None):
    mm2 = mm2 or os.environ.get('MINIMAP2') or _tool('minimap2')
    t = read_fa(truth_fa); L = len(t); name = read_fa_name(truth_fa)
    os.makedirs(os.path.dirname(os.path.abspath(out_prefix)), exist_ok=True)
    cands = []   # (label, oriented, events, bmap)
    for cf in cand_fas:
        o, strand = orient_to_truth(t, read_fa(cf)); ev, bm = diff_events(t, o)
        cands.append((os.path.basename(cf), o, ev, bm))
    # clusters over the union of candidate events
    iv = sorted((e['t0'], e['t1']) for _, _, ev, _ in cands for e in ev)
    clusters = []
    for a, b in iv:
        if clusters and a - clusters[-1][1] <= 5: clusters[-1][1] = max(clusters[-1][1], b); clusters[-1][2] += 1
        else: clusters.append([a, b, 1])
    # regions: chains of clusters closer than region_gap
    groups = []
    for c in clusters:
        if groups and c[0] - groups[-1]['b'] <= region_gap: groups[-1]['b'] = max(groups[-1]['b'], c[1]); groups[-1]['n'] += c[2]; groups[-1]['k'] += 1
        else: groups.append(dict(a=c[0], b=c[1], n=c[2], k=1))
    def uniq_ext(g):
        x, y = g['a'], g['b']
        while _second_best(t, circ(t, x - flank, x), x - flank, flank) <= 15 and g['a'] - x < 3000: x -= 10
        while _second_best(t, circ(t, y, y + flank), y, flank) <= 15 and y - g['b'] < 3000: y += 10
        return x, y
    for g in groups:
        g['region'] = g['k'] > 1
        if g['region']: g['a'], g['b'] = uniq_ext(g)
    merged = []   # extended regions can swallow neighbours
    for g in groups:
        if merged and g['a'] - flank <= merged[-1]['b'] + flank:
            m = merged[-1]; m['b'] = max(m['b'], g['b']); m['n'] += g['n']; m['k'] += g['k']; m['region'] = True
        else: merged.append(g)
    wins = []
    for g in merged:
        a, b = g['a'], g['b']; Wf = flank if g['region'] else W
        if a - Wf < 0 or b + Wf > L:
            wins.append(dict(a=a, b=b, region=g['region'], n=g['n'], skip=True, alleles=[t[max(a, 0):b]], carriers=[['truth']], haps=[], lo=0, hi=0, tol=0))
            continue
        alleles = [t[a:b]]; carriers = [['truth']]
        for lab, o, ev, bm in cands:
            al = o[bm[a]:bm[b]]
            if al in alleles: carriers[alleles.index(al)].append(lab)
            else: alleles.append(al); carriers.append([lab])
        haps = [t[a - Wf:a] + al + t[b:b + Wf] for al in alleles]
        tol = max(2, int(0.01 * max(len(h) for h in haps))) if g['region'] else 0
        wins.append(dict(a=a, b=b, region=g['region'], n=g['n'], skip=False, alleles=alleles, carriers=carriers, haps=haps, lo=a - Wf, hi=b + Wf, tol=tol))
    active = [w for w in wins if not w['skip']]
    # reads
    t3 = out_prefix + '.truth3.fa'
    open(t3, 'w').write('>t3\n' + t * 3 + '\n')
    reads = map_reads(t3, reads_fq, threads, mm2) if active else []
    os.remove(t3)
    tot = [dict(span=0, tie=0, neither=0, votes=[0] * len(w['haps'])) for w in active]
    if reads and active:
        _G.update(reads=reads, L=L, wins=active)
        step = max(1, len(reads) // (threads * 4) + 1)
        chunks = [(i, min(i + step, len(reads))) for i in range(0, len(reads), step)]
        with Pool(min(threads, len(chunks))) as pool:
            for part in pool.map(_vote_chunk, chunks):
                for T, P in zip(tot, part):
                    T['span'] += P['span']; T['tie'] += P['tie']; T['neither'] += P['neither']
                    T['votes'] = [x + y for x, y in zip(T['votes'], P['votes'])]
    # verdicts, patched sequence, mask
    out = []; mask = []; cur = 0; ev_rows = []; ti = 0; outlen = 0
    def emit(s):
        nonlocal outlen
        out.append(s); outlen += len(s)
    for w in wins:
        if w['skip']:
            ev_rows.append((w, None, 'skipped_origin', '')); continue
        T = tot[ti]; ti += 1
        den = T['span'] if w['region'] else sum(T['votes'])
        best = max(range(len(T['votes'])), key=lambda i: T['votes'][i])
        win = best if (den >= min_votes and T['votes'][best] >= min_frac * den and T['votes'][best] > 0) else None
        emit(t[cur:w['a']])
        if win is None:
            s0 = outlen; emit(w['alleles'][0]); pad = 0 if w['region'] else 2
            mask.append((max(0, s0 - pad), outlen + pad)); verdict = 'mixed_masked'
        elif win == 0: emit(w['alleles'][0]); verdict = 'truth'
        else: emit(w['alleles'][win]); verdict = 'cand_patched'
        cur = w['b']; ev_rows.append((w, T, verdict, win))
    emit(t[cur:])
    patched = ''.join(out)
    open(out_prefix + '.fa', 'w').write('>%s read_adjudicated\n%s\n' % (name, patched))
    with open(out_prefix + '.mask.bed', 'w') as f:
        for a, b in mask: f.write('%s\t%d\t%d\theteroplasmic_or_unresolved\n' % (name, a, min(b, len(patched))))
    with open(out_prefix + '.evidence.tsv', 'w') as f:
        f.write('site\tkind\ttruth_start\ttruth_end\tn_events\tn_alleles\tallele_len\tcarriers\tspanning\tvotes\ttie\tneither\tverdict\n')
        for w, T, verdict, win in ev_rows:
            f.write('%d\t%s\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' % (
                w['a'], 'region' if w['region'] else 'site', w['a'], w['b'], w['n'], len(w['alleles']),
                ','.join(str(len(a)) for a in w['alleles']), '|'.join('+'.join(c) for c in w['carriers']),
                T['span'] if T else 0, ','.join(map(str, T['votes'])) if T else '', T['tie'] if T else 0, T['neither'] if T else 0, verdict))
    mranges = []
    if mask and reads_fq:
        mranges = mask_len_range(patched, [(a, min(b, len(patched))) for a, b in mask], reads_fq)
    write_mask_len(out_prefix, name, [(a, min(b, len(patched))) for a, b in mask], mranges)
    resid = None
    if check and reads_fq:
        resid = residual_check(out_prefix, patched, reads_fq, threads, mm2, mask)
    return dict(patched=patched, n_sites=len(wins), n_patched=sum(1 for r in ev_rows if r[2] == 'cand_patched'),
                n_masked=len(mask), residual=resid, prefix=out_prefix, mask_len=mranges)

def residual_check(prefix, patched, reads_fq, threads, mm2, mask):
    """samtools consensus of all reads on the patched truth vs the patched truth: number of difference events (inside / outside the mask)."""
    sam = _tool('samtools'); fa = prefix + '.fa'; bam = prefix + '.resid.bam'
    p1 = subprocess.Popen([mm2, '-ax', 'map-hifi', '--secondary=no', '-t', str(threads), fa, reads_fq], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    subprocess.run([sam, 'sort', '-@', str(min(threads, 16)), '-o', bam, '-'], stdin=p1.stdout, check=True, stderr=subprocess.DEVNULL); p1.wait()
    subprocess.run([sam, 'index', bam], check=True)
    cons = subprocess.run([sam, 'consensus', '-a', '--show-ins', 'yes', '--show-del', 'no', '-f', 'fasta', bam], capture_output=True, text=True).stdout
    c = ''.join(l.strip() for l in cons.splitlines() if not l.startswith('>')).upper().replace('-', '')
    res = dict(events=-1, in_mask=0, outside_mask=-1)
    try:
        o, _ = orient_to_truth(patched, c); ev, _ = diff_events(patched, o)
        inm = sum(1 for e in ev if any(a - 5 <= e['t0'] <= b + 5 for a, b in mask))
        res = dict(events=len(ev), in_mask=inm, outside_mask=len(ev) - inm)
    except ValueError: pass
    open(prefix + '.residual.txt', 'w').write('residual_consensus_events\t%d\nin_mask\t%d\noutside_mask\t%d\n' % (res['events'], res['in_mask'], res['outside_mask']))
    for x in (bam, bam + '.bai'):
        if os.path.exists(x): os.remove(x)
    return res

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--truth'); ap.add_argument('--cand', help='comma-separated candidate fasta files')
    ap.add_argument('--reads', required=True); ap.add_argument('--out', required=True, help='output prefix')
    ap.add_argument('--mask-len-only', action='store_true', help='only (re)compute PREFIX.mask_len.tsv from existing PREFIX.fa + PREFIX.mask.bed')
    ap.add_argument('--table', help='truth table to update with mask_len_lo / mask_len_hi (q05 / q95 of read allele lengths) for --run')
    ap.add_argument('--run')
    ap.add_argument('--min-votes', type=int, default=10); ap.add_argument('--min-frac', type=float, default=0.7)
    ap.add_argument('-W', type=int, default=40); ap.add_argument('-t', '--threads', type=int, default=64)
    ap.add_argument('--no-check', action='store_true')
    a = ap.parse_args(argv)
    if bool(a.table) != bool(a.run): ap.error('--table and --run go together')
    if a.mask_len_only:
        regions, ranges = mask_len_from_prefix(a.out, a.reads, a.table, a.run)
        print('mask regions %d ranges %s' % (len(regions), ranges)); return
    if not (a.truth and a.cand): ap.error('--truth and --cand are required unless --mask-len-only')
    r = read_adjudicate(a.truth, [c for c in a.cand.split(',') if c], a.reads, a.out, a.min_votes, a.min_frac, a.W, a.threads, check=not a.no_check)
    print('sites %d patched %d masked %d residual %s mask_len %s' % (r['n_sites'], r['n_patched'], r['n_masked'], r['residual'], r['mask_len']))
    if a.table:
        lo, hi = mask_len_cols(r['mask_len'])
        update_table(a.table, a.run, {'mask_len_lo': lo, 'mask_len_hi': hi})

if __name__ == '__main__':
    main()
