#!/usr/bin/env python3
"""One TSV row of metrics for a benchmark run (TESTPLAN_v1 section 3).
usage: metrics.py OUTDIR TRUTH.fa RUN TOOL DEPTH SEED [--no-annot] [--header]
Needs: minimap2 (mitgard env); mitom (Mitom repo, mitotools env) for gene counts, genetic code 5.
success = identity>=0.995 and truth_cov>=0.98 and circular=yes and PCG>=13 and rRNA>=2 and n_seqs==1
(n_seqs==1 is the 'no extra mt claim' rule)."""
import os, re, subprocess, sys, tempfile
MM = os.environ.get('MINIMAP2', '/home/cody/miniforge3/envs/mitgard/bin/minimap2')
MITOM_PY = os.environ.get('MITOM_PY', '/home/cody/miniforge3/envs/mitotools/bin/python3')
MITOM_MAIN = os.environ.get('MITOM_MAIN', '/media/cody/18T_R1/yzz/Mitom/mitom_main.py')
CLADE = os.environ.get('MITOM_CLADE', 'Annelida-segmented-worms')
COLS = ('run tool depth seed exit wall_s cpu_s peak_rss_gb n_seqs total_bp best_len truth_len identity truth_cov '
        'len_err circular PCG rRNA tRNA gene_order_match success').split()

def read_fa(path):
    d = {}; n = None; hdr = {}
    if not os.path.exists(path): return d, hdr
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('>'):
            n = l[1:].split()[0]; d[n] = []; hdr[n] = l
        elif n: d[n].append(l.strip())
    return {k: ''.join(v).upper() for k, v in d.items() if ''.join(v)}, hdr

def parse_time(path):
    r = dict(wall_s='', cpu_s='', peak_rss_gb='')
    try: s = open(path).read()
    except OSError: return r
    m = re.search(r'Elapsed \(wall clock\) time.*: (?:(\d+):)?(\d+):([\d.]+)', s)
    if m: r['wall_s'] = round(int(m.group(1) or 0) * 3600 + int(m.group(2)) * 60 + float(m.group(3)), 1)
    u = re.search(r'User time \(seconds\): ([\d.]+)', s); y = re.search(r'System time \(seconds\): ([\d.]+)', s)
    if u and y: r['cpu_s'] = round(float(u.group(1)) + float(y.group(1)), 1)
    k = re.search(r'Maximum resident set size \(kbytes\): (\d+)', s)
    if k: r['peak_rss_gb'] = round(int(k.group(1)) / 1e6, 3)
    return r

def align(seqs, truth, tmp):
    """returns per-seq stats {name: (truth_bp_aligned, matches, block)} and truth coverage (circular-aware)."""
    tl = len(truth)
    t2 = os.path.join(tmp, 't2.fa'); q = os.path.join(tmp, 'q.fa')
    open(t2, 'w').write('>t\n' + truth + truth + '\n')
    with open(q, 'w') as f:
        for n, s in seqs.items(): f.write('>' + n + '\n' + s + '\n')
    out = subprocess.run([MM, '-cx', 'asm5', '--secondary=no', t2, q], capture_output=True, text=True).stdout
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

def annotate(fa_path, outdir):
    """mitom annotate (genetic code 5) -> (PCG, rRNA, tRNA, gene order); cached in outdir."""
    summ = os.path.join(outdir, 'annotation-summary.tsv')
    if not os.path.exists(summ):
        os.makedirs(os.path.dirname(os.path.abspath(outdir)), exist_ok=True)
        subprocess.run([MITOM_PY, MITOM_MAIN, 'annotate', '-i', fa_path, '-o', outdir, '--genetic_code', '5',
                        '--clade', CLADE, '--threads', '8', '--plot', 'no'], capture_output=True, text=True)
    if not os.path.exists(summ): return None
    rows = [l.rstrip('\n').split('\t') for l in open(summ)][1:]
    if not rows: return None
    r = rows[0]
    return int(r[1]), int(r[3]), int(r[2]), gene_order(os.path.join(outdir, 'all.final.gbf'))

def compute(outdir, truth_fa, run, tool, depth, seed, annot=True):
    row = dict.fromkeys(COLS, '')
    row.update(run=run, tool=tool, depth=depth, seed=seed)
    try: row['exit'] = open(os.path.join(outdir, 'DONE')).read().strip()
    except OSError: row['exit'] = 'NA'
    row.update(parse_time(os.path.join(outdir, 'time.txt')))
    truth = ''.join(read_fa(truth_fa)[0].values()); tl = len(truth); row['truth_len'] = tl
    seqs, hdr = read_fa(os.path.join(outdir, 'final_mt.fa'))
    row['n_seqs'] = len(seqs); row['total_bp'] = sum(map(len, seqs.values()))
    ok = False
    if seqs and tl:
        with tempfile.TemporaryDirectory(prefix='hmmetrics_') as tmp:
            per, cov = align(seqs, truth, tmp)
            best = max(seqs, key=lambda n: (per.get(n, [0])[0], len(seqs[n])))
            tb, m, b = per.get(best, [0, 0, 0])
            row['best_len'] = len(seqs[best]); row['len_err'] = len(seqs[best]) - tl
            row['identity'] = round(m / b, 5) if b else 0
            row['truth_cov'] = round(cov, 4)
            mc = re.search(r'circular=(\w+)', hdr[best]); row['circular'] = mc.group(1) if mc else 'unknown'
            if annot:
                bf = os.path.join(outdir, 'best_mt.fa'); open(bf, 'w').write('>' + best + '\n' + seqs[best] + '\n')
                a = annotate(bf, os.path.join(outdir, 'metrics_annot'))
                if a:
                    row['PCG'], row['rRNA'], row['tRNA'] = a[0], a[1], a[2]
                    tdir = re.sub(r'\.fa$', '', truth_fa) + '.annot'
                    ta = annotate(truth_fa, tdir)
                    row['gene_order_match'] = 'yes' if ta and same_order(a[3], ta[3]) else 'no'
                else: row['PCG'] = row['rRNA'] = row['tRNA'] = 0; row['gene_order_match'] = 'no'
            ok = (row['identity'] >= 0.995 and row['truth_cov'] >= 0.98 and row['circular'] == 'yes'
                  and row['PCG'] != '' and int(row['PCG']) >= 13 and int(row['rRNA']) >= 2 and len(seqs) == 1)
    row['success'] = 1 if ok else 0
    return row

if __name__ == '__main__':
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    if '--header' in sys.argv: print('\t'.join(COLS))
    if len(a) != 6: sys.exit('usage: metrics.py OUTDIR TRUTH.fa RUN TOOL DEPTH SEED [--no-annot] [--header]')
    r = compute(a[0], a[1], a[2], a[3], a[4], a[5], annot='--no-annot' not in sys.argv)
    print('\t'.join(str(r[c]) for c in COLS))
