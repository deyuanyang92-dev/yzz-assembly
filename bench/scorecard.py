#!/usr/bin/env python3
"""hifimt benchmark scorecard (PLAN_final_20261203 section 0, P0-3): tool x depth tables from metrics.tsv rows.

usage: scorecard.py [--root BENCH_ROOT] [--scan DIR|none] [--hifimt TIERDIR ...] [--label NAME] [--placeholder NAME]
  rows come from ROOT/runs/*/*/*/metrics.tsv (competitors) and TIERDIR/*/*/metrics.tsv (hifimt, tier.sh output).
  --scan   dev/scan dir with oatk -c scans (<run>.<depth>.s<seed>.c<C>/metrics.tsv) -> row 'oatk_oracle' = best c per sample
  --label  rename the tool of the --hifimt rows (e.g. hifimt_v0);  --placeholder NAME  print an empty row NAME if absent
Strict correct (section 0): n_seqs=1, circular=yes, |len_err|<=10, identity>=0.998, truth_cov>=0.99, PCG=13, rRNA=2.
Missing PCG/rRNA (metrics run with --no-annot) = NA: the other conditions decide only for the oracle row (marked *).
Ridgeia (ERR13725949) is not in the accuracy denominator: correct = no output (and, for hifimt, a refusal status).
False claim: output present, not strictly correct, and identity<0.99 or |len_err|>50; any Ridgeia output is a claim.
Resources: CPU = user+sys seconds (median per cell), peak RSS = max per cell, over all rows of the cell."""
import csv, glob, json, os, statistics, sys

ROOT = os.environ.get('HIFIMT_BENCH', '/media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench')
COLS = ('run tool depth seed exit wall_s cpu_s peak_rss_gb n_seqs total_bp best_len truth_len identity truth_cov '
        'len_err circular PCG rRNA tRNA gene_order_match success').split()
RIDGEIA = 'ERR13725949'
REFUSAL = {'not_detected', 'insufficient_evidence', 'insufficient_power', 'foreign_only'}  # foreign_only: mtasm status (COMPETITORS S4 expects FOREIGN_ONLY)
DEPTH_ORDER = ['mini50M', 'mtmini', 'mtlow', '0.25', '0.5', '1', '2', '4', 'full', 'head1G']

def num(x, default=None):
    try: return float(x)
    except (TypeError, ValueError): return default

def strict(r):
    """-> (ok, na): ok = every checkable condition holds; na = PCG or rRNA missing (not checkable)."""
    ident, cov, le = num(r.get('identity')), num(r.get('truth_cov')), num(r.get('len_err'))
    ok = (num(r.get('n_seqs'), 0) == 1 and r.get('circular') == 'yes' and le is not None and abs(le) <= 10
          and ident is not None and ident >= 0.998 and cov is not None and cov >= 0.99)
    pcg, rrna = num(r.get('PCG')), num(r.get('rRNA'))
    na = pcg is None or rrna is None
    if pcg is not None and pcg != 13: ok = False
    if rrna is not None and rrna != 2: ok = False
    return ok, na

def has_output(r): return num(r.get('n_seqs'), 0) > 0

def claim(r):
    if not has_output(r): return False
    if r.get('run') == RIDGEIA: return True
    if strict(r)[0]: return False
    ident, le = num(r.get('identity'), 0.0), num(r.get('len_err'))
    return ident < 0.99 or le is None or abs(le) > 50

def status_of(d):
    for p in ('status.json', 'work/h/status.json'):
        f = os.path.join(d or '', p)
        if d and os.path.exists(f):
            try: return json.load(open(f)).get('status')
            except (OSError, ValueError): return None
    return None

def export_cpu(d):
    """Mitom export CPU s from status.json['export']['cpu'] (mtasm only); None when absent."""
    for p in ('status.json', 'work/out/status.json'):
        f = os.path.join(d or '', p)
        if d and os.path.exists(f):
            try: v = (json.load(open(f)).get('export') or {}).get('cpu')
            except (OSError, ValueError, AttributeError): return None
            return float(v) if isinstance(v, (int, float)) else None
    return None

def correct(r, na_pass=False):
    if r.get('run') == RIDGEIA:
        if has_output(r): return False
        st = status_of(r.get('_dir'))
        return st is None or st in REFUSAL       # competitors have no status file: empty output is the correct answer
    ok, na = strict(r)
    return ok and (na_pass or not na)

def load(paths):
    rows = []
    for p in paths:
        try: lines = [l.rstrip('\n').split('\t') for l in open(p) if l.strip()]
        except OSError: continue
        for f in lines:
            if f[0] == 'run': continue
            r = dict(zip(COLS, f + [''] * (len(COLS) - len(f)))); r['_dir'] = os.path.dirname(p); rows.append(r)
    return rows

def oracle(rows):
    """best -c per (run, depth, seed): correct first, then fewer claims, identity*cov, lower CPU."""
    g = {}
    for r in rows: g.setdefault((r['run'], r['depth'], r['seed']), []).append(r)
    out = []
    for k, rs in g.items():
        b = max(rs, key=lambda r: (correct(r, True), not claim(r), (num(r.get('identity'), 0) * num(r.get('truth_cov'), 0)),
                                   -num(r.get('cpu_s'), 1e9)))
        b = dict(b); b['tool'] = 'oatk_oracle'; out.append(b)
    return out

def tool_key(t): return (0 if t.startswith('hifimt') else 1, ['oatk', 'oatk_c5', 'oatk_oracle', 'himt', 'pmat2', 'mitohifi',
        'hifiasm_mitom'].index(t) if t in ('oatk', 'oatk_c5', 'oatk_oracle', 'himt', 'pmat2', 'mitohifi', 'hifiasm_mitom') else 99, t)

def fmt(x, d=1): return '-' if x is None else ('%.*f' % (d, x))

def table(title, tools, depths, cell):
    s = ['### ' + title, '', '| tool | ' + ' | '.join(depths) + ' |', '|---|' + '---|' * len(depths)]
    for t in tools: s.append('| %s | %s |' % (t, ' | '.join(cell(t, d) for d in depths)))
    return s + ['']

def render(rows, oracle_rows, placeholder=None):
    allr = rows + oracle_rows
    by = {}
    for r in allr: by.setdefault((r['tool'], r['depth']), []).append(r)
    tools = sorted({r['tool'] for r in allr} | ({placeholder} if placeholder else set()), key=tool_key)
    depths = [d for d in DEPTH_ORDER if any(k[1] == d for k in by)] + sorted({k[1] for k in by} - set(DEPTH_ORDER))
    def cell_rows(t, d): return by.get((t, d), [])
    def acc(t, d):
        rs = [r for r in cell_rows(t, d) if r['run'] != RIDGEIA]
        if not rs: return '-'
        orc = t == 'oatk_oracle'
        n = sum(correct(r, orc) for r in rs)
        return '%d/%d%s' % (n, len(rs), '*' if orc and any(strict(r)[1] for r in rs) else '')
    def ridg(t, d):
        rs = [r for r in cell_rows(t, d) if r['run'] == RIDGEIA]
        return '-' if not rs else '%d/%d' % (sum(correct(r) for r in rs), len(rs))
    def claims(t, d):
        rs = cell_rows(t, d)
        return '-' if not rs else str(sum(claim(r) for r in rs))
    def cpu(t, d):
        v = [num(r.get('cpu_s')) for r in cell_rows(t, d) if num(r.get('cpu_s')) is not None]
        return fmt(statistics.median(v)) if v else '-'
    def cpu_asm(t, d):
        # assembly-only CPU = total - Mitom export CPU; same scope as oatk.sh (no gene annotation). Rows without export info are skipped.
        v = []
        for r in cell_rows(t, d):
            c, e = num(r.get('cpu_s')), export_cpu(r.get('_dir'))
            if c is not None and e is not None: v.append(c - e)
        return fmt(statistics.median(v)) if v else '-'
    def rss(t, d):
        v = [num(r.get('peak_rss_gb')) for r in cell_rows(t, d) if num(r.get('peak_rss_gb')) is not None]
        return fmt(max(v), 2) if v else '-'
    na_rows = sum(1 for r in rows if has_output(r) and strict(r)[1])
    s = ['# hifimt scorecard', '',
         'Strict correct = n_seqs=1, circular=yes, |len_err|<=10, identity>=0.998, truth_cov>=0.99, PCG=13, rRNA=2. '
         'Cells are n/total over non-Ridgeia samples (species x seeds); * = PCG/rRNA not annotated, other conditions only. '
         'CPU = user+sys s (median of the cell, all species; mtasm includes Mitom annotation); RSS = max of the cell.', '']
    s += table('1. Strictly correct (non-Ridgeia)', tools, depths, acc)
    s += table('2. Ridgeia piscesae control: correct = no output (clean/total)', tools, depths, ridg)
    s += table('3. False claims (all species, section 0 definition; hifimt must be 0)', tools, depths, claims)
    s += table('4. CPU seconds, median (total; mtasm includes Mitom annotation)', tools, depths, cpu)
    if any(cpu_asm(t, d) != '-' for t in tools for d in depths):
        s += table('4b. CPU seconds, median, assembly only (total minus Mitom export; comparable to oatk.sh, which has no gene annotation; - = not recorded)', tools, depths, cpu_asm)
    s += table('5. Peak RSS GB, max', tools, depths, rss)
    s += ['Rows with output but PCG/rRNA missing (counted as NA, not correct): %d' % na_rows, '']
    return '\n'.join(s)

def main(argv):
    root, scan, tiers, label, ph = ROOT, None, [], None, None
    a = list(argv); scan_given = False
    while a:
        k = a.pop(0)
        if k == '--root': root = a.pop(0)
        elif k == '--scan': scan = a.pop(0); scan_given = True
        elif k == '--hifimt': tiers.append(a.pop(0))
        elif k == '--label': label = a.pop(0)
        elif k == '--placeholder': ph = a.pop(0)
        else: sys.exit(__doc__)
    if not scan_given: scan = os.path.join(root, 'dev', 'scan')
    rows = load(sorted(glob.glob(os.path.join(root, 'runs', '*', '*', '*', 'metrics.tsv'))))
    for t in tiers:
        for r in load(sorted(glob.glob(os.path.join(t, '*', '*', 'metrics.tsv')))):
            if label: r['tool'] = label
            rows.append(r)
    orc = oracle(load(sorted(glob.glob(os.path.join(scan, '*', 'metrics.tsv'))))) if scan and scan != 'none' else []
    print(render(rows, orc, ph))

if __name__ == '__main__': main(sys.argv[1:])
