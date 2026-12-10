#!/usr/bin/env python3
"""Strict accuracy scoring of mt assemblies per tool x run (PLAN_beat_himt_20261209 section 4).

usage: accuracy.py --runs-dir RUNS --tools himt,oatk,mtasm_new=../runs_regress/repeatspan2 --truth truth_table.tsv --out accuracy_report.tsv
                   [--runs R1,R2] [--annotate] [--workdir DIR]

Layout per tool: RUNS/<tool>/<run>/final_mt.fa  (fallback: <run>/work/out/*_mt_circles.fasta + *_mt_linear*.fasta, mtasm native).
"name=path" gives the tool a label and a directory (relative to --runs-dir or absolute).
status_self comes from status.json (run dir or work/out) when present, else 'complete' iff the main record says circular=yes.

truth_table.tsv columns: run species truth_source accession length topology [fasta]
  truth_source: same_species (tier 1) | read_adjudicated (2) | consensus (3) | himt (4) | none / absent_in_run (no target mt in this run:
  no output or foreign_only passes, any mt output is a false positive / S-taxon failure).
  mask (optional): regions of the truth excluded from masked_identity (heteroplasmic / read-unresolvable), as a BED path (relative to the
  table directory) or "a-b;c-d" (0-based half-open positions of the truth fasta), unioned with the sdust mask; bench/read_adjudicate.py
  writes <prefix>.fa + <prefix>.mask.bed for truth_source=read_adjudicated rows.
  mask_len_lo / mask_len_hi (optional, read_adjudicated rows with a mask): admissible length of the assembly's segment for each mask region
  (';' per BED region, in BED order) = q05 / q95 of the allele lengths of reads spanning the region's unique flanks; written by
  bench/read_adjudicate.py --table TSV --run RUN (or --mask-len-only for an existing truth).
  fasta (optional): truth sequence, relative to the table directory; default <table dir>/<run>.fa; tier 4 (himt) with no fasta uses the
  himt main sequence of RUNS/himt/<run>.
  topology: circular | linear.

Criteria (all must hold for strict_pass): S-id (nt_identity>=0.995 and masked identity>=0.999), S-cov (ref_cov, cand_cov>=0.99),
S-len (|len_delta|<=max(30, 0.5% truth)), S-gap (max_unaligned<=100), S-topo, S-order, S-genes, S-taxon, S-clean.
Masked read_adjudicated truths (truth_source=read_adjudicated with a non-empty mask; all tools alike): the masked regions are heteroplasmic, so
 S-id uses id_outmask (identity of the columns outside the truth mask only; sdust regions are NOT excluded there) instead of nt_identity:
 id_outmask>=0.995 and masked identity>=0.999. S-len: the assembly segment of each mask region is the sequence between the region's 60-bp unique
 truth flanks (mask_seg_len); len_delta_outmask = (assembly - segments) - (truth - mask) must satisfy the usual tolerance, and every segment must lie
 in [mask_len_lo, mask_len_hi] (mask_len_range; NA when the columns are absent, False when a flank is not found). nt_identity / len_delta stay
 the unmasked values for reference.
Values are True/False/NA. NA = could not be evaluated (no annotation: run with --annotate or give a cached Mitom annotation; no sdust/dustmasker
for the masked identity). strict_pass = False if any criterion is False, NA if none is False but some are NA, True otherwise.
Masking of low complexity uses sdust (or dustmasker) on the truth; TRF is not used (not installed)."""
import argparse, glob, json, os, re, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))   # repo root -> mtasm
sys.path.insert(0, HERE)                     # bench/ -> metrics

_MITGARD = '/home/cody/miniforge3/envs/mitgard/bin'
if 'MINIMAP2' not in os.environ and not shutil.which('minimap2') and os.path.exists(_MITGARD + '/minimap2'):
    os.environ['MINIMAP2'] = _MITGARD + '/minimap2'

from mtasm.qc import refcmp   # noqa: E402
from mtasm.core.itr import itr_extent   # noqa: E402

COLS = ('run tool truth_tier status_self circular_self S-id S-cov S-len S-gap S-topo S-order S-genes S-taxon S-clean strict_pass '
        'nt_identity len_delta cpu_s masked_identity ref_cov cand_cov max_unaligned main_seq n_records itr5 itr3 itr_id note '
        'id_outmask len_delta_outmask mask_seg_len mask_len_range').split()
CRIT = ['S-id', 'S-cov', 'S-len', 'S-gap', 'S-topo', 'S-order', 'S-genes', 'S-taxon', 'S-clean']
TIER = {'same_species': 1, 'read_adjudicated': 2, 'consensus': 3, 'himt': 4, 'none': 0, 'absent_in_run': 0}
NO_TARGET = ('none', 'absent_in_run')
PARTIAL_MARK = re.compile(r'partial|second|secondary|extra_molecule', re.I)
NA = 'NA'

def rc(s):
    return s[::-1].translate(str.maketrans('ACGTacgtN', 'TGCAtgcaN'))

def read_records(path):
    """[(name, header, seq)] in file order; empty list when the file is missing."""
    out = []; n = h = None; buf = []
    if not path or not os.path.exists(path): return out
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('>'):
            if n is not None and buf: out.append((n, h, ''.join(buf).upper()))
            h = l[1:]; n = h.split()[0] if h.split() else ''; buf = []
        elif n is not None: buf.append(l.strip())
    if n is not None and buf: out.append((n, h, ''.join(buf).upper()))
    return out

# ---- candidate vs truth ---------------------------------------------------------------------------------------------------------------
def _quality(c):
    return (c['ref_cov'] * c['cand_cov'], c['nt_identity'])

def compare_both(cand, ref, tmp):
    """refcmp.compare of cand and of its reverse complement; the better one wins. Returns (stats, oriented cand)."""
    a = refcmp.compare(cand, ref, tmp); b = refcmp.compare(rc(cand), ref, tmp)
    return (a, cand) if _quality(a) >= _quality(b) else (b, rc(cand))

def pick_main(records, truth, tmp):
    """record index with the best ref_cov*cand_cov against the truth (garbage contigs and partial pieces lose); stats and oriented seq."""
    best = None
    for i, (n, h, s) in enumerate(records):
        st, o = compare_both(s, truth, tmp)
        key = (_quality(st), len(s))
        if best is None or key > best[0]: best = (key, i, st, o)
    return best[1], best[2], best[3]

def low_complexity_mask(seq, tmp):
    """set of 0-based positions masked by sdust (-w 64 -t 20); falls back to dustmasker; None when neither is installed."""
    fa = os.path.join(tmp, 'mask_in.fa'); open(fa, 'w').write('>t\n' + seq + '\n')
    sd = shutil.which('sdust') or (os.path.exists(_MITGARD + '/sdust') and _MITGARD + '/sdust')
    pos = set()
    if sd:
        out = subprocess.run([sd, fa], capture_output=True, text=True).stdout
        for l in out.splitlines():
            p = l.split('\t')
            if len(p) >= 3: pos.update(range(int(p[1]), int(p[2])))
        return pos
    dm = shutil.which('dustmasker') or '/home/cody/mybiosofts/NCBI/blast/bin/dustmasker'
    if os.path.exists(dm):
        out = subprocess.run([dm, '-in', fa, '-outfmt', 'interval'], capture_output=True, text=True).stdout
        for l in out.splitlines():
            m = re.match(r'(\d+)\s*-\s*(\d+)', l.strip())
            if m: pos.update(range(int(m.group(1)), int(m.group(2)) + 1))
        return pos
    return None

def masked_identity(cand, ref, mask, tmp, min_block=200):
    """identity of cand vs ref+ref (asm20) counting only columns whose reference position is outside mask (set of positions in ref).
    Columns = matches + mismatches + inserted bases + deleted bases. None when there is no alignment or mask is None."""
    if mask is None: return None
    rl = len(ref)
    t2 = os.path.join(tmp, 'mref2.fa'); q = os.path.join(tmp, 'mcand.fa')
    open(t2, 'w').write('>r\n' + ref + ref + '\n'); open(q, 'w').write('>c\n' + cand + '\n')
    out = subprocess.run([refcmp._mm(), '-c', '--cs', '-x', 'asm20', '--secondary=no', t2, q], capture_output=True, text=True).stdout
    match = cols = 0
    for l in out.splitlines():
        p = l.split('\t')
        if int(p[10]) < min_block: continue
        cs = next((x[5:] for x in p[12:] if x.startswith('cs:Z:')), None)
        if cs is None: continue
        r = int(p[7])
        for m in re.finditer(r':(\d+)|\*([a-z])([a-z])|\+([a-z]+)|-([a-z]+)', cs):
            if m.group(1):
                n = int(m.group(1))
                for i in range(n):
                    if (r + i) % rl not in mask: match += 1; cols += 1
                r += n
            elif m.group(2):
                if r % rl not in mask: cols += 1
                r += 1
            elif m.group(4):
                if r % rl not in mask: cols += len(m.group(4))
            else:
                for i in range(len(m.group(5))):
                    if (r + i) % rl not in mask: cols += 1
                r += len(m.group(5))
    return match / cols if cols else None

def itr_info(seq):
    """(len5, len3, identity) of the terminal inverted repeat: mtasm.core.itr.itr_extent, the one definition shared with the P2 linear
    solver and circ.linear_class (PLAN_beat_himt 8.3: end-anchored banded gapped alignment; the old ungapped 5 % scan stopped at a
    1 bp G-homopolymer indel and reported 257 bp for an 891 bp ITR)."""
    return itr_extent(seq)

def itr_len(seq):
    """5' ITR length (len5 of itr_extent); 0 if none."""
    return itr_info(seq)[0]

def _no_trna(order):
    """gene order without tRNAs (Mitom names start with TRN after upper-casing). tRNA calls are unstable (e.g. a spurious trnV inside
    rrnL); tRNA presence is judged by S-genes, order only over PCG + rRNA (Opus decision 2026-12-10, same for every tool)."""
    return [g for g in (order or []) if not str(g).upper().startswith('TRN')]

def order_equal(a, b, linear):
    """gene order comparison over PCG + rRNA only (tRNAs dropped): cyclic and strand-insensitive for circles (refcmp.same_order);
    exact or reversed for linear molecules."""
    a, b = _no_trna(a), _no_trna(b)
    if linear:
        return bool(a) and bool(b) and (a == b or a == b[::-1])
    return refcmp.same_order(a, b)

# ---- annotation -----------------------------------------------------------------------------------------------------------------------
def annotation_for(seq, cache_dir, annotate):
    """(PCG, rRNA, gene_order) for a sequence via Mitom (bench/metrics.annotate, genetic code 5, cached in cache_dir); None when
    there is no cached annotation and annotate is False. Callers can replace this with any function(seq, cache_dir, annotate)."""
    import metrics
    summ = os.path.join(cache_dir, 'annotation-summary.tsv')
    if not os.path.exists(summ) and not annotate: return None
    fa = os.path.join(cache_dir, 'in.fa')
    if not os.path.exists(summ):
        os.makedirs(cache_dir, exist_ok=True)
        open(fa, 'w').write('>q\n' + seq + '\n')
    a = metrics.annotate(fa, cache_dir)
    return None if a is None else (a[0], a[1], a[3])

# ---- tool output discovery ------------------------------------------------------------------------------------------------------------
def parse_tools(spec, runs_dir):
    out = []
    for t in spec.split(','):
        t = t.strip()
        if not t: continue
        name, _, p = t.partition('=')
        p = p or name
        out.append((name, p if os.path.isabs(p) else os.path.normpath(os.path.join(runs_dir, p))))
    return out

def find_outputs(rundir):
    """(fasta paths used, status dict or None). final_mt.fa first; else mtasm native exports."""
    fa = os.path.join(rundir, 'final_mt.fa')
    paths = [fa] if os.path.exists(fa) else sorted(glob.glob(os.path.join(rundir, 'work', 'out', '*_mt_circles.fasta'))
                                                   + glob.glob(os.path.join(rundir, 'work', 'out', '*_mt_linear*.fasta')))
    st = None
    for sj in (os.path.join(rundir, 'status.json'), os.path.join(rundir, 'work', 'out', 'status.json')):
        if os.path.exists(sj):
            try: st = json.load(open(sj)); break
            except Exception: pass
    return paths, st

def cpu_seconds(rundir):
    import metrics
    for tf in (os.path.join(rundir, 'time.txt'), os.path.join(rundir, 'work', 'time.txt')):
        if os.path.exists(tf):
            v = metrics.parse_time(tf).get('cpu_s', '')
            if v != '': return v
    return NA

def circular_flag(header, path=''):
    m = re.search(r'circular=(\w+)', header or '')
    if m: return m.group(1).lower()
    if 'mt_linear' in os.path.basename(path): return 'no'
    return NA

# ---- truth table ----------------------------------------------------------------------------------------------------------------------
def read_truth(path):
    rows = {}; base = os.path.dirname(os.path.abspath(path))
    lines = [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]
    hdr = lines[0]
    for l in lines[1:]:
        r = dict(zip(hdr, l + [''] * (len(hdr) - len(l))))
        r['_dir'] = base
        rows[r['run']] = r
    return rows

def load_mask_regions(spec, base_dir):
    """[(a, b), ...] 0-based half-open truth intervals from the truth-table mask column (BED path relative to the table dir, or "a-b;c-d"),
    in the given order."""
    spec = (spec or '').strip(); out = []
    if not spec or spec in ('NA', '-'): return out
    if re.fullmatch(r'\s*\d+\s*-\s*\d+\s*(;\s*\d+\s*-\s*\d+\s*)*;?', spec):
        for part in spec.split(';'):
            if part.strip():
                a, b = part.split('-'); out.append((int(a), int(b)))
        return out
    p = spec if os.path.isabs(spec) else os.path.join(base_dir, spec)
    if os.path.exists(p):
        for l in open(p):
            f = l.split('\t') if '\t' in l else l.split()
            if len(f) >= 3 and not l.startswith(('#', 'track')): out.append((int(f[1]), int(f[2])))
    return out

def load_mask(spec, base_dir):
    """set of 0-based truth positions from the truth-table mask column: BED path (relative to the table dir) or "a-b;c-d" (0-based half-open)."""
    pos = set()
    for a, b in load_mask_regions(spec, base_dir): pos.update(range(a, b))
    return pos

def load_mask_len(row, n):
    """[(lo, hi) or None] per mask region from the mask_len_lo / mask_len_hi columns (';' per region); None when absent or not n values."""
    lo = (row.get('mask_len_lo') or '').strip(); hi = (row.get('mask_len_hi') or '').strip()
    if not lo or not hi: return None
    lo, hi = lo.split(';'), hi.split(';')
    if len(lo) != n or len(hi) != n: return None
    return [(int(a), int(b)) if a.strip().isdigit() and b.strip().isdigit() else None for a, b in zip(lo, hi)]

def mask_segments(cand, truth, regions, linear):
    """length of the candidate between the unique flanks of each truth mask region; None where a flank is missing. Both strands are tried
    (pick_main's 'oriented' is not guaranteed to be on the truth strand: refcmp aligns both strands, so a tie keeps the input strand);
    the strand with more regions found wins."""
    from read_adjudicate import mask_flanks, flank_segment_len
    best = None
    for c in (cand, rc(cand)):
        s = c if linear else c + c
        out = []
        for a, b in regions:
            lf, rf = mask_flanks(truth, a, b)
            out.append(flank_segment_len(s, lf, rf, max_len=max(5000, 4 * (b - a))))
        if best is None or sum(x is not None for x in out) > sum(x is not None for x in best): best = out
    return best

def load_truth_seq(row, runs_dir):
    """(seq or None, topology, mask) from a truth row; mask = set of excluded 0-based truth positions (from the optional mask column)."""
    src = row.get('truth_source', ''); topo = (row.get('topology') or 'circular').lower()
    if src in NO_TARGET: return None, topo, set()
    fa = row.get('fasta') or ''
    fa = fa if os.path.isabs(fa) else os.path.join(row['_dir'], fa or row['run'] + '.fa')
    mask = load_mask(row.get('mask'), row['_dir'])
    recs = read_records(fa)
    if recs: return max(recs, key=lambda x: len(x[2]))[2], topo, mask
    if src == 'himt':
        recs = read_records(os.path.join(runs_dir, 'himt', row['run'], 'final_mt.fa'))
        circ = [x for x in recs if circular_flag(x[1]) == 'yes'] or recs
        if circ: return max(circ, key=lambda x: len(x[2]))[2], topo, mask
    return None, topo, mask

# ---- scoring one tool x run -----------------------------------------------------------------------------------------------------------
def tf(x):
    return NA if x is None else bool(x)

def score(run, tool, tooldir, trow, runs_dir, workdir, annotate=False, annot_fn=None, mask_fn=None):
    annot_fn = annot_fn or annotation_for; mask_fn = mask_fn or low_complexity_mask
    row = dict.fromkeys(COLS, NA); row.update(run=run, tool=tool, note='')
    src = trow['truth_source'] if trow else ''
    row['truth_tier'] = TIER.get(src, NA) if trow else NA
    rundir = os.path.join(tooldir, run)
    paths, st = find_outputs(rundir)
    recs = []; src_of = []
    for p in paths:
        for r in read_records(p): recs.append(r); src_of.append(p)
    row['n_records'] = len(recs); row['cpu_s'] = cpu_seconds(rundir)
    foreign_status = bool(st) and st.get('status') == 'foreign_only'
    if foreign_status: recs, src_of = [], []; row['n_records'] = 0
    if not os.path.isdir(rundir): row['note'] = 'no_run_dir'
    truth, topo, user_mask = (None, 'circular', set())
    if trow: truth, topo, user_mask = load_truth_seq(trow, runs_dir)
    if trow and src == 'read_adjudicated': row['note'] = (row['note'] + ' read_adj:' + (trow.get('accession') or '')).strip()
    # status / circularity (self-reported)
    if st and st.get('status'): row['status_self'] = st['status']
    if recs:
        main_i = max(range(len(recs)), key=lambda i: len(recs[i][2]))   # provisional (no truth): longest
    else: main_i = None
    # no target mt (Ridgeia type)
    if src in NO_TARGET:
        if recs:
            row['circular_self'] = circular_flag(recs[main_i][1], src_of[main_i])
            if row['status_self'] == NA: row['status_self'] = 'complete' if row['circular_self'] == 'yes' else 'output'
        elif row['status_self'] == NA: row['status_self'] = 'no_output'
        if recs:
            row['S-taxon'] = False; row['strict_pass'] = False; row['note'] = 'false_positive: output where no target mt exists'
            row['main_seq'] = recs[main_i][0]
        else:
            row['S-taxon'] = True; row['strict_pass'] = True; row['note'] = 'correctly no output'
        return row
    if not trow or truth is None:
        row['note'] = (row['note'] + ' no_truth').strip()
        if recs: row['circular_self'] = circular_flag(recs[main_i][1], src_of[main_i])
        return row
    if not recs:
        if row['status_self'] == NA: row['status_self'] = 'no_output'
        row['S-taxon'] = True
        row['strict_pass'] = False; row['note'] = (row['note'] + ' no_output').strip()
        for c in CRIT:
            if row[c] == NA and c != 'S-taxon': row[c] = False
        return row
    os.makedirs(workdir, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='acc_', dir=workdir) as tmp:
        mi, cmp_, oriented = pick_main(recs, truth, tmp)
        name, hdr, seq = recs[mi]
        row['main_seq'] = name
        row['circular_self'] = circular_flag(hdr, src_of[mi])
        if row['status_self'] == NA: row['status_self'] = 'complete' if row['circular_self'] == 'yes' else 'output'
        row['nt_identity'] = round(cmp_['nt_identity'], 5); row['len_delta'] = cmp_['len_delta']
        row['ref_cov'] = round(cmp_['ref_cov'], 4); row['cand_cov'] = round(cmp_['cand_cov'], 4)
        row['max_unaligned'] = cmp_['max_unaligned']
        mask = mask_fn(truth, tmp)
        if mask is not None and user_mask: mask = set(mask) | user_mask
        mid = masked_identity(oriented, truth, mask, tmp)
        row['masked_identity'] = NA if mid is None else round(mid, 5)
        # S-id
        if mid is None: row['S-id'] = NA if cmp_['nt_identity'] >= 0.995 else False
        else: row['S-id'] = cmp_['nt_identity'] >= 0.995 and mid >= 0.999
        row['S-cov'] = cmp_['ref_cov'] >= 0.99 and cmp_['cand_cov'] >= 0.99
        row['S-len'] = abs(cmp_['len_delta']) <= max(30, 0.005 * len(truth))
        # masked read_adjudicated truth: S-id / S-len outside the (heteroplasmic) mask, mask segments within the read allele-length range
        regions = [(a, b) for a, b in load_mask_regions(trow.get('mask'), trow['_dir']) if b > a] if src == 'read_adjudicated' else []
        if regions:
            regset = set(); [regset.update(range(a, b)) for a, b in regions]
            iout = masked_identity(oriented, truth, regset, tmp)
            row['id_outmask'] = NA if iout is None else round(iout, 5)
            if iout is None: row['S-id'] = False
            elif mid is None: row['S-id'] = NA if iout >= 0.995 else False
            else: row['S-id'] = iout >= 0.995 and mid >= 0.999
            segs = mask_segments(oriented, truth, regions, topo == 'linear')
            rng = load_mask_len(trow, len(regions))
            row['mask_seg_len'] = ';'.join(NA if s is None else str(s) for s in segs)
            row['mask_len_range'] = NA if rng is None else ';'.join(NA if r is None else '%d-%d' % r for r in rng)
            if any(s is None for s in segs):
                row['S-len'] = False; row['note'] = (row['note'] + ' mask_flank_missing').strip()
            else:
                d = (len(oriented) - sum(segs)) - (len(truth) - sum(b - a for a, b in regions))
                row['len_delta_outmask'] = d
                len_ok = abs(d) <= max(30, 0.005 * len(truth))
                if rng is None or any(r is None for r in rng): in_rng = None
                else: in_rng = all(lo <= s <= hi for s, (lo, hi) in zip(segs, rng))
                row['S-len'] = False if (not len_ok or in_rng is False) else (NA if in_rng is None else True)
        row['S-gap'] = cmp_['max_unaligned'] <= 100
        # S-topo
        cand_circ = row['circular_self']
        if topo == 'linear':
            (ti, _, _), (ci, c3, cid) = itr_info(truth), itr_info(seq)
            row['itr5'], row['itr3'], row['itr_id'] = ci, c3, cid
            row['S-topo'] = (cand_circ == 'no' and ti > 0 and ci > 0 and abs(ci - ti) <= max(25, 0.03 * ti) and cid >= 0.98)
        else:
            row['S-topo'] = NA if cand_circ == NA else (cand_circ == 'yes')
        # S-taxon: the main molecule must be the same thing as the truth
        row['S-taxon'] = cmp_['ref_cov'] >= 0.5 or cmp_['cand_cov'] >= 0.5
        # S-clean: nothing but the main molecule and explicitly partial / second molecules
        row['S-clean'] = all(PARTIAL_MARK.search(h or '') for i, (n, h, s) in enumerate(recs) if i != mi)
        if not row['S-clean']: row['note'] = (row['note'] + ' extra_records').strip()
        # S-order / S-genes (Mitom annotation of both, cache beside the run output and the truth)
        a_c = annot_fn(oriented, os.path.join(workdir, 'annot', tool, run), annotate)
        a_t = annot_fn(truth, os.path.join(workdir, 'annot', 'truth', run), annotate)
        if a_c is None or a_t is None:
            row['S-order'] = row['S-genes'] = NA
            row['note'] = (row['note'] + ' no_annotation').strip()
        else:
            row['S-order'] = order_equal(a_c[2], a_t[2], topo == 'linear')
            row['S-genes'] = a_c[0] >= a_t[0] and a_c[1] >= a_t[1]
    for c in CRIT:
        if isinstance(row[c], bool): continue
        if row[c] != NA: row[c] = tf(row[c])
    vals = [row[c] for c in CRIT]
    row['strict_pass'] = False if any(v is False for v in vals) else (NA if any(v == NA for v in vals) else True)
    return row

def summarize(rows):
    """per tool: n runs, completion rate (self-reported complete AND circular or linear molecule), strict pass, false positives."""
    out = {}
    for r in rows:
        s = out.setdefault(r['tool'], dict(n=0, complete=0, strict=0, strict_na=0, false_pos=0))
        s['n'] += 1
        if r['status_self'] == 'complete' and r['circular_self'] in ('yes', 'no'): s['complete'] += 1   # self-reported, includes false positives
        if r['truth_tier'] == 0:
            if r['strict_pass'] is False: s['false_pos'] += 1
            continue
        if r['strict_pass'] is True: s['strict'] += 1
        elif r['strict_pass'] == NA: s['strict_na'] += 1
    return out

def fmt(v):
    return ('True' if v else 'False') if isinstance(v, bool) else str(v)

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--runs-dir', required=True); ap.add_argument('--tools', required=True)
    ap.add_argument('--truth', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--runs', default=''); ap.add_argument('--annotate', action='store_true', help='run Mitom for missing annotations')
    ap.add_argument('--workdir', default='')
    a = ap.parse_args(argv)
    truth = read_truth(a.truth)
    runs = [r for r in a.runs.split(',') if r] or list(truth)
    workdir = a.workdir or os.path.join(os.path.dirname(os.path.abspath(a.out)), 'accuracy_work')
    rows = []
    for run in runs:
        for tool, tdir in parse_tools(a.tools, a.runs_dir):
            rows.append(score(run, tool, tdir, truth.get(run), a.runs_dir, workdir, annotate=a.annotate))
            print(run, tool, rows[-1]['strict_pass'], rows[-1]['nt_identity'], file=sys.stderr)
    with open(a.out, 'w') as f:
        f.write('\t'.join(COLS) + '\n')
        for r in rows: f.write('\t'.join(fmt(r[c]) for c in COLS) + '\n')
    summ = summarize(rows)
    sp = os.path.splitext(a.out)[0] + '_summary.tsv'
    with open(sp, 'w') as f:
        f.write('tool\tn_runs\tcomplete\tstrict_pass\tstrict_NA\tfalse_positives\n')
        for t, s in summ.items(): f.write('%s\t%d\t%d\t%d\t%d\t%d\n' % (t, s['n'], s['complete'], s['strict'], s['strict_na'], s['false_pos']))
    print(open(sp).read())

if __name__ == '__main__':
    main()
