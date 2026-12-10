import os, random, shutil, sys
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'bench'))
os.environ.setdefault('MINIMAP2', '/home/cody/miniforge3/envs/mitgard/bin/minimap2')
edlib = pytest.importorskip('edlib')
import read_adjudicate as ra
import accuracy as acc

pytestmark = pytest.mark.skipif(not (shutil.which('minimap2') or os.path.exists(os.environ['MINIMAP2'])), reason='minimap2 missing')

def rnd(n, seed): random.seed(seed); return ''.join(random.choice('ACGT') for _ in range(n))

def reads_from(seq, n, length, seed, fq):
    random.seed(seed); d = seq + seq
    with open(fq, 'a') as f:
        for i in range(n):
            s = random.randrange(len(seq)); r = d[s:s + length]
            f.write('@r%d_%d\n%s\n+\n%s\n' % (seed, i, r, 'I' * len(r)))

def fa(p, s): open(p, 'w').write('>x\n' + s + '\n'); return p

def make(tmp):
    c = rnd(6000, 21)
    c = c[:2000] + 'AAAAA' + c[2005:]               # homopolymer present in the corrected sequence
    truth = c[:2000] + 'A' + c[2000:]               # truth has an extra A
    truth = truth[:4045] + truth[4001:4045] + truth[4045:]   # and a 44 bp tandem duplication (truth coords)
    return c, truth

def test_patch_to_corrected(tmp_path):
    tmp = str(tmp_path); c, truth = make(tmp)
    assert len(truth) == len(c) + 45
    fq = tmp + '/r.fq'; reads_from(c, 30, 5000, 1, fq)
    r = ra.read_adjudicate(fa(tmp + '/t.fa', truth), [fa(tmp + '/c.fa', c)], fq, tmp + '/adj', threads=4, check=False)
    assert r['patched'] == c, (len(r['patched']), len(c))
    ev = open(tmp + '/adj.evidence.tsv').read()
    assert ev.count('cand_patched') == 2 and 'mixed_masked' not in ev
    assert open(tmp + '/adj.mask.bed').read() == ''

def test_mixed_alleles_masked(tmp_path):
    tmp = str(tmp_path); c, truth = make(tmp)
    fq = tmp + '/r.fq'; reads_from(c, 40, 5000, 2, fq); reads_from(truth, 40, 5000, 3, fq)
    r = ra.read_adjudicate(fa(tmp + '/t.fa', truth), [fa(tmp + '/c.fa', c)], fq, tmp + '/adj', threads=4, check=False)
    assert r['patched'] == truth                    # 50/50: nothing patched
    bed = [l.split('\t') for l in open(tmp + '/adj.mask.bed') if l.strip()]
    assert len(bed) == 2
    assert any(int(b[1]) <= 2005 <= int(b[2]) for b in bed) and any(int(b[1]) <= 4045 <= int(b[2]) for b in bed)

def test_accuracy_mask_column(tmp_path):
    # mask column (a-b string and bed) is read; masked bases are excluded from masked_identity
    base = str(tmp_path)
    t = rnd(16000, 11)
    cand = t[:8000] + 'ACGT' * 5 + t[8000:]        # 20 bp insertion in the candidate
    os.makedirs(base + '/truth'); open(base + '/truth/R1.fa', 'w').write('>t\n' + t + '\n')
    open(base + '/truth/m.bed', 'w').write('t\t7990\t8010\tx\n')
    def row(maskcol):
        tt = base + '/truth/tt.tsv'
        open(tt, 'w').write('run\tspecies\ttruth_source\taccession\tlength\ttopology\tmask\nR1\tX_y\tread_adjudicated\tACC1\t16000\tcircular\t%s\n' % maskcol)
        return acc.read_truth(tt)['R1']
    os.makedirs(base + '/runs/tool/R1')
    open(base + '/runs/tool/R1/final_mt.fa', 'w').write('>c circular=yes\n' + cand + '\n')
    fake = lambda seq, cd, an: (13, 2, ['COX1', 'rrnL'])
    r0 = acc.score('R1', 'tool', base + '/runs/tool', row(''), base + '/runs', base + '/w', annot_fn=fake)
    for spec in ('7990-8010', 'm.bed'):
        r1 = acc.score('R1', 'tool', base + '/runs/tool', row(spec), base + '/runs', base + '/w', annot_fn=fake)
        assert r1['masked_identity'] >= r0['masked_identity']
        assert r1['masked_identity'] == 1.0 and 'read_adj:ACC1' in r1['note'], r1
    assert acc.load_mask('1-3;10-12', base) == {1, 2, 10, 11}


# ---- mask allele-length range (q05-q95 of read alleles between the mask's unique flanks) ------------------------------------------------
def test_mask_len_range_and_table(tmp_path):
    tmp = str(tmp_path)
    L, R = rnd(3000, 41), rnd(3000, 42)
    truth = L + 'AT' * 200 + R                       # mask 2990-3410
    fq = tmp + '/r.fq'
    for k, n in ((180, 10), (200, 30), (220, 10)):   # allele lengths 360 / 400 / 440 (+20 flank margin)
        reads_from(L[1000:] + 'AT' * k + R[:2000], n, 4400 + 2 * k - 200, 50 + k, fq)
    rng = ra.mask_len_range(truth, [(2990, 3410)], fq)
    assert rng is not None and rng[0] is not None
    d = rng[0]
    assert d['n'] >= 30 and d['min'] <= d['q05'] <= d['median'] <= d['q95'] <= d['max']
    assert 370 <= d['q05'] <= 400 <= d['q95'] <= 460 and d['median'] == 420, d
    # too few reads -> None
    one = tmp + '/one.fq'; open(one, 'w').write(''.join(open(fq).readlines()[:8]))
    assert ra.mask_len_range(truth, [(2990, 3410)], one)[0] is None
    # truth table update: new columns appended, only the run's row set, comments kept
    tt = tmp + '/tt.tsv'
    open(tt, 'w').write('# c\nrun\tlength\nA\t1\nB\t2\n')
    lo, hi = ra.mask_len_cols(rng); ra.update_table(tt, 'B', {'mask_len_lo': lo, 'mask_len_hi': hi})
    lines = open(tt).read().splitlines()
    assert lines[0] == '# c' and lines[1] == 'run\tlength\tmask_len_lo\tmask_len_hi'
    assert lines[2] == 'A\t1\t\t' and lines[3] == 'B\t2\t%d\t%d' % (d['q05'], d['q95'])
    with pytest.raises(Exception): ra.update_table(tt, 'Z', {'mask_len_lo': '1'})

def test_mask_len_only_cli(tmp_path):
    import subprocess
    tmp = str(tmp_path)
    L, R = rnd(3000, 41), rnd(3000, 42)
    truth = L + 'AT' * 200 + R
    fq = tmp + '/r.fq'; reads_from(L[1000:] + 'AT' * 200 + R[:2000], 30, 4400, 9, fq)
    fa(tmp + '/adj.fa', truth); open(tmp + '/adj.mask.bed', 'w').write('x\t2990\t3410\thet\n')
    tt = tmp + '/tt.tsv'; open(tt, 'w').write('run\tmask\nR1\tadj.mask.bed\n')
    p = subprocess.run([sys.executable, os.path.join(os.path.dirname(__file__), '..', 'bench', 'read_adjudicate.py'), '--mask-len-only',
                        '--out', tmp + '/adj', '--reads', fq, '--table', tt, '--run', 'R1'], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    ml = [l.split('\t') for l in open(tmp + '/adj.mask_len.tsv').read().splitlines()]
    assert ml[0][:4] == ['chrom', 'start', 'end', 'mask_len'] and ml[1][3] == '420' and ml[1][7] == '420'
    row = open(tt).read().splitlines()[1].split('\t')
    assert row[2:] == ['420', '420']
    t = acc.read_truth(tt)['R1']
    assert acc.load_mask_len(t, 1) == [(420, 420)]
