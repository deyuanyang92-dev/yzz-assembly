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
