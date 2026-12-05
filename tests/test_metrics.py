import os, random, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'bench'))
import metrics

def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))

def test_rotated_revcomp_circle():
    random.seed(5); truth = ''.join(random.choice('ACGT') for _ in range(15000))
    asm = rc(truth[6000:] + truth[:6000])
    with tempfile.TemporaryDirectory() as d:
        open(d + '/truth.fa', 'w').write('>t\n' + truth + '\n')
        open(d + '/final_mt.fa', 'w').write('>c1 circular=yes\n' + asm + '\n')
        open(d + '/DONE', 'w').write('0')
        open(d + '/time.txt', 'w').write('\tUser time (seconds): 3.0\n\tSystem time (seconds): 1.0\n'
            '\tElapsed (wall clock) time (h:mm:ss or m:ss): 0:05.50\n\tMaximum resident set size (kbytes): 2000000\n')
        r = metrics.compute(d, d + '/truth.fa', 'X', 'T', '1', '11', annot=False)
    assert r['identity'] > 0.99 and r['truth_cov'] > 0.99 and r['circular'] == 'yes'
    assert r['n_seqs'] == 1 and abs(r['len_err']) == 0
    assert r['cpu_s'] == 4.0 and r['wall_s'] == 5.5 and r['peak_rss_gb'] == 2.0
    assert r['success'] == 0   # no annotation -> PCG missing

def test_gene_order_cyclic_and_reverse():
    a = ['A', 'B', 'C', 'D']
    assert metrics.same_order(a, ['C', 'D', 'A', 'B'])
    assert metrics.same_order(a, ['D', 'C', 'B', 'A'])
    assert not metrics.same_order(a, ['A', 'C', 'B', 'D'])
