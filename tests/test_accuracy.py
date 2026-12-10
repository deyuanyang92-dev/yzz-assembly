import os, random, shutil, sys, tempfile
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'bench'))
os.environ.setdefault('MINIMAP2', '/home/cody/miniforge3/envs/mitgard/bin/minimap2')
import accuracy as acc

pytestmark = pytest.mark.skipif(not (shutil.which('minimap2') or os.path.exists(os.environ['MINIMAP2'])), reason='minimap2 missing')
ORDER = ['COX1', 'COX2', 'ATP6', 'ND1', 'rrnL', 'rrnS']

def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
def rnd(n, seed): random.seed(seed); return ''.join(random.choice('ACGT') for _ in range(n))

def fake_annot(seq, cache_dir, annotate):
    """annotation stand-in: any sequence of the truth family has the full gene set; foreign / truncated ones are decided by caller"""
    return (13, 2, ORDER)

def build(tmp, truth, cands, tool='tool', run='R1', source='same_species', topo='circular', extra_truth=None):
    """cands: list of (header, seq). returns (truth table path, runs dir)"""
    os.makedirs(tmp + '/truth', exist_ok=True)
    open(tmp + '/truth/%s.fa' % run, 'w').write('>t\n' + (truth or '') + '\n')
    tt = tmp + '/truth/truth_table.tsv'
    open(tt, 'w').write('run\tspecies\ttruth_source\taccession\tlength\ttopology\n%s\tX_y\t%s\tNC_1\t%d\t%s\n'
                        % (run, source, len(truth or ''), topo))
    od = tmp + '/runs/%s/%s' % (tool, run); os.makedirs(od)
    if cands is not None:
        with open(od + '/final_mt.fa', 'w') as f:
            for h, s in cands: f.write('>' + h + '\n' + s + '\n')
    return tt, tmp + '/runs'

def run_score(tmp, truth, cands, **kw):
    tt, rd = build(tmp, truth, cands, **kw)
    trow = acc.read_truth(tt)['R1']
    return acc.score('R1', 'tool', rd + '/tool', trow, rd, tmp + '/work', annot_fn=fake_annot)

@pytest.fixture
def truth(): return rnd(16000, 11)

def test_start_rotation_passes(tmp_path, truth):
    r = run_score(str(tmp_path), truth, [('c1 circular=yes', truth[6000:] + truth[:6000])])
    assert r['strict_pass'] is True, r
    assert r['nt_identity'] >= 0.999 and r['len_delta'] == 0 and r['truth_tier'] == 1 and r['status_self'] == 'complete'

def test_reverse_complement_passes(tmp_path, truth):
    r = run_score(str(tmp_path), truth, [('c1 circular=yes', rc(truth[3000:] + truth[:3000]))])
    assert r['strict_pass'] is True, r
    assert r['S-id'] is True and r['S-cov'] is True

def test_truncated_300_fails(tmp_path, truth):
    r = run_score(str(tmp_path), truth, [('c1 circular=yes', truth[300:])])
    assert r['strict_pass'] is False
    assert r['S-len'] is False and r['S-cov'] is False and r['len_delta'] == -300

def test_foreign_sequence(tmp_path, truth):
    foreign = rnd(16000, 99)
    # foreign only: output is not the target
    r = run_score(str(tmp_path / 'a'), truth, [('f1 circular=yes', foreign)])
    assert r['strict_pass'] is False and r['S-taxon'] is False
    # target + foreign extra record: S-clean fails, partial-marked extra is allowed
    r = run_score(str(tmp_path / 'b'), truth, [('c1 circular=yes', truth), ('junk circular=no', foreign[:5000])])
    assert r['S-clean'] is False and r['strict_pass'] is False and r['main_seq'] == 'c1'
    r = run_score(str(tmp_path / 'c'), truth, [('c1 circular=yes', truth), ('p1 partial circular=no', foreign[:5000])])
    assert r['S-clean'] is True and r['strict_pass'] is True

def test_no_target_truth(tmp_path, truth):
    r = run_score(str(tmp_path / 'a'), '', [('f1 circular=yes', rnd(18000, 5))], source='none')
    assert r['strict_pass'] is False and r['S-taxon'] is False and r['truth_tier'] == 0
    r = run_score(str(tmp_path / 'b'), '', None, source='none')
    assert r['strict_pass'] is True and r['status_self'] == 'no_output'

def test_absent_in_run_truth(tmp_path):
    r = run_score(str(tmp_path / 'a'), '', [('f1 circular=yes', rnd(18000, 5))], source='absent_in_run', topo='NA')
    assert r['strict_pass'] is False and r['S-taxon'] is False and r['truth_tier'] == 0
    r = run_score(str(tmp_path / 'b'), '', None, source='absent_in_run', topo='NA')
    assert r['strict_pass'] is True and r['truth_tier'] == 0

def test_circular_flag_must_match_truth(tmp_path, truth):
    r = run_score(str(tmp_path), truth, [('c1 circular=no', truth)])
    assert r['S-topo'] is False and r['strict_pass'] is False

def test_masked_identity_ignores_tandem_repeat_indels(tmp_path):
    random.seed(3)
    left = rnd(7000, 1); right = rnd(7000, 2)
    truth = left + 'TA' * 400 + right
    cand = left + 'TA' * 397 + right          # 6 bp deleted, all inside the TA tandem
    tmp = str(tmp_path)
    r = run_score(tmp, truth, [('c1 circular=yes', cand)])
    assert r['len_delta'] == -6 and r['S-len'] is True
    assert r['masked_identity'] != 'NA' and r['masked_identity'] >= 0.999
    assert r['S-id'] is True and r['strict_pass'] is True, r

def test_itr_and_order():
    core = rnd(9000, 4); itr = rnd(700, 6)
    lin = itr + core + rc(itr)
    assert 650 <= acc.itr_len(lin) <= 760 and acc.itr_len(core) == 0
    assert acc.order_equal(ORDER, ORDER[2:] + ORDER[:2], False)
    assert not acc.order_equal(ORDER, ORDER[2:] + ORDER[:2], True)
    assert acc.order_equal(ORDER, ORDER[::-1], True)

def test_order_ignores_trna():
    a = ['COX1', 'COX2', 'rrnS', 'TRNV', 'rrnL', 'ND1']
    b = ['COX1', 'COX2', 'rrnS', 'rrnL', 'ND1']
    assert acc.order_equal(a, b, False) and acc.order_equal(a, b, True)
    assert not acc.order_equal(b, ['COX2', 'COX1', 'rrnS', 'rrnL', 'ND1'], True)

def test_linear_truth(tmp_path):
    core = rnd(9000, 4); itr = rnd(700, 6)
    truth = itr + core + rc(itr)
    r = run_score(str(tmp_path / 'a'), truth, [('l1 circular=no', truth)], topo='linear')
    assert r['S-topo'] is True and r['strict_pass'] is True, r
    # circular claim for a linear truth fails; so does a candidate without ITR
    r = run_score(str(tmp_path / 'b'), truth, [('c circular=yes', truth)], topo='linear')
    assert r['S-topo'] is False
    r = run_score(str(tmp_path / 'c'), truth, [('l circular=no', itr + core + rnd(700, 8))], topo='linear')
    assert r['S-topo'] is False

def test_cli_and_summary(tmp_path, truth):
    tmp = str(tmp_path)
    tt, rd = build(tmp, truth, [('c1 circular=yes', truth[100:] + truth[:100])])
    os.makedirs(rd + '/bad/R1')
    open(rd + '/bad/R1/final_mt.fa', 'w').write('>f circular=yes\n' + rnd(16000, 77) + '\n')
    out = tmp + '/rep.tsv'
    acc.annotation_for = fake_annot       # CLI path uses the module-level default
    acc.main(['--runs-dir', rd, '--tools', 'tool,bad', '--truth', tt, '--out', out, '--workdir', tmp + '/w'])
    lines = [l.split('\t') for l in open(out).read().splitlines()]
    assert lines[0] == acc.COLS and len(lines) == 3
    by = {l[1]: dict(zip(lines[0], l)) for l in lines[1:]}
    assert by['tool']['strict_pass'] == 'True' and by['bad']['strict_pass'] == 'False'
    assert 'strict_pass' in open(out[:-4] + '_summary.tsv').read()

BENCH = '/media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench/ceshi_eval'
@pytest.mark.skipif(not os.path.exists(BENCH + '/runs/himt/ERR14209174/final_mt.fa'), reason='bench data not present')
def test_littorina_g4_vs_himt(tmp_path):
    """T1 acceptance: Littorina mtasm output vs HiMT edge_8, identity 0.9986 (REPEATSPAN_IMPL_REPORT)."""
    g4 = BENCH + '/../littorina_sample_exp/g4_complete_17511.fa'
    if not os.path.exists(g4): pytest.skip('Littorina g4 output not present')
    himt = [s for n, h, s in acc.read_records(BENCH + '/runs/himt/ERR14209174/final_mt.fa') if 'circular=yes' in h][0]
    cand = acc.read_records(g4)[0][2]
    st, _ = acc.compare_both(cand, himt, str(tmp_path))
    assert abs(st['nt_identity'] - 0.9986) < 0.0005, st


@pytest.mark.skipif(not os.path.exists(BENCH + '/runs/himt/ERR6897438/final_mt.fa'), reason='bench data not present')
def test_haliclystus_himt_topo(tmp_path):
    """T16 acceptance (PLAN_beat_himt 8.3): HiMT ERR6897437 (exact truth) S-topo True; HiMT ERR6897438 (18,568 bp, 123 bp extra on the
    left, no ITR left) S-topo False and S-len False."""
    tt = acc.read_truth(BENCH + '/truth/truth_table.tsv')
    rd = BENCH + '/runs'
    res = {}
    for run in ('ERR6897437', 'ERR6897438'):
        res[run] = acc.score(run, 'himt', rd + '/himt', tt[run], rd, str(tmp_path / run), annot_fn=fake_annot)
    assert res['ERR6897437']['S-topo'] is True and res['ERR6897437']['itr5'] == 891 and res['ERR6897437']['itr3'] == 892
    assert res['ERR6897438']['S-topo'] is False and res['ERR6897438']['S-len'] is False


# ---- masked read_adjudicated truth (heteroplasmic mask: S-id / S-len outside the mask, mask segment within read q05-q95) ----------------
def score_masked(tmp, truth, cand, mask='6990-7610', lo_hi=('500', '800'), source='read_adjudicated'):
    os.makedirs(tmp + '/truth', exist_ok=True)
    open(tmp + '/truth/R1.fa', 'w').write('>t\n' + truth + '\n')
    head = 'run\tspecies\ttruth_source\taccession\tlength\ttopology\tmask'
    val = 'R1\tX_y\t%s\tACC1\t%d\tcircular\t%s' % (source, len(truth), mask)
    if lo_hi is not None:
        head += '\tmask_len_lo\tmask_len_hi'; val += '\t%s\t%s' % lo_hi
    tt = tmp + '/truth/tt.tsv'; open(tt, 'w').write(head + '\n' + val + '\n')
    od = tmp + '/runs/tool/R1'; os.makedirs(od, exist_ok=True)
    open(od + '/final_mt.fa', 'w').write('>c1 circular=yes\n' + cand + '\n')
    trow = acc.read_truth(tt)['R1']
    return acc.score('R1', 'tool', tmp + '/runs/tool', trow, tmp + '/runs', tmp + '/work', annot_fn=fake_annot)

@pytest.fixture
def hetero():
    L, R = rnd(7000, 31), rnd(7000, 32)
    return L, R, L + 'AT' * 300 + R          # 600 bp AT repeat at 7000-7600; mask 6990-7610 (620 bp)

def test_masked_segment_in_range_passes(tmp_path, hetero):
    L, R, t = hetero
    r = score_masked(str(tmp_path), t, L + 'AT' * 340 + R)      # +80 bp inside the mask (raw len_delta over the 73 bp tolerance)
    assert r['len_delta'] == 80 and r['mask_seg_len'] == '700' and r['mask_len_range'] == '500-800'
    assert r['len_delta_outmask'] == 0 and r['id_outmask'] == 1.0
    assert r['S-len'] is True and r['S-id'] is True and r['strict_pass'] is True, r

def test_masked_reverse_complement_candidate(tmp_path, hetero):
    L, R, t = hetero
    c = L + 'AT' * 340 + R
    r = score_masked(str(tmp_path), t, rc(c[5000:] + c[:5000]))
    assert r['mask_seg_len'] == '700' and r['len_delta_outmask'] == 0 and r['S-len'] is True, r

def test_masked_segment_out_of_range_fails(tmp_path, hetero):
    L, R, t = hetero
    r = score_masked(str(tmp_path), t, L + 'AT' * 340 + R, lo_hi=('500', '650'))
    assert r['mask_seg_len'] == '700' and r['S-len'] is False and r['strict_pass'] is False

def test_masked_outside_insertion_fails(tmp_path, hetero):
    L, R, t = hetero
    r = score_masked(str(tmp_path), t, L + 'AT' * 300 + R[:3000] + rnd(100, 77) + R[3000:])
    assert r['len_delta_outmask'] == 100 and r['S-len'] is False and r['strict_pass'] is False

def test_masked_outside_1bp_error_counted(tmp_path, hetero):
    L, R, t = hetero
    r = score_masked(str(tmp_path), t, L + 'AT' * 300 + R[:3000] + R[3001:])
    assert r['id_outmask'] < 1.0 and r['len_delta_outmask'] == -1 and r['S-len'] is True

def test_masked_no_range_columns_is_na(tmp_path, hetero):
    L, R, t = hetero
    r = score_masked(str(tmp_path), t, L + 'AT' * 340 + R, lo_hi=None)
    assert r['S-len'] == 'NA' and r['mask_len_range'] == 'NA' and r['strict_pass'] is not True
    r = score_masked(str(tmp_path / 'b'), t, L + 'AT' * 340 + R, lo_hi=('NA', 'NA'))
    assert r['S-len'] == 'NA'

def test_masked_flank_missing_fails(tmp_path, hetero):
    L, R, t = hetero
    r = score_masked(str(tmp_path), t, L[:6000] + rnd(1000, 78) + 'AT' * 300 + R)   # left flank replaced
    assert r['S-len'] is False and 'mask_flank_missing' in r['note']

def test_unmasked_or_other_source_unchanged(tmp_path, hetero):
    L, R, t = hetero
    cand = L + 'AT' * 340 + R
    for i, (mask, src) in enumerate((('', 'read_adjudicated'), ('6990-7610', 'same_species'))):
        r = score_masked(str(tmp_path / str(i)), t, cand, mask=mask, source=src)
        assert r['S-len'] is False and r['len_delta'] == 80                      # raw rule
        assert r.get('id_outmask', 'NA') == 'NA' and r.get('mask_seg_len', 'NA') == 'NA'
