import json, os, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'bench'))
import scorecard as sc

def row(**kw):
    r = dict(run='ERR12760787', tool='T', depth='0.25', seed='11', exit='0', wall_s='10', cpu_s='20', peak_rss_gb='0.5',
             n_seqs='1', total_bp='15861', best_len='15861', truth_len='15870', identity='0.9995', truth_cov='1.0',
             len_err='-9', circular='yes', PCG='13', rRNA='2', tRNA='22', gene_order_match='yes', success='1')
    r.update({k: str(v) for k, v in kw.items()})
    return r

def test_strict_ok():
    assert sc.strict(row()) == (True, False)

def test_strict_each_condition():
    for kw in (dict(n_seqs=2), dict(circular='no'), dict(circular='unknown'), dict(len_err=11), dict(len_err=-11),
               dict(identity=0.9979), dict(truth_cov=0.989), dict(PCG=12), dict(PCG=14), dict(rRNA=1), dict(rRNA=3)):
        assert sc.strict(row(**kw))[0] is False, kw
    # boundaries are inclusive
    assert sc.strict(row(len_err=10, identity=0.998, truth_cov=0.99))[0] is True

def test_strict_na_annotation():
    ok, na = sc.strict(row(PCG='', rRNA='', tRNA=''))
    assert ok is True and na is True            # everything checkable passes, annotation missing
    assert sc.strict(row(PCG='', rRNA='', identity=0.9))[0] is False

def test_claim_rules():
    assert sc.claim(row()) is False                              # strictly correct: no claim
    assert sc.claim(row(n_seqs=0, identity='', len_err='', circular='', PCG='', rRNA='')) is False   # empty output
    assert sc.claim(row(identity=0.985)) is True                 # wrong sequence
    assert sc.claim(row(len_err=60)) is True                     # over-assembly
    assert sc.claim(row(circular='no', len_err=-300, identity=0.9995)) is True
    assert sc.claim(row(circular='no', len_err=-5, identity=0.9995)) is False   # right sequence, only not strict: no claim
    assert sc.claim(row(run='ERR13725949', n_seqs=1, identity=0.5)) is True      # Ridgeia: any output

def test_ridgeia_correct():
    r = row(run='ERR13725949', n_seqs=0, identity='', len_err='', circular='', PCG='', rRNA='')
    assert sc.correct(r) is True
    assert sc.correct(row(run='ERR13725949')) is False
    with tempfile.TemporaryDirectory() as d:        # hifimt: status must be a refusal word
        r['_dir'] = d
        json.dump({'status': 'insufficient_evidence'}, open(d + '/status.json', 'w')); assert sc.correct(r) is True
        json.dump({'status': 'not_detected'}, open(d + '/status.json', 'w')); assert sc.correct(r) is True
        json.dump({'status': 'incomplete'}, open(d + '/status.json', 'w')); assert sc.correct(r) is False
        os.remove(d + '/status.json'); os.makedirs(d + '/work/h')
        json.dump({'status': 'insufficient_power'}, open(d + '/work/h/status.json', 'w')); assert sc.correct(r) is True

def test_report_cells():
    rows = [row(tool='A', seed=11), row(tool='A', seed=23, identity=0.99, cpu_s=40, peak_rss_gb=2.0),
            row(tool='A', run='ERR13725949', n_seqs=0, identity='', len_err='', circular='', PCG='', rRNA='', cpu_s=30)]
    md = sc.render(rows, [])
    assert '1/2' in md                   # Ridgeia is not in the denominator
    assert '| A |' in md and '30' in md  # CPU median over the three rows = 30
    assert '2.0' in md or '2.00' in md   # RSS max


def test_cpu_assembly_only_table():
    import json, tempfile
    with tempfile.TemporaryDirectory() as d:
        json.dump({'status': 'complete', 'export': {'cpu': 90.0}}, open(d + '/status.json', 'w'))
        with_exp = row(tool='M', cpu_s=115, _dir=d)
        md = sc.render([with_exp], [])
        assert '4b.' in md and '25' in md          # 115 - 90
    assert '4b.' not in sc.render([row(tool='A', cpu_s=20)], [])   # no export info: section omitted
