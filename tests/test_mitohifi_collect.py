import os, subprocess, tempfile
PLUGIN = os.path.join(os.path.dirname(__file__), '..', 'bench', 'tools', 'mitohifi.sh')

def collect(hdr, was_circ):
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(d + '/work')
        open(d + '/work/final_mitogenome.fasta', 'w').write('>' + hdr + '\nACGTACGTAC\n')
        open(d + '/work/contigs_stats.tsv', 'w').write(
            '# Related mitogenome is 14779 bp long and has 37 genes\n'
            'contig_id\tframeshifts_found\tannotation_file\tlength(bp)\tnumber_of_genes\twas_circular\n'
            'final_mitogenome\tNo frameshift found\tfinal_mitogenome.gb\t10\t37\t%s\n' % was_circ)
        subprocess.run(['bash', '-c', 'source "$1"; collect "$2"', '_', PLUGIN, d], check=True)
        return open(d + '/final_mt.fa').readline().strip()

def test_hifiasm_c_contig_is_circular():   # Spirobrachia case: hifiasm closed the circle (suffix c), MitoHiFi self-overlap check says False
    assert collect('ptg000001c_rotated ptg000001c', 'False').endswith('circular=yes')
    assert collect('ptg000001c_rotated', 'False').endswith('circular=yes')

def test_linear_contig_stays_no():
    assert collect('ptg000002l_rotated ptg000002l', 'False').endswith('circular=no')

def test_mitohifi_true_kept():
    assert collect('atg000001l_rotated atg000001l', 'True').endswith('circular=yes')
