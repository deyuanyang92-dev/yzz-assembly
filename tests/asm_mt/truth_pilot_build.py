
import sys, csv, subprocess, os
sys.path.insert(0, os.environ.get('MTASM_BENCH','hifimt_bench') + '/dev/')
import asmlib
T=os.path.dirname(os.path.abspath(__file__))+"/"
mm=os.environ.get("MINIMAP2","minimap2")
ebp={}
name=None
with open(T+'ebp_mt_lib.fa') as fh:
    for ln in fh:
        if ln.startswith('>'): name=ln[1:].split()[0]; ebp[name]=[]
        else: ebp[name].append(ln.strip())
ebp={k:''.join(v) for k,v in ebp.items()}
def cmp(a,b,tag):
    pa='%s/pilot_truth/%s.a.fa'%(T,tag); pb='%s/pilot_truth/%s.b.fa'%(T,tag)
    open(pa,'w').write('>a\n%s\n'%a); open(pb,'w').write('>b\n%s\n'%b)
    r=subprocess.run([mm,'-c','-x','asm5','--secondary=no','-t','1',pa,pb],capture_output=True,text=True)
    os.remove(pa); os.remove(pb)
    m=bl=cov=0
    for l in r.stdout.splitlines():
        c=l.split('\t'); m+=int(c[9]); bl+=int(c[10]); cov+=int(c[8])-int(c[7])
    return (m/bl if bl else 0.0, cov/len(a))
out=[['GCA','class','truth_source','truth_acc','truth_len','topology','hdr_record','hdr_len','cmp_ident','cmp_cov','status','truth_fa']]
for r in csv.DictReader(open(T+'pilot20.tsv'),delimiter='\t'):
    gca=r['GCA']; e=r['EBP真值']; fna=r['fna路径']
    hdrs=asmlib.r0_tail_mito(fna) if r['有无表头']=='yes' else []
    row=[gca,r['类别']]
    if e!='NA':
        acc,ln,topo=e.split(':'); seq=ebp[acc]
        fa='%s/pilot_truth/%s.truth.fa'%(T,gca)
        open(fa,'w').write('>%s_EBP_%s\n%s\n'%(gca,acc,seq))
        if hdrs:
            best=max(hdrs,key=lambda h:len(h['seq']))
            ident,cov=cmp(seq,best['seq'],gca)
            st='PASS' if ident>=0.99 and cov>=0.95 else 'FAIL'
            out.append(row+['EBP',acc,len(seq),topo,best['name'],len(best['seq']),'%.5f'%ident,'%.4f'%cov,st,fa])
        else:
            out.append(row+['EBP',acc,len(seq),topo,'NA','NA','NA','NA','EBP_only',fa])
    elif hdrs:
        best=max(hdrs,key=lambda h:len(h['seq']))
        fa='%s/pilot_truth/%s.truth.fa'%(T,gca)
        open(fa,'w').write('>%s\n%s\n'%(best['header'].split()[0],best['seq']))
        out.append(row+['header_record','NA',len(best['seq']),'NA',best['name'],len(best['seq']),'NA','NA','PENDING_Mitom+taxfilter',fa])
    else:
        out.append(row+['none','NA','NA','NA','NA','NA','NA','NA','no_truth(M4-M6_only)','NA'])
open(T+'truth_pilot.tsv','w').write('\n'.join('\t'.join(map(str,x)) for x in out)+'\n')
