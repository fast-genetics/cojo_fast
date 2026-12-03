#!/usr/bin/env python3
"""The missing-p correction (docs/GCTA_NOTES.md, point 11) checked on damaged input.

Makes variants of the bundled tests/data/gwas.ma in which fields are NA, '.', missing, 0 or
extra, lines are cut short or empty, and the last line break may be absent, and runs two
binaries on each: OLD, a cojo_fast from before the correction (version 2.1.0), and NEW.

  1. NEW --exact            = OLD --exact                 (the exact mode did not change)
  2. NEW --missing-p skip   = OLD by default              (the switch gives the old default)
  3. NEW by default         = NEW --missing-p skip and OLD, each on the same file with 0.5
                              written into every p field that is NA or '.' in a whole row
                              (keeping the row is the run with its p filled in)

Compared: the exit status and the MD5 of every output file. Synthetic data only.

  python3 validation/check_missing_p.py OLD NEW [files=600] [gentle]

"gentle" leaves out the mutations that make GCTA stop (short and empty lines), so that most
runs end with results.
"""
import random, subprocess, os, sys, hashlib, tempfile
from concurrent.futures import ThreadPoolExecutor
OLD, NEW = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
N = int(sys.argv[3]) if len(sys.argv) > 3 else 600
GENTLE = len(sys.argv) > 4 and sys.argv[4] == 'gentle'
data = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tests', 'data')
S = tempfile.mkdtemp(prefix='cojo_missing_p_'); os.mkdir(S + '/fuzz')
rows=open(data+'/gwas.ma').read().split('\n'); hdr=rows[0]; rows=[r for r in rows[1:] if r]
EXT=['jma.cojo','ldr.cojo','cma.cojo','badsnps','freq.badsnps']
def mutate(seed):
    r=random.Random(seed); out=[]; filled=[]; nfill=0
    rate=r.choice([0.002,0.01,0.05]); sep=r.choice(['\t','\t','  ',' \t'])
    for line in rows:
        v=line.split('\t')
        if r.random()<rate:
            k=r.choice(['p','p','p','field','extra','se0','p7'] if GENTLE else ['p','p','p','field','short','blank','extra','se0'])
            if k=='p': v[6]=r.choice(['NA','.','NA','na','N/A','','nan','0','1e-400'])
            elif k=='field': v[r.choice([3,4,5,7])]=r.choice(['NA','.',''])
            elif k=='short': v=v[:r.randint(1,7)]
            elif k=='blank': v=[]
            elif k=='p7': v=v[:6]+[r.choice(['NA','.'])]
            elif k=='extra': v=v+['x','NA']
            elif k=='se0': v[5]=r.choice(['0','0.0'])
        v=[x for x in v if x!='']  # empty fields vanish under whitespace splitting anyway
        out.append(sep.join(v))
        f=list(v)
        if len(f)>=8 and f[6] in ('NA','.'): f[6]='0.5'; nfill+=1
        filled.append(sep.join(f))
    end=r.choice(['\n','\n','']); opts=r.choice([['--cojo-slct','--cojo-p','1e-6'],['--cojo-slct'],['--cojo-top-SNPs','3'],['--cojo-slct','--cojo-gc']])
    return '\n'.join([hdr]+out)+end, '\n'.join([hdr]+filled)+end, opts, nfill
def run(binary, ma, out, extra):
    p=subprocess.run([binary,'--bfile','panel','--cojo-file',ma,'--out',out,'--quiet']+extra,cwd=data,capture_output=True,text=True)
    h=[p.returncode]
    for e in EXT:
        f=out+'.'+e; h.append(hashlib.md5(open(f,'rb').read()).hexdigest() if os.path.exists(f) else '-')
    log=open(out+'.log').read() if os.path.exists(out+'.log') else ''
    err=[l for l in log.split('\n') if l.startswith('Error')]
    for e in EXT+['log']:
        if os.path.exists(out+'.'+e): os.remove(out+'.'+e)
    return h, err, 'were kept' in log
def one(seed):
    a,b,opts,nfill=mutate(seed); d=f'{S}/fuzz/{seed}'; open(d+'.ma','w').write(a); open(d+'.f.ma','w').write(b)
    r={}
    r['old_exact']=run(OLD,d+'.ma',d+'.oe',opts+['--exact'])
    r['new_exact']=run(NEW,d+'.ma',d+'.ne',opts+['--exact'])
    r['old_def']=run(OLD,d+'.ma',d+'.od',opts)
    r['new_skip']=run(NEW,d+'.ma',d+'.ns',opts+['--missing-p','skip'])
    r['new_def']=run(NEW,d+'.ma',d+'.nd',opts)
    r['new_filled_skip']=run(NEW,d+'.f.ma',d+'.nf',opts+['--missing-p','skip'])
    r['old_filled']=run(OLD,d+'.f.ma',d+'.of',opts)
    os.remove(d+'.ma'); os.remove(d+'.f.ma')
    return seed,nfill,r
bad=0; kept=0; changed=0; errs=0; ok0=0
with ThreadPoolExecutor(4) as ex:
    for seed,nfill,r in ex.map(one,range(5000,5000+N) if GENTLE else range(N)):
        c1=r['old_exact'][:2]==r['new_exact'][:2]; c2=r['old_def'][:2]==r['new_skip'][:2]
        c3=r['new_def'][:2]==r['new_filled_skip'][:2]==r['old_filled'][:2]
        if not (c1 and c2 and c3): bad+=1; print('MISMATCH',seed,c1,c2,c3,r['old_exact'][1],r['new_def'][1])
        kept+= r['new_def'][2]; changed+= r['new_def'][0]!=r['new_skip'][0]; errs+= r['new_exact'][0][0]!=0; ok0+= r['new_exact'][0][0]==0
        if nfill>0 and r['new_def'][0][0]==0 and not r['new_def'][2]: print('no note',seed,nfill)
print(f'files={N} mismatches={bad} exact_ok={ok0} exact_error={errs} default_kept_rows_in={kept} default_differs_from_skip_in={changed}')
sys.exit(1 if bad else 0)
