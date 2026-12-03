"""Rebuild with --generate or --sample. Without switches only reads the frozen experiment."""
from pathlib import Path
from fractions import Fraction as Q
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.stats import t
import sys,json,hashlib,tempfile
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'casimir-plane'))
from generate import build,run
from measure import rows,reduce
def run_sample(jobs,full):
    with tempfile.TemporaryDirectory() as tmp,ThreadPoolExecutor(jobs) as pool:
        tasks=[]
        for L in [6,4]:
            exe=Path(tmp)/str(L)
            build(exe,L)
            for i in (range(24) if full else [0,23]):
                tasks.append((L,i,pool.submit(run,exe,38000+i,1)))
        values={4:[],6:[]}
        for L,i,job in tasks:
            row=np.frombuffer(job.result(),dtype='=f8').reshape(56,5,5,4)
            assert np.all(np.isfinite(row))
            values[L].append(row)
            if (i+1)%4==0:print('side',L,'last index',i,flush=True)
        for L in (4,6):
            f=here/f'circle{L}.npz'
            if f.exists():
                old=np.load(f)['x']
                assert np.array_equal(old if full else old[[0,23]],values[L])
            else:
                assert full
                np.savez_compressed(f,x=np.array(values[L]))
            print(L,'all requested streams checked',flush=True)
def measure(L):
    data=np.load(here/f'circle{L}.npz')['x']
    assert data.shape==(24,56,5,5,4) and np.array_equal(data[:,:,0,0],data[:,:,1,0])
    assert np.max(abs(data[:,:,3,0]-data[:,:,4,0]))<2e-15
    if L==4:assert np.array_equal(data[...,1],data[...,3])
    g,p,c,d=(data[:,:,1:].mean(1)@np.array(rows[L]).T).transpose(1,0,2,3)
    cross=(c+d)/2
    h=g+2.5*cross+1.5625*p
    x=cross+1.25*p
    S=10**13
    u,N,b={4:(Q(43,100),224,8),6:(Q(27,100),132,6)}[L]
    pad=10-((-51*2*L*S*u**((N-3)//b))//1)
    crit=t.isf(.02/56,23)
    out=[]
    for m in [0,1]:
        for j,R in enumerate(rows[L]):
            a=np.array([v[:,m,j]-(6-R[1])*v[:,m+1,j]+v[:,m+2,j] for v in (p,x,h)])
            mean=a.mean(1)
            se=a.std(axis=1,ddof=1)/np.sqrt(24)
            l,y,r=map(int,np.floor(S*(mean-crit*se)).astype('int64')-pad)
            Y=int(np.ceil(S*(mean[1]+crit*se[1])))+pad
            crossmax=max(abs(y),abs(Y))
            det=l*r-crossmax**2
            ok=min(l,r,det)>0
            lower=det//(l+r) if ok else None
            if ok:assert min(l,r)>=lower and (l-lower)*(r-lower)>=crossmax**2
            out.append(dict(mode=j,shift=m,mean=mean,se=se,cold=a[:,::2].mean(1),
                     hot=a[:,1::2].mean(1),ends=[l,y,Y,r],det=det,passed=ok,floor13=lower))
    return reduce(dict(critical=crit,pad=int(pad),tables=out))
if __name__=='__main__':
    for line in (here/'locked.sha256').read_text().splitlines():
        h,k=line.split()
        assert hashlib.sha256((here/k).read_bytes()).hexdigest()==h,k
    if '--generate' in sys.argv or '--sample' in sys.argv:
        run_sample(int(sys.argv[-1]),'--generate' in sys.argv)
    report={str(L):measure(L) for L in (4,6)}
    if '--save' in sys.argv:
        assert not (here/'trial.json').exists()
        (here/'trial.json').write_text(json.dumps(report,indent=2)+'\n')
    assert report==json.loads((here/'trial.json').read_text())
    for key,v in report.items():
        print(key,[(x['shift'],x['mode'],x['floor13']) for x in v['tables']])
