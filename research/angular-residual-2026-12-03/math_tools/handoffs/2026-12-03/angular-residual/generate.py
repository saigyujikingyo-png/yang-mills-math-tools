"""Two fresh ordinary Wilson circles. The update is the pinned angular-pairs update."""
import concurrent.futures as cf,sys,io,subprocess as sp,tempfile,argparse
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parent
prior=p.parent/'angular-pairs'
def build(exe,side):
    s=(prior/'circle.cpp').read_text()
    for orig,new in [
        ('array<double,15>','array<double,20>'),('a[3*t','a[4*t'),
        ('        }\n    }\n    for(auto& x:a)', '''            a[4*t+3]+=.5*l[j]*(r[V*i+step(x,i/2,3)]+r[V*i+step(x,i/2,-3)]);
        }
    }
    for(auto& x:a)'''),
        ('80219300000183ULL','437612633400721ULL'),('165209300000177ULL','507712931727730ULL'),
        ('(i%2?768:512)','1536')]:
        assert s.count(orig)==(3 if orig=='a[3*t' else 1)
        s=s.replace(orig,new)
    sp.run(['g++','-std=c++17','-ffp-contract=off','-O3','-DSIDE='+str(side),
            '-I',prior,'-x','c++','-','-o',exe],input=s.encode(),check=True)
def one(exe,i,mode=1):
    return np.frombuffer(sp.check_output(['nice','-n','16',exe,str(i),str(mode)]),dtype='<f8')
def rows(side,jobs):
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'chain';build(exe,side)
        data=[]
        with cf.ThreadPoolExecutor(max_workers=min(8,max(jobs,1))) as pool:
            for i,v in enumerate(pool.map(lambda z:one(exe,z),range(64))):
                data.append(v.reshape(48,2,5,4))
                if i%8==7:print(side,i+1,flush=True,file=sys.stderr)
    a=np.asarray(data)
    assert np.isfinite(a).all() and np.array_equal(a[:,:,0,0],a[:,:,1,0])
    x=io.BytesIO();np.savez_compressed(x,raw=a)
    return x.getvalue()
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('side',type=int,choices=(8,12))
    ap.add_argument('--jobs',type=int,default=4)
    a=ap.parse_args()
    sys.stdout.buffer.write(rows(a.side,a.jobs))
