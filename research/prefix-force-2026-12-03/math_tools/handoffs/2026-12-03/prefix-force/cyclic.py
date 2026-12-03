"""A separate 224-slice preregistered-in-file trial. Never uses 72-chain estimates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from io import BytesIO
from pathlib import Path
import json,subprocess,tempfile
import numpy as np
from scipy.stats import t as student
from replay import HERE,ROOT,digest

CPP=ROOT/'scalar/shear_cyclic_trial.cpp'
ENGINE=ROOT/'scalar/shear_propagated_inner.cpp'
PLAN=HERE/'cyclic-plan.json'
CFG=json.loads(PLAN.read_text())
TRAIN=HERE/'train224.npz'
HOLD=HERE/'held224.npz'
LOCK=HERE/'fit224.json'
def hashes():
    assert digest(CPP)=='bc204f0ce6403f46da53414d3f89434ba7aad73c41cf19f258b5127ffa680946'
    assert digest(ENGINE)=='aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9'
    return {f.name:digest(f) for f in (PLAN,CPP,ENGINE,Path(__file__),
        ROOT/'scalar/mixed_paired_free_arc_boundary.cpp',ROOT/'slabs/heatbath.cpp')}
def build(tmp):
    head,sep,_=ENGINE.read_text().partition('    // A source i steps')
    assert sep
    (tmp/'cyclic-source.hpp').write_text(head+'};\n}\n')
    s=CPP.read_text()
    for old,new in [('double,23>','double,27>'),('i<23;++i','i<27;++i'),
        ('sum[18] += unit*pair(4,2,2);','''sum[18] += unit*pair(4,2,2);
        for(int i=0;i<2;++i) sum[23+i]+=unit*(pair(1,i,2)+pair(1,2,i))*.5;
        sum[25]+=unit*pair(2,2,2);
        sum[26]+=unit*pair(3,2,2);''')]:
        assert s.count(old)==1
        s=s.replace(old,new)
    (tmp/'trial.cpp').write_text(s)
    exe=tmp/'trial'
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize',
        '-I',str(tmp),'-I',str(CPP.parent),str(tmp/'trial.cpp'),'-o',str(exe)],check=True)
    return exe
def weights(j):
    e=np.array([[Q(i==k) for k in range(27)] for i in range(27)],object)
    def g(i,j,k):return e[3*k+i+j]-(e[19+k] if i==j==1 else 0)
    def a(i,k):return e[(23 if k==1 else 12+2*(k-2))+i]
    def w(k):return e[{2:25,3:26,4:18}[k]]
    V=[(i,t) for t in (0,1) for i in (0,1)]+[(2,1)]
    def product(u,v):
        i,t=u;j,s=v;k=t+s
        if i==2 and j==2:return w(k)-w(k+1)
        if 2 in (i,j):return a(min(i,j),k)-a(min(i,j),k+1)
        return g(i,j,k)-g(i,j,k+1)
    c=[-Q(4,10000),Q(1,10000),Q(1,64)+Q(176,10000),Q(1,64)-Q(70,10000),Q(j,1000)]
    return -w(4)/16+2*sum(x*product(u,(2,2)) for x,u in zip(c,V))-sum(
        x*y*product(u,v) for x,u in zip(c,V) for y,v in zip(c,V))
def describe(x):
    return dict(mean=float(x.mean()),se=float(x.std(ddof=1)/len(x)**.5),
                cold=float(x[::2].mean()),hot=float(x[1::2].mean()))
def fit(train):
    x=train.mean(1)[:,1]
    def value(j):
        r=describe(x@np.asarray(weights(j),float))
        return r['mean']-r['se']/2,-abs(j),-j
    j=max(range(-100,101),key=value)
    return dict(inputs=hashes(),training_sha=digest(TRAIN),j=j,weights=list(map(str,weights(j))))
def read(path):
    with np.load(path,allow_pickle=False) as a:
        assert json.loads(a['inputs'].item())==hashes()
        start,num=(0,CFG['train']) if path==TRAIN else (CFG['train'],CFG['held'])
        if path==HOLD:assert a['lock'].item()==digest(LOCK)
        assert np.array_equal(a['ids'],np.arange(start,start+num))
        x=a['frames']
    assert x.shape==(num,CFG['frames'],2,27) and np.isfinite(x).all()
    return x
def simulate(mode,jobs):
    info=hashes()
    split=CFG['train']; ntotal=split+CFG['held']
    if mode=='train':
        assert not TRAIN.exists() and not LOCK.exists() and not HOLD.exists()
        ids=list(range(split));path=TRAIN
    elif mode=='hold':
        assert not HOLD.exists() and fit(read(TRAIN))==json.loads(LOCK.read_text())
        ids=list(range(split,ntotal));path=HOLD
    else:
        ids=[0,split] if mode=='sample' else list(range(ntotal))
        assert fit(read(TRAIN))==json.loads(LOCK.read_text())
    with tempfile.TemporaryDirectory() as t:
        exe=build(Path(t))
        def chain(i):
            args=[i]+[CFG[k] for k in ('frames','warmup','stride','draws','outer','inner')]
            a=np.loadtxt(BytesIO(subprocess.check_output([exe,*map(str,args)])),delimiter=',')
            assert a.shape==(CFG['frames'],56) and np.all(a[:,0]==i)
            assert np.array_equal(a[:,1],np.arange(len(a)))
            return a[:,2:].reshape(len(a),2,27)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            raw=np.stack(list(pool.map(chain,ids)))
    if mode in ['train','hold']:
        with path.open('xb') as f:
            np.savez_compressed(f,frames=raw,ids=ids,inputs=json.dumps(info,sort_keys=True),
                                lock=digest(LOCK) if mode=='hold' else 'training only')
        if mode=='train':
            with LOCK.open('x') as f:json.dump(fit(read(TRAIN)),f,indent=2);f.write('\n')
        ref=read(path)
    else:ref=np.concatenate([read(TRAIN),read(HOLD)])[ids]
    assert np.array_equal(ref.view('u8'),raw.view('u8'))
    return dict(mode=mode,chains=len(ids),cells=raw.size,lock=digest(LOCK))
def summary():
    train=read(TRAIN)
    lock=fit(train)
    assert lock==json.loads(LOCK.read_text())
    held=read(HOLD).mean(1)
    limits=[256]*12+[1024]*6+[4096]+[256]*4+[1024]*2+[4096]*2
    def row(j,risk):
        w=weights(j)
        vals=held@np.asarray(w,float)
        eps=float(sum(abs(x)*((Q('.43')**27+Q('.43')**28)*k+Q('1e-10')) for x,k in zip(w,limits)))
        s=describe(vals[:,1])
        delta=eps+student.isf(risk/2,len(vals)-1)*s['se']
        return dict(j=j,coeffs=list(map(str,w)),primary_values=s,raw=describe(vals[:,0]),
            risk=risk,thermal_numeric=eps,lo=s['mean']-delta,hi=s['mean']+delta)
    return dict(plan=digest(PLAN),training=digest(TRAIN),lock=digest(LOCK),held=digest(HOLD),
                trains=len(train),checks=len(held),family_risk=.05,
                four=row(0,.02),five=row(lock['j'],.015),
                new_columns=[describe(held[:,1,i]) for i in range(23,27)])
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('mode',choices=['train','hold','sample','full','report'])
    cli.add_argument('--jobs',type=int,default=4)
    opt=cli.parse_args()
    print(json.dumps(summary() if opt.mode=='report' else simulate(opt.mode,opt.jobs),indent=2))
