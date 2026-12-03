"""Read the missing spatial positions and two further delays without changing any stream."""
from pathlib import Path
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import subprocess as sp
import sys
import tempfile
import numpy as np

HERE=Path(__file__).resolve().parent
SRC=HERE.parent/'forward-rank'
sys.path.insert(0,str(SRC))
import generate


def build(exe,L):
    for line in (SRC/'frozen.sha256').read_text().splitlines():
        digest,name=line.split()
        assert hashlib.sha256((SRC/name).read_bytes()).hexdigest()==digest
    source=(SRC/'circle.cpp').read_text()
    # Fixed source, links and seeds. Only the observation layout is enlarged.
    start=source.index('using Row=')
    end=source.index('void run(',start)
    block=source[start:end]
    assert block.count('3*t')==3 and block.count('t<=4')==1
    block=block.replace('double,15','double,28').replace('t<=4','t<=6').replace('3*t','4*t')
    line=next(s for s in block.splitlines() if 'a[4*t+2]' in s)
    new=line.replace('4*t+2','4*t+3').replace('i/2,2','i/2,3').replace('i/2,-2','i/2,-3')
    block=block.replace(line,line+'\n'+new)
    code=exe.with_suffix('.cpp')
    code.write_text(source[:start]+block+source[end:])
    sp.run(['g++','-I',str(SRC),'-DSIDE='+str(L),'-ffp-contract=off','-O3','-std=c++17',
            code,'-o',exe],check=True)


def measure(tape,offset):
    # Direct 2x2 gauge matrices are made in the pinned source fixture.
    pairs=[(0,0),(0,1),(-1,1),(-1,2),(-2,2),(-2,3),(-3,3)]
    answer=[]
    for i,j in pairs:
        lo,hi=zip(*[((t+sign*i)%len(tape),(t+sign*j)%len(tape))
                    for t in range(offset,len(tape),4) for sign in (1,-1)])
        a,b=tape[list(lo)],tape[list(hi)]
        answer.append([np.mean([a[...,k,:]*np.roll(b[...,k,:],r,axis=3-k)
                                 for k in range(3) for r in (-s,s)]) for s in range(4)])
    return np.asarray(answer)


def verify_short(exe,side):
    import fixture
    shape=(4,224 if side==4 else 132,side,side,side,4,4)
    worst=0.
    for i in (0,1,2,3):
        z=np.frombuffer(generate.run(exe,i,2),dtype='=f8')
        states=z[:-56].reshape(shape)
        a=fixture.sources(states)
        o=i%4
        mean=a[1:].mean(0)
        mean[o::4]=a[0,o::4]
        values=np.stack([measure(t,o) for t in (a[0],mean)])
        err=np.max(np.abs(values-z[-56:].reshape(2,7,4)))
        assert err<2e-14
        worst=max(worst,float(err))
    print('Independent short complex-matrix check',side,'224 entries',worst,flush=True)


def run(side,jobs,save,short):
    assert side in (4,6) and 1<=jobs<=16
    old=np.load(SRC/f'box{side}.npz',allow_pickle=False)['x']
    target=HERE/f'extended{side}.npz'
    with tempfile.TemporaryDirectory() as td,ThreadPoolExecutor(max_workers=jobs) as pool:
        exe=Path(td)/'circles'
        build(exe,side)
        if short:
            verify_short(exe,side)
            return
        def read(i):
            a=np.frombuffer(generate.run(exe,i,1),dtype='=f8').reshape(48,2,7,4)
            assert a[:,:,:5,:3].tobytes()==old[i].tobytes(),(side,i)
            assert np.isfinite(a).all()
            if side==4:assert np.array_equal(a[...,1],a[...,3])
            return a
        out=[]
        for i,v in enumerate(pool.map(read,range(48))):
            out.append(v)
            if (i+1)%8==0:print(side,i+1,'full links and cuts replayed',flush=True)
    a=np.stack(out)
    if target.exists():
        assert a.tobytes()==np.load(target,allow_pickle=False)['x'].tobytes()
    elif save:
        np.savez_compressed(target,x=a)
    else:raise FileNotFoundError(target)
    print(side,'full replay success',hashlib.sha256(a.tobytes()).hexdigest(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=3)
    p.add_argument('--save-new',action='store_true')
    p.add_argument('--short',action='store_true')
    p.add_argument('--sides',nargs='+',type=int,choices=(4,6),default=[6,4])
    a=p.parse_args()
    for side in a.sides:run(side,a.jobs,a.save_new,a.short)
