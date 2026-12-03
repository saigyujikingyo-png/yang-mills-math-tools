"""Ordinary thermal Wilson circles only. Replays require the pinned 8e742267 observer chain.
History is in arm-plaquette. No production-point assertion about the compressed K error."""
from pathlib import Path
import sys
import json
import argparse
import tempfile
from hashlib import sha256
import numpy as np
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'arm-plaquette'
sys.path.insert(0,str(OLD))
import engine
LENGTH=288
WIDTHS=[1,4,16,64,128]
GRID=[('15/16',15/16),('four_step',float((7/9)**.25)),('one',1.)]


def source(a):
    e,m=a[...,0],a[...,3]
    return e+(m+np.roll(m,-1,axis=1))/2


def correlations(s):
    # Frozen axes are averaged only after taking the full spatial sum.
    d=np.fft.rfft(s,axis=1)
    g=np.fft.irfft(d*d.conjugate(),n=LENGTH,axis=1).mean(axis=2)/LENGTH
    assert np.max(abs(g[:,1:]-g[:,:0:-1]))<1e-13
    for j in (0,1,4,33,128):
        direct=(s*np.roll(s,-j,axis=1)).mean(axis=(1,2))
        assert np.max(abs(g[:,j]-direct))<5e-14
    return g[:,:145]


def observe(path, mode, output=None):
    held=json.loads((OLD/'streams.json').read_text())
    cache=np.zeros((2,32,96,145)) if output else np.load(HERE/'circles.npz')['corr']
    assert cache.shape==(2,32,96,145)
    err=0.
    for z,L in enumerate((4,6)):
        for i in (range(32) if mode=='full' else [0]):
            p=engine.name(path,L,i)
            assert sha256(p.read_bytes()).hexdigest()==held[p.name]
            w,x=engine.read(path,L,i)
            o=source(x)
            f=o-np.roll(o,-1,axis=1)
            g=correlations(o)
            # Check the full formula by direct multiplication, including reflection parity.
            for q,n in ((15/16,16),(1.,64)):
                b=weights(q,n)
                y=sum(c*np.roll(f,-j,axis=1) for j,c in enumerate(b))
                r=measure(g,b)
                assert np.max(abs((y*y).mean(axis=(1,2))-r[0]))<1e-13
                zleft=sum(c*np.roll(f,j,axis=1) for j,c in enumerate(b))
                assert np.max(abs(-(zleft*np.roll(y,-3,axis=1)).mean(axis=(1,2))-r[1]))<1e-13
            if output:
                cache[z,i]=g
            else:
                err=max(err,float(np.max(abs(cache[z,i]-g))))
    if output:
        assert mode=='full'
        with Path(output).open('xb') as out:
            np.savez_compressed(out,corr=cache)
    assert err<5e-14
    print('seed replay',mode,'two volumes, max correlation error',err)


def weights(q,n):
    # Inverse of the Dirichlet tridiagonal. Entry indexing starts at 1 here.
    i=np.arange(1,n+1)
    v=q**(i-1)
    G=np.minimum.outer(i,i)*(n+1-np.maximum.outer(i,i))/(n+1)
    b=G@v
    ans=b/(b@v)
    grad=np.diff(np.r_[0.,ans,0.])
    assert min(ans)>0 and abs(ans@v-1)<1e-13
    assert abs(grad@grad-1/(b@v))<1e-14
    return ans


def measure(g,b):
    v=np.concatenate([g,g[...,143:0:-1]],axis=-1)
    # D(t)=E[F(0) F(t)]. The reflection of F(t) is -F(-t-2).
    d=2*v-np.roll(v,1,axis=-1)-np.roll(v,-1,axis=-1)
    a=np.correlate(b,b,'full')
    diff=np.arange(1-len(b),len(b))
    u=np.convolve(b,b)
    assert len(u)+2<288
    return d[...,diff]@a, -d[...,3:3+len(u)]@u


def report():
    cc=np.load(HERE/'circles.npz')['corr']
    ans={}
    def stats(x):
        assert x.shape==(32,)
        return [float(f"{z:.10g}") for z in (x.mean(),x.std(ddof=1)/np.sqrt(32))]
    for L,g in zip((4,6),cc):
        g=g.mean(axis=1)
        ref=measure(g,np.ones(1))[0]
        orig=measure(g,np.ones(1))[1]
        assert orig.mean()>3*orig.std(ddof=1)/np.sqrt(32)
        out={}
        for tag,q in GRID:
            rows=[]
            for n in WIDTHS:
                b=weights(q,n)
                u,c=measure(g,b)
                assert u.min()>0
                def upper(v):
                    d=c-v*orig
                    return d.mean()+3*d.std(ddof=1)/np.sqrt(32)
                lo=0.;hi=2.
                assert upper(hi)<0
                for step in range(62):
                    mid=(lo+hi)/2
                    if upper(mid)>0:lo=mid
                    else:hi=mid
                rows.append(dict(width=n,three_se_ratio=float(f"{hi:.10g}"),
                                 fixed_margin=stats(c-.0017*orig),raw_second=stats(u),reflected=stats(c),
                                 ratio_to_one=float(f"{u.mean()/ref.mean():.10g}"),
                                 half_residual=stats(u-c),
                                 derivative_cost=float(f"{np.square(np.diff(np.r_[0.,b,0.])).sum():.10g}")))
            out[tag]=rows
        ans[str(L)]=out
    return ans


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--streams',type=Path)
    p.add_argument('--save-new',type=Path)
    p.add_argument('--replay',choices=['full','sample'])
    p.add_argument('--jobs',type=int,default=2)
    a=p.parse_args()
    if a.save_new and not a.streams:raise ValueError('Need pinned streams')
    if a.streams:
        observe(a.streams,'full',a.save_new)
    elif a.replay:
        with tempfile.TemporaryDirectory() as td:
            engine.run(Path(td),a.replay,a.jobs)
            observe(Path(td),a.replay)
    else:
        print(json.dumps(report(),indent=2))
