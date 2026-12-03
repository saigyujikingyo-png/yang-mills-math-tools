"""Volume-normalized magnetic susceptibility. Same original thermal paths as circles.py."""
from pathlib import Path
import argparse
import json
from fractions import Fraction as Q
from math import cos, pi
from hashlib import sha256
import numpy as np
from circles import engine,OLD,HERE,LENGTH

BETA=2.299188
def matching(q,k):
    v=q**np.arange(LENGTH)
    h=(v+q**np.arange(LENGTH,0,-1))/(1+q**LENGTH)
    h[:k]=0
    h[LENGTH-k+1:]=0
    return h/(h@h)

def read(tmp,save=None,mode='full'):
    hashes=json.loads((OLD/'streams.json').read_text())
    x=np.zeros((2,32,96,10)) if save else np.load(HERE/'magnetic-matched.npz')['obs']
    assert x.shape==(2,32,96,10)
    high=0.
    for side,L in enumerate((4,6)):
        for i in (range(32) if mode=='full' else [0]):
            p=engine.name(tmp,L,i)
            assert sha256(p.read_bytes()).hexdigest()==hashes[p.name]
            _,raw=engine.read(tmp,L,i)
            # M has zero expectation by the exact axis symmetry. No per-configuration centering.
            m=BETA*raw[...,3]
            W0=(m*m).mean(axis=(1,2))
            chi=(m.sum(axis=1)**2).mean(axis=1)/LENGTH
            lags=np.stack([(m*np.roll(m,j,axis=1)).mean(axis=(1,2)) for j in range(LENGTH)],axis=-1)
            by_lags=lags.sum(axis=1)
            d=np.fft.rfft(m,axis=1)
            assert np.max(abs(lags-np.fft.irfft(d*d.conjugate(),n=LENGTH,axis=1).mean(axis=2)/LENGTH))<1e-13
            assert np.max(abs(chi-by_lags))<2e-12
            c1=(m*np.roll(m,1,axis=1)).mean(axis=(1,2))
            c2=(m*np.roll(m,2,axis=1)).mean(axis=(1,2))
            seq=np.stack([W0,chi,c1,c2]+[lags@matching(q,k) for q in (15/16,1.) for k in (1,2,4)],axis=-1)
            if save:x[side,i]=seq
            else:high=max(high,float(np.max(abs(x[side,i]-seq))))
    if save:
        assert mode=='full'
        with Path(save).open('xb') as h:np.savez_compressed(h,obs=x)
    assert high<1e-13
    print('magnetic',mode,'max frame error',high)


def test():
    fourier=0;diff=0;low=0
    for N in range(4,34,2):
        for x in (Q(1,10),Q(2,5),Q(4,5),Q(15,16),Q(999,1000)):
            # Real pair measure is delta_{-log x} + x^N delta_{log x}
            c=[x**t+x**(N-t) for t in range(N)]
            d=(1/x-x)*(1-x**N)
            for j in range(1,N):
                theta=2*pi*j/N
                y=sum(float(z)*cos(i*theta) for i,z in enumerate(c))
                inv=(2-2*cos(theta))*y
                assert -1e-11<=inv<=float(d)+1e-11
                assert abs(y-float(d)/(float(x+1/x)-2*cos(theta)))<1e-10
                fourier+=1
            weight=sum(c)/c[0]
            assert weight==(1-x**N)*(1+x)/((1+x**N)*(1-x))
            for q in (Q(1,4),Q(1,2),Q(3,4),Q(15,16)):
                factor=(1-q)*(1+q**N)/((1+q)*(1-q**N))
                assert (x<q) or (weight*factor>=1)
                low+=1
            for k in range(1,min(N//2,5)):
                for n in range(1,N-2*k):
                    m=N-2*k-n
                    q=Q(15,16)
                    # b=-log(q)<=1/q-1, 1/e<1/2. Upper is exact rational.
                    window=(1-x**k)**2*((x**n if x>=q else Q(0))+x**m)
                    assert 2*window<=k*k*(1/q-1+Q(2,N)+Q(1,2*m))*d
                    diff+=1
    return dict(fourier=fourier,slow_both_signs=low,reverse_and_forward=diff)


def stats(v):return [float(f"{z:.11g}") for z in (v.mean(),v.std(ddof=1)/np.sqrt(len(v)))]
def report():
    v=np.load(HERE/'magnetic-matched.npz')['obs']
    def test_ratio(a,b):
        if b.mean()<=3*b.std(ddof=1)/np.sqrt(len(b)):return None
        lo,hi=0.,2.
        def f(r):
            s=a-r*b
            return s.mean()+3*s.std(ddof=1)/np.sqrt(len(b))
        assert f(hi)<0
        for _ in range(63):
            s=(lo+hi)/2
            if f(s)>0:lo=s
            else:hi=s
        return float(f'{hi:.11g}')
    ans={}
    for L,x in zip((4,6),v):
        W0,chi,c1,c2,*matched=x.mean(axis=1).T
        r={'W0':stats(W0),'chi':stats(chi),'W1':stats(c1),'W2':stats(c2)}
        for q in (Q(15,16),Q(1)):
            f=float((1-q)/(1+q)*(1+q**288)/(1-q**288)) if q<1 else 1/288
            r[str(q)]=dict(weight_rate=f,absolute_upper_diagnostic=stats(f*chi),
                           ratio_at_means=float(f'{f*chi.mean()/W0.mean():.12g}'),
                           paired_three_se_ratio=test_ratio(f*chi,W0))
        for j,vv in enumerate(matched):
            q=(15/16,1.)[j//3]
            k=(1,2,4)[j%3]
            r['matched_'+str(q)+'_'+str(k)]=dict(absolute_upper_diagnostic=stats(vv),paired_three_se_ratio=test_ratio(vv,W0))
        assert np.array_equal(x[:,:,:4],np.load(HERE/'magnetic.npz')['obs'][0 if L==4 else 1])
        ans[str(L)]=r
    return dict(controls=test(),thermal=ans)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--streams',type=Path)
    p.add_argument('--save-new',type=Path)
    a=p.parse_args()
    if a.streams:read(a.streams,a.save_new)
    else:print(json.dumps(report(),indent=2))
