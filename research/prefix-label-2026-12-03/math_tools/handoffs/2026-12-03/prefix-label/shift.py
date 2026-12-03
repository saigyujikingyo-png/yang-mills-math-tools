"""Original one-circle diagnostics, shift resolvent and restricted-observation controls."""
import hashlib
from fractions import Fraction as F
from math import exp, sqrt, sin, pi, erf, log1p, expm1
from pathlib import Path
import argparse
import json
import numpy as np

def invert(s,scale,hit):
    if not s>0 or not scale>0:raise ValueError('positive displacement and smoothing required')
    cap=-expm1(-s/(2*scale))
    if not 0<=hit<cap:raise ValueError('signal must be in [0,1-exp(-s/2lambda))')
    return dict(cap=cap,conditional_gap=-(cap/s)**2*log1p(-(hit/cap)**2))

def scalar(m,s,b):
    if not (m>0 and 0<b<s):raise ValueError
    def prob(y):
        return .5*(erf((b/2-y)*sqrt(2*m))+erf((b/2+y)*sqrt(2*m)))
    p,q=prob(0.),prob(s/2)
    a=2*exp(-.5)/sqrt(2*pi)*(p-exp(-m*s*s)*q*q/p)
    return dict(full=(2/pi)*sqrt(-expm1(-m*s*s)),slab=a,retained=p,translated=q)
def controls():
    # Exact periodic inverse of 3I-U-U*. Arbitrary period check on the original observation length.
    h=[F(x,40) for x in (18,7,3,2,3,7)]
    assert [3*h[j]-h[j-1]-h[(j+1)%6] for j in range(6)]==[1,0,0,0,0,0]
    count=0
    rng=np.random.default_rng(1963)
    for L in (5,6,7,11,31):
        I=np.eye(L)
        S=np.roll(I,1,axis=0)
        A=2*I-S-S.T
        m=rng.normal(size=(L,4));m/=np.linalg.norm(m)
        p=m*m
        first=np.linalg.norm(m-S@m)
        for eps in (.25,.5,1.):
            for lam in (.25,1.,2.):
                t=(lam/eps)**2
                r=2*t/(1+2*t+sqrt(1+4*t))
                step=np.arange(L)
                pr=(1-r)/(1+r)*(r**step+r**(L-step))/(1-r**L)
                K=np.linalg.inv(I+t*A)
                assert np.max(abs(pr-K[0]))<1.e-12
                for k in (1,2,3):
                    diff=p-np.roll(p,k,axis=0)
                    total=abs(diff).sum()/2
                    hit=abs(K@diff).sum()/2
                    choose=(K@diff>0).astype(float)
                    assert abs((diff*(K@choose)).sum()-hit)<1.e-12
                    assert hit<=total+1.e-12
                    for tau in (lam/3,lam/2,lam):
                        q=(lam/tau)**2
                        K0=np.linalg.inv(I+(tau/eps)**2*A)
                        assert np.max(abs(K0-q*K-(1-q)*K0@K))<1.e-11
                        assert total<=(2*q-1)*hit+2*tau/eps*first+1.e-11
                        count+=1
    # Model checks on the parabolic scaling, no physical inference.
    tests=0
    for m in (.125,.4,1.,3.):
        for s in (.375,1.,2.):
            d=scalar(m,s,s/2)
            assert 0<d['slab']<d['full']
            for lam in (.17,.5,1.3):
                # Left residual in the continuum transport, fixed finite quadrature.
                k=-expm1(-s/(2*lam))
                y=np.linspace(-40*lam,s/2,40001)
                z=s-2*y
                p=(np.exp(-abs(y)/lam)-np.exp(-abs(y-s)/lam))/(2*lam)
                val=lambda u:float(np.sum((u[1:]+u[:-1])/2)*(y[1]-y[0]))
                assert abs(val(p)-k)<1.e-6 and abs(val(p*z)-s)<3.e-6
                pay=val(p*np.sqrt(-np.expm1(-m*z*z)))
                assert pay<=k*sqrt(-expm1(-m*(s/k)**2))+1.e-6
                tests+=1
    return dict(finite=count,transport=tests,example=scalar(1,1,.5),example_bound=invert(1,1,.25))

def events():
    f=Path(__file__).with_name('events.csv')
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='78bb9de12ee61ec640fc609906ac79ebf74ea0e5619857aaf793ed4d0dbc2c88'
    data=np.loadtxt(f,delimiter=',')
    assert data.shape==(3072,12)
    result={}
    for kind,name in enumerate(('plaquette','winding')):
        u=data[data[:,1]==kind].reshape(16,96,12)
        assert np.all(u[:,:,0]==np.arange(16)[:,None])
        C=u[:,:,2:8]
        modes=np.fft.fft(C,axis=2).real/6
        assert np.max(abs(modes.sum(axis=2)-C[:,:,0]))<1.e-13
        # k=1 on L=6 gives sqrt(3)/pi for the first pair, no subtraction of other channels.
        pair=modes[:,:,1]+modes[:,:,5]
        second=modes[:,:,2]+modes[:,:,4]
        first=pair*sqrt(3)/pi
        full=(pair+second)*sqrt(3)/pi
        alternate=2/pi*np.sum(modes*abs(np.sin(2*pi*np.arange(6)/6)),axis=2)
        assert np.max(abs(full-alternate))<1.e-13
        def summarize(v):
            x=v.mean(axis=1)
            return [float(x.mean()),float(x.std(ddof=1)/4),float(x[::2].mean()),float(x[1::2].mean())]
        out=dict(D=summarize(C[:,:,0]),pair=summarize(pair),second=summarize(second),
                 first_numerator=summarize(first),all_numerator=summarize(full),
                 gap_to_self=summarize(full-C[:,:,0]*sqrt(3)/pi))
        for k,n in enumerate(('single','both','smoothed_single','smoothed_both')):
            out[n]=summarize(u[:,:,8+k])
        result[name]=out
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--bound',nargs=3,type=float,metavar=('S','SCALE','HIT'))
    x=p.parse_args()
    ans=invert(*x.bound) if x.bound else dict(controls=controls(),events=events())
    print(json.dumps(ans,indent=2,sort_keys=True))
