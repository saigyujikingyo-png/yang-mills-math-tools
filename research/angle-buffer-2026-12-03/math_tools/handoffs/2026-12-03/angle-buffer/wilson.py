"""Retrospective ordinary Wilson test. Only use the two fixed angular-pairs archives."""
from fractions import Fraction as Q
import json
from pathlib import Path
import math
import numpy as np
from scipy.stats import t
from scipy.special import stdtrit

ROOT = Path(__file__).resolve().parent.parent / 'angular-pairs'
UNIT = 10**14
SHIFT = .02
OTHER = .005/22
P, D = (t.isf(x,47) for x in (SHIFT, OTHER))
for x,y in ((P,SHIFT),(D,OTHER)):
    assert abs(x + stdtrit(47,y)) < 1e-10
assert 2*(Q(1,50)+22*Q(1,4400)) == Q(1,20)


def bound(a, mult=D, sign=1):
    """Lower for sign 1, upper for sign -1. Integer units 1e-14."""
    return sign*math.floor((sign*np.mean(a)-mult*np.std(a,ddof=1)/math.sqrt(len(a)))*UNIT)


def corner(m):
    a, b = bound(m[:,0,0]), bound(m[:,1,1])
    h = max(-bound(m[:,0,1]), bound(m[:,0,1],sign=-1))
    return dict(guard=[a,b,h], passed=a>0 and b>0 and a*b>h*h,det=a*b-h*h,
                mean=m.mean(axis=0).tolist(), chain_se=(m.std(axis=0,ddof=1)/math.sqrt(48)).tolist())


def row(c,v,pos,copies=1):
    def arc(i):
        return v[min(i,8-i)]
    def arr(x):
        return np.array(x).transpose(2,0,1)
    k = arr([[v[abs(i-j)] for j in pos] for i in pos])
    k0 = arr([[arc(i+j) for j in pos] for i in pos])
    l = arr([[arc(i+j) for j in (1,2)] for i in pos])
    d = arr([[c[2],c[3]], [c[3],c[4]]])
    return k0+(k-k0)/copies,l,d


def paid(c,v,pos,copies,x,s,denom):
    k,l,d=row(c,v,pos,copies)
    x=np.array(x,dtype=float)
    change=np.array([[1,-s],[0,1]])
    r=l.transpose(0,2,1)@x+x.T@l-x.T@k@x
    out=change.T@(r-d/denom)@change
    for u in (np.array([1,0]),np.array([0,1]),np.array([1,-2])):
        y=change@u
        w=x@y
        expected=2*(l@y)@w-(k@w)@w-(d@y)@y/denom
        assert np.max(np.abs((out@u)@u-expected)) < 1e-16
    return corner(out)


def diag(c,v,pos,copies):
    k,l,d=[m.mean(axis=0) for m in row(c,v,pos,copies)]
    assert np.linalg.eigvalsh(d)[0] > 0
    if np.linalg.eigvalsh(k)[0] <= 0:
        return dict(indefinite_K=float(np.linalg.eigvalsh(k)[0]))
    y=np.linalg.solve(np.linalg.cholesky(d),l.T)
    return np.linalg.eigvalsh(y@np.linalg.solve(k,y.T)).tolist()


def case(side):
    raw = np.load(ROOT/('box%d.npz'%side),allow_pickle=False)['x']
    assert raw.shape == (48,48,2,5,3)
    c,b,_ = raw[:,:,1].mean(1).transpose(2,1,0)
    v = c-b
    # A one-step change of cut. Negative words must avoid the last step.
    z=-1/16
    sd=(c[2]+2*z*c[3]+z*z*c[4])/64-(v[4]+2*z*v[3]+z*z*v[2])
    a=bound(sd,P)
    x=-19/500
    alpha=3/40
    den=bound((4*alpha*c[3]-2*alpha**2*c[2])/(1+2*alpha**2)+2*x*c[3]+x*x*c[2])
    kd=bound(v[0]-2*v[1]-v[2])
    _,l,_=row(c,v,[0,1,2,3])
    resp=l@np.array([x,1])
    ub=[max(-bound(w),bound(w,sign=-1)) for w in resp.T]
    assert den>0 and kd>0
    cap=Q(sum(z0*z0 for z0 in ub),den*kd)
    xmat=[[.028,.0011],[0,.031]]
    proj=paid(c,v,[0,3],2048,xmat,.037,32)
    small=paid(c,v,[0,3],512,[[.028,.0011],[0,.016]],.037,64)
    old=paid(c,v,[0,4],1,[[.0282,.00109],[.00006,.00109]],.038,64)
    # Retain unguarded alternatives only as diagnostics.
    descr={}
    for pos in ([0,1],[0,1,2,3],[0,3],[0,4]):
        for copies in (1,512,2048,math.inf):
            descr[str(pos)+' '+str(copies)] = diag(c,v,pos,copies)
    h=raw[:,:,1].reshape(-1,5,3).transpose(2,1,0)
    vc=h[0]-h[1]
    # Build every linear combination on individual frames as an independent check.
    p0=paid(h[0],vc,[0,3],2048,xmat,.037,32)
    assert np.max(abs(np.array(p0['mean'])-np.array(proj['mean'])))<1e-16
    assert all(j['passed'] for j in (proj,small,old)) and a>0 and 10*64*cap < 1
    return dict(shift_guard=a,shift_mean=float(np.mean(sd)),shift_se=float(sd.std(ddof=1)/48**.5),
                shift_tails=float(t.sf(sd.mean()/sd.std(ddof=1)*48**.5,47)),
                cD_guard=den,k_guard=kd,resp_guard=ub,cap_fraction=str(cap),
                cap=float(cap),fail_copies=(cap.denominator-1)//(64*cap.numerator),
                projected_512=small,projected_2048=proj,old_endpoints=old,diagnostic_only=descr)


def roundall(x):
    if isinstance(x,dict):return {k:roundall(v) for k,v in x.items()}
    if isinstance(x,list):return [roundall(v) for v in x]
    if isinstance(x,float):return float('%.10g'%x)
    return x


if __name__=='__main__':
    print(json.dumps(roundall(dict(critical=[P,D],boxes={n:case(n) for n in (8,12)})),indent=2))
