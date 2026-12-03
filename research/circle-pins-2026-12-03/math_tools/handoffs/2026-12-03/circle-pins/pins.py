"""Single-row estimator and exact five-circle / per-chord sufficient bounds."""
from fractions import Fraction as F
import argparse
import json
import numpy as np
from scipy.special import ive,kve

def drift(v):
    v=np.asarray(v,dtype=float)
    t=np.linalg.norm(v)
    if t==0:return np.zeros_like(v)
    return v*(ive(2,t)/ive(1,t)/t)

def radius(beta,u):
    if beta<=0 or not 0<u<1:raise ValueError("positive coupling and open unit draw required")
    return 12*beta*(2*u if u<.5 else 1/(2-2*u))

def one_row(beta,r,theta,pins,majorant=False):
    """Two independent conditional pairs at fixed prefix, r and theta are required."""
    v=np.asarray(theta,dtype=float);x=np.asarray(pins,dtype=float)
    if beta<=0 or r<=0 or v.shape!=(4,) or abs(np.linalg.norm(v)-1)>1.e-10:
        raise ValueError("expected positive beta, radius and unit direction")
    if x.shape!=(2,2,4) or not np.isfinite(x).all() or not np.isfinite(v).all() or np.max(np.linalg.norm(x,axis=2))>6*beta+1.e-10:
        raise ValueError("expected two pairs of four-component Wilson staples including beta")
    R=12*beta
    u=r*v
    z=[drift(u+a)-drift(u+b) for a,b in x]
    k=.5 if majorant else r*ive(1,r)*kve(1,r)
    raw=float(2*R*k*np.dot(z[0],z[1])/min(1,(R/r)**2))
    if not np.isfinite(raw) or abs(raw)>4*R+1.e-7:
        raise ArithmeticError("ill-conditioned floating row")
    return raw

def chord(N,y,z):
    if N<4 or N%2 or min(y,z)<0:raise ValueError("even spatial side and valid upper endpoints required")
    m=2*N**3+1
    return {'D_upper':str(min(F(1),2*m*y)),'delta_upper':str(min(F(1),m*z/4)),
            'D_cost':str(2*m*y),'active_chords_one_slice':m}

def subtract(X,v,w):
    if X<1 or min(v,w)<0 or max(v,w)>=1:raise ValueError("X upper, D_mid lower, D_long lower required")
    val=1-1/(X*(1-v)**2*(1-w))
    return {'D_upper':str(val),'inconsistent':val<0}

def test():
    assert chord(6,F(1,866),F(1,433))['delta_upper']=='1/4'
    assert subtract(F(2),F(0),F(0))['D_upper']=='1/2'
    assert subtract(F(1),F(1,10),F(1,10))['inconsistent']
    rng=np.random.default_rng(615097)
    for i in range(512):
        beta=rng.uniform(.1,10)
        p=rng.normal(size=(2,2,4))
        p*=6*beta/np.linalg.norm(p,axis=2,keepdims=True)
        x=rng.normal(size=4);x/=np.linalg.norm(x)
        r=radius(beta,rng.uniform())
        h=one_row(beta,r,x,p)
        t=p.copy();t[0]=t[0,::-1]
        assert abs(h+one_row(beta,r,x,t))<1.e-8
        assert abs(h)<=abs(one_row(beta,r,x,p,True))+1.e-8

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='mode',required=True)
    a=sub.add_parser('chord')
    a.add_argument('N',type=int);a.add_argument('y',type=F);a.add_argument('z',type=F)
    b=sub.add_parser('subtract')
    for name in ('X','v','w'):b.add_argument(name,type=F)
    sub.add_parser('test')
    args=parser.parse_args()
    if args.mode=='test':
        test();print('512 coefficient tests passed')
    else:
        res=chord(args.N,args.y,args.z) if args.mode=='chord' else subtract(args.X,args.v,args.w)
        print(json.dumps(res,indent=2))
