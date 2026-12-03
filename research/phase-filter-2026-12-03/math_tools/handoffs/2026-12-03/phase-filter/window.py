"""Finite-window planning and block minimax bounds. Numerical output, not interval proof."""
import argparse
from fractions import Fraction
from math import comb, sqrt, log, exp
import json
import numpy as np

def coeffs(n,l):
    if not (1<=l<=n):raise ValueError('require 1 <= l <= n')
    return [0]*l+[(-1)**(r-l)*comb(n,r)*comb(r-1,l-1) for r in range(l,n+1)]

def floor_weight(n,l,x):
    if not (0<x<=1 and 1<=l<=n):raise ValueError('require 0 < exp(-h E) <= 1')
    return sum(comb(n,k)*x**k*(1-x)**(n-k) for k in range(l,n+1))

def logdelta(n,l,P,h,tau):
    coeffs(n,l)
    if h<=0 or tau<0:raise ValueError('invalid spacing or buffer')
    a=(P-2*tau)/h-2*n
    if a<=0:raise ValueError('shift reaches the other half')
    d=n-l+1
    return log(sum(comb(n,k) for k in range(l)))+a/2*log(a/(a+2*d))+d*log(2*d/(a+2*d))

def psi(x,t):
    if t<=0 or x<0:raise ValueError('need nonnegative Gram and positive cap')
    return x if x<=t else 2*sqrt(t*x)-t

def plan(P,h,tau,n,l,x,**opts):
    co=coeffs(n,l)
    k=floor_weight(n,l,x)
    ld=logdelta(n,l,P,h,tau)
    result={'raw':co,'l1':sum(abs(v) for v in co),'kappa_exact':str(k),
            'log_delta':ld,'last_tau':tau+2*n*h}
    if opts.get('K') is not None:
        C,K,R,theta,gram=(opts[key] for key in ('C','K','R','theta','gram'))
        if min(C,K,R)<0 or theta<=0:raise ValueError('invalid upper inputs')
        if ld < -700 or ld>700:raise ValueError('use log delta with higher precision')
        delta=exp(ld)
        cost=sum(psi(v,theta) for v in gram)
        result.update(gram_cost=cost,window_upper=min(C,
            ((sqrt(cost)+sqrt(R)+delta*sqrt(C))**2+K/(3*theta))/float(k)**2))
    return result

def positive(A):
    d,U=np.linalg.eigh(A)
    return (U*np.maximum(0,d))@U.conj().T

def check_sandwich(blocks,lam,L,c=0):
    """Return a feasible lower certificate and dual upper at a single mixture.
    Each block provides one common J, local (Y,Z list), and per-vector heat weight.
    The lists must use the same ordering. Interior gap permits noncommuting costs.
    """
    lam=np.asarray(lam,float)
    if lam.ndim!=1 or min(lam)<0 or abs(sum(lam)-1)>1e-12 or L<0 or c<0:
        raise ValueError('invalid cost scale or mixture')
    upper=mass=objective=0.
    costs=np.zeros(len(lam))
    for b in blocks:
        p=float(b['p'])
        A=np.array(b['Y'],complex)
        J=np.array(b['J'],complex)
        Z=np.array(b['Z'],complex)
        if p<=0 or A.ndim!=2 or not len(A):raise ValueError('empty block or zero weight')
        I=np.eye(len(A))
        if Z.shape!=(len(lam),*I.shape):raise ValueError('bad test list')
        for D in [J,I-J,A,*Z]:
            if D.shape!=I.shape or not np.all(np.isfinite(D)) or not np.allclose(D,D.conj().T,rtol=0,atol=1e-12) or np.linalg.eigvalsh(D)[0]<-1.e-11:
                raise ValueError('invalid positive block')
        mass+=p*len(A)
        obj=A-c*I
        objective+=p*np.trace(J@obj).real
        costs+=p*np.array([np.trace(J@z).real for z in Z])
        upper+=p*np.trace(positive(obj-L*np.tensordot(lam,Z,axes=1))).real
    if mass>1+1.e-12:raise ValueError('not absolute heat weights')
    lower=max(0.,objective-L*costs.max())
    if lower>upper+1.e-9:raise ArithmeticError('dual consistency failed')
    return dict(lower=float(lower),upper=float(upper),total_heat=mass,
                individual_costs=costs.tolist(),objective=float(objective))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    cli=p.add_subparsers(dest='mode',required=True)
    a=cli.add_parser('plan')
    for name,typ in [('P',float),('h',float),('tau',float),('n',int),('l',int),('x',Fraction)]:
        a.add_argument(name,type=typ)
    a.add_argument('--cost',type=argparse.FileType('r'))
    b=cli.add_parser('blocks')
    b.add_argument('input',type=argparse.FileType('r'))
    args=p.parse_args()
    if args.mode=='plan':
        val=plan(args.P,args.h,args.tau,args.n,args.l,args.x,**(json.load(args.cost) if args.cost else {}))
    else:val=check_sandwich(**json.load(args.input))
    print(json.dumps(val,indent=2,allow_nan=False))
