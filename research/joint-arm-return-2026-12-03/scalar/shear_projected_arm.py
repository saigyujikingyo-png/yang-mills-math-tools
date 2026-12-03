"""Signed physical-bridge accounting. No sampling or updates to an existing ensemble."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

import numpy as np
from . import shear_joint_audit as archive


def audit():
    results=archive.physical()
    report=archive.load('bridge-analysis.json')
    t=archive.load('bridge-frozen.json')
    data=archive.read(archive.STAGE/'bridge-validation.npz',report)
    for box,x in zip(('4','6'),data):
        weights=list(map(Q,t['boxes'][box]['weights']))
        assert not any(weights[3:])
        c=np.array(weights[:3],float)
        R=x[:,:,1,:3]@c
        gram=np.zeros((*R.shape,3,3))
        assert np.array_equal(x[:,:,0,3:15],x[:,:,1,3:15])
        for j,(u,v) in enumerate(((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))):
            gram[:,:,u,v]=gram[:,:,v,u]=x[:,:,1,3+j]
        C=c@gram@c
        diag=np.diagonal(gram,axis1=-1,axis2=-2)@(c*c)
        row=2*R-C
        frozen=report['boxes'][box]
        check=results[box]['signed_witness']
        assert abs(float(row.mean())-check['mean'])<1e-18
        assert abs(float(C.mean())-frozen['signed_cost']['mean'])<1e-18
        assert check['lower']<0<check['upper']
        results[box].update(dict(mean_2R=float(2*R.mean()),mean_C=float(C.mean()),
             word_diagonal_only=float(diag.mean()),signed_word_cross=float((C-diag).mean()),
             frames=int(C.size),split_G_and_noise_available=False))
    return results


def binary():
    """An exactly enumerable reversible process. Include both sides of the score."""
    count=0
    for rho,s in product((Q(1,5),Q(1,2),Q(4,5)),(1,2,3,4)):
        paths=[]
        for x in product((-1,1),repeat=2*s+1):
            p=Q(1,2)
            for a,b in zip(x,x[1:]):
                p*=(1+rho*a*b)/2
            paths.append((p,x))
        for coef,val in ((Q(1),Q(1,2)),(Q(-1,4),Q(2,3)),(Q(0),Q(-1))):
            L=coef*(1-rho*rho)/(1+rho*rho)
            C=N=R=G=tail=Q(0)
            pairs={}
            for p,x in paths:
                root=x[s]
                f=val*root
                Fm,Fp=[-coef*rho*x[s+t]/(1+rho*rho) for t in (-1,1)]
                A=coef*root+Fm+Fp
                Zm,Zp=coef*root+2*Fm,coef*root+2*Fp
                C+=p*A*A
                G+=p*Zm*Zp
                N+=p*(Fp-Fm)**2
                R+=p*f*A
                # E[f-Z+ | X_s]=(val+L) rho^s X_s.
                tail+=p*(f-Zp-(val+L)*rho**s*x[-1])**2
                key=x[0],x[-1]
                w,h,a=pairs.get(key,(Q(0),)*3)
                pairs[key]=w+p,h+p*f,a+p*A
            assert all(v[2]==0 for v in pairs.values())
            V=val**2-sum(h*h/w for w,h,a in pairs.values())
            assert C==G+N and G==L*L and R==val*L
            assert V>=2*R-C
            assert 2*R-C==val**2-(val-L)**2-N
            energy=val**2*(1-rho**(2*s))
            base=2*R-C+(rho**s*L)**2
            residual=(val-L)**2*(1-rho**(2*s))/2
            assert energy==base+residual+tail/2
            assert energy>=2*R-C+N/2
            # Both ends have binary symmetric channel rho^s. Use the exact
            # retention in this control, with no auxiliary wall information.
            x=rho**(2*s)
            retention=(1-x)/(1+x)
            assert V==val**2*retention
            lost=N-L**2*(3*x-x*x)/2
            assert lost>=0
            for theta in (Q(1,5),Q(2,3),Q(1)):
                t=(1-theta)*retention
                full=2*R-C+t*(val-L)**2-(1/theta-1)*lost
                assert V>=full
                for v in (Q(-1),Q(1,4),Q(2)):
                    via=2*R-C+t*(2*v*(R-G)-v*v*C)-(1/theta-1)*lost
                    direct=2*(1+t*v)*R-(1+t*v)**2*C
                    assert V>=direct>=via and full>=via
            count+=1
    return count


def row(R,C,lag,rx,cross,cost,coeff,v,lower):
    """Use a fixed vector and x-even score multiplier on the same vacuum. Real entries.
    The full bridge uses the first row. Four-step energy also admits the second.
    """
    n=len(coeff)
    assert len(R)==len(cross)==len(C)==len(lag)==n
    assert all(len(r)==n for r in [*C,*lag])
    assert 0<=lower<=1
    inner=lambda a:sum(x*y for x,y in zip(coeff,a))
    quad=lambda m:sum(x*inner(a) for x,a in zip(coeff,m))
    first=2*inner(R)-quad(C)
    # Do not divide by the residual cost or truncate a possibly negative sample.
    new=first+quad(lag)+lower*(v*(rx-inner(cross))-v*v*cost/2)
    return first,new


def signed_control():
    C=[[Q(4),Q(-1)],[Q(-1),Q(3)]]
    t=[Q(1,2),Q(-1,3)]
    lag=[[Q(1,8),Q(-1,16)],[Q(-1,16),Q(1,10)]]
    a,b=row([Q(1),Q(-2)],C,lag,Q(2),[Q(1),Q(3)],Q(4),t,Q(1,8),Q('0.428381834200'))
    diag=2*(t[0]-2*t[1])-4*t[0]**2-3*t[1]**2
    assert diag-a==Q(1,3)
    # These are test inputs for the signed compiler, not physical estimates.
    return dict(full=str(a),energy=str(b),diagonal_overstatement=str(diag-a))


if __name__=='__main__':
    print(json.dumps(dict(reused=audit(),binary= binary(),compiler=signed_control()),indent=2))
