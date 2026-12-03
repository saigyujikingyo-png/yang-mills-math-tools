"""Cubic multiplicity, outward-rounded axis constants and finite positive-kernel controls."""
from pathlib import Path
from itertools import permutations, product
from fractions import Fraction as F
from decimal import Decimal
from math import factorial
import sys
import json
import numpy as np

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'adaptive-seed'))
from seed import I,show


def orbit_counts(L,h):
    seen=set()
    counts={}
    lifted={}
    for k in product(range(L),repeat=3):
        if k in seen:
            continue
        orbit={tuple(i*j%L for i,j in zip(p,s)) for p in permutations(k)
               for s in product((-1,1),repeat=3)}
        seen.update(orbit)
        kind='even' if any(h*a%L for a in k) else 'extra' if any((k[i]+k[j])%L
                     for i,j in [(0,1),(0,2),(1,2)]) or any(2*a%L for a in k) else 'missed'
        if kind=='even':
            assert len(orbit)>=6
            N=L//h
            sh=tuple(sorted(min(i%N,(-i)%N) for i in k))
            lifted[sh]=min(len(orbit),lifted.get(sh,100))
        elif kind=='extra':
            assert len(orbit)>=3
        else:
            assert len(orbit)==1
        counts.setdefault(kind,{}).setdefault(len(orbit),0)
        counts[kind][len(orbit)]+=1
    assert len(seen)==L**3 and counts['missed']=={1:2}
    for shape,mult in lifted.items():
        d=6*2**sum(i>0 for i in shape)
        for s in set(shape):
            d//=factorial(shape.count(s))
        assert d==mult
    if L//h==6:
        assert lifted[(3,3,3)]==8
    # Even spatial centre flips detect exactly the two three-element charge orbits.
    flips=[t for t in product((0,1),repeat=3) if sum(t)%2==0]
    for e in product((0,1),repeat=3):
        hit=any(sum(i*j for i,j in zip(e,t))%2 for t in flips)
        assert hit==(len(set(permutations(e)))==3)
    return counts


def vertex(b,c,rates):
    def objective(g,rate):
        odds=c/(1-rate-c)
        d=odds/g
        return 2/b*(1+g*d.power(b)).ln()-(1+g*d*d).ln()
    R=c/(1-c-rates[48])
    rb=R.power(b)
    curvature=(b-1-rb)*R.power(b-2)/((1+rb)*(1+rb))
    assert curvature.low>1
    out={}
    for k,r in rates.items():
        gap=objective(1,I(0))-objective(k,r)
        assert gap.low>0
        out[k]=show(gap.low)
    return dict(curvature_lower=show(curvature.low),log_slack=out)


def transport(fine):
    labels=(3,6,8,12,24,48)
    rates=('.105','.170','.196','.232','.290','.343') if fine else ('.215','.329','.371','.427','.511','.583')
    rates=dict(zip(labels,map(I,rates)))
    if not fine:
        return vertex(I(4)/3,I('.03158'),rates)
    pts=[Decimal('1.13636')+i*Decimal('.0000001') for i in range(101)]
    pieces=[vertex(I(l,h),I('.032217'),rates) for l,h in zip(pts,pts[1:])]
    return dict(curvature_lower=min(x['curvature_lower'] for x in pieces),
                log_slack={i:min(x['log_slack'][i] for x in pieces) for i in labels})


def rational():
    # Finite vertical fibre, normalized predictors h,h' and true conditional probabilities from squares.
    # Quadratic majorant and tiny spectral residual both have exact algebraic checks below.
    trials=0
    strict=0
    for n in [2,3,4,6]:
        for j in range(1,17):
            h=[F(40+(j*i)%11) for i in range(n)]
            g=[F(40+(j+3*i)%13) for i in range(n)]
            a=[F(2+(3+j*i)%9) for i in range(n)]
            mean=lambda ar:sum(ar)/n
            h=[s/mean(h) for s in h]
            g=[s/mean(g) for s in g]
            rho=mean([s*t for s,t in zip(h,g)])/mean([s*s for s in h])
            b=mean(a)
            E=mean([(x-b*s)**2/s for x,s in zip(a,h)])
            B=mean([x*x for x in a])
            A=mean([x*x*t/s for x,s,t in zip(a,h,g)])
            assert E==mean([x*x/s for x,s in zip(a,h)])-b*b>=0
            assert A-rho*B==mean([(t/s-rho)*(x-b*s)*(x+b*s) for x,s,t in zip(a,h,g)])
            # At any trial grid point the sufficient rank-one inequality is exact over rationals.
            alpha=F(329,1000)
            for anchor in (F(1),F(99,100)):
                for ell in range(85,116,3):
                    v=F(ell,100)
                    for cap in (F(1,1000),F(1,100),F(1,10)):
                        d=[cap+alpha/s-2*(1-anchor/v)*(t/s-v*anchor) for s,t in zip(h,g)]
                        if min(d)>0 and alpha*mean([1/x for x in d])<=1:
                            assert mean([x*x*y for x,y in zip(a,d)])>=alpha*b*b
                            assert 2*(1-anchor/v)*(A-v*anchor*B)-alpha*E<=cap*B
                            strict+=1
                        trials+=1
    assert strict>0
    # Positive one-dimensional momentum corner.
    r=F(1,20)
    assert (1-r)**2+r*r>(1-r)**2+r*r/6
    # On C2 x C2 the amplitude 1+a*u+b*u*v has no v-only Fourier term.
    a=b=F(1,4)
    eta=F(1,18)
    mu=2*a*b/(1+a*a+b*b)
    delta=(mu*eta-eta*eta)/(1-eta*eta)
    assert mu==F(1,9) and delta==F(1,323)
    assert sum((1+a*u+b*u*v)**2*(1-1/(1+eta*v)) for u,v in product((-1,1),repeat=2))/(4*(1+a*a+b*b))==delta
    return dict(grid_points=trials,certified=strict,false_sector_gain=str(delta))


def split(A,B):
    """All prefixes, in the printed state order, for two finite measures on four points."""
    masses=(A.sum(),B.sum())
    root=(np.sqrt(masses[0])-np.sqrt(masses[1]))**2/2
    out=upper=0.
    for slc,width in [(slice(None),2),(slice(0,2),1),(slice(2,4),1)]:
        x=A[slc].reshape(2,width).sum(1)
        y=B[slc].reshape(2,width).sum(1)
        h=np.sum((np.sqrt(x/x.sum())-np.sqrt(y/y.sum()))**2)/2
        out+=np.sqrt(x.sum()*y.sum())*h
        upper+=(x.sum()+y.sum())*h/2
    assert abs(root+out-.5*np.sum((np.sqrt(A)-np.sqrt(B))**2))<1e-12
    assert out<=upper+1e-12
    return root,out,upper


def kernel(c,v,scale):
    # The neutral label is outer and the sign is the second coordinate.
    sign=np.array([1.,-1.,1.,-1.])
    neutral=np.array([1.,1.,-1.,-1.])
    pattern=np.array([c,c,c/4,c/4])*sign
    inv=1+v*np.outer(neutral,neutral)
    factor=1+np.outer(pattern,pattern)
    K=inv*factor
    K/=np.linalg.norm(K)
    assert np.min(K)>0 and np.linalg.eigvalsh(K).min()>-1e-13
    rho=(K*K).sum(1)
    p=K*K/rho[:,None]
    h=1+(factor-1)*scale
    orbit=np.array([1,0,3,2])
    assert np.max(abs(h[:,orbit]+h-2))<1e-14 and np.min(h)>0
    Z=(p/h).sum(1)
    D=1-rho@Z
    q=1-np.linalg.norm((K+K[:,orbit])/2)**2
    loss=1-np.linalg.norm(rho@np.sqrt(p))**2
    r=1-np.linalg.eigvalsh(K)[-1]**2
    error=(rho[:,None]*(np.sqrt(p)-h*(np.sqrt(p)+np.sqrt(p[:,orbit]))/2)**2/h).sum()
    assert -1e-12<=q-D<=loss-D+1e-12 and abs(error-q+D)<1e-12
    root=exact=pred=original=0.
    for i,j in product(range(4),repeat=2):
        w=rho[i]*rho[j]
        ratio=h[j]/h[i]
        a,b,cost=split(p[i]*ratio,p[j]/ratio)
        root+=w*a
        exact+=w*b
        pred+=w*cost
        original+=w*split(p[i],p[j])[2]
    assert abs(loss-D-root-exact)<1e-12 and root+pred+1e-12>=loss-D
    # Predicted invariant marginal is realized with ordinary weights 1/h.
    g=((K*K)/h).sum(0)/(1-D)
    assert abs(g.sum()-1)<1e-12
    no_root=ray=0.
    for i in range(4):
        A=p[i]/h[i]/Z[i]
        B=h[i]*g
        assert abs(B.sum()-1)<1e-12
        rt,aff,cost=split(A,B)
        assert rt<1e-20
        no_root+=2*rho[i]*Z[i]*cost
        ray+=rho[i]*Z[i]*aff*(2-aff)
    assert abs(ray-(1-D-np.linalg.norm(K@np.sqrt(g))**2))<1e-12
    assert r-D<=ray+1e-12 and ray<=no_root-no_root**2/(4*(1-D))+1e-12
    if v==0 and scale==1:
        assert root>1e-7 and exact<1e-26 and no_root<1e-26 and abs(r-D)<1e-12
    def fmt(a):
        return 0 if abs(a)<1e-13 else float('%.11g'%a)
    return {k:fmt(vv) for k,vv in dict(D=D,q=q,r=r,L=loss,old=original,root=root,
             tilted=pred,invariant_exact=ray,invariant_upper=no_root).items()}


def examples():
    rows={}
    for c in (.25,.5,.75):
        for v in (0.,.0625,.25,.75):
            for w in (0.,.5,1.,1.25):
                ans=kernel(c,v,w)
                if c==.5 and w==1.:
                    rows[str(v)]=ans
    return rows


if __name__=='__main__':
    print(json.dumps(dict(orbits={f'{L}/{h}':orbit_counts(L,h) for L,h in [(12,2),(24,4),(16,2)]},
                      coarse=transport(False),fine=transport(True),
                      arithmetic=rational(),kernels=examples()),indent=2,sort_keys=True))
