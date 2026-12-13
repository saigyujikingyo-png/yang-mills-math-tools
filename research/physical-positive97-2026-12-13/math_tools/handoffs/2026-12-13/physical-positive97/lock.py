"""Directed rational bounds for frozen raw stars and checks of two obstructions."""
from fractions import Fraction as F
from math import comb
import numpy as np


def mul(p, q):
    out = [F(0)]*(len(p)+len(q)-1)
    for i,u in enumerate(p):
        for j,v in enumerate(q):
            out[i+j] += u*v
    return out


def charges(beta, depth=14):
    # Write a(beta*sqrt(x)) as a polynomial plus a uniform positive tail.
    terms = [F(1)]
    for j in range(1,depth+2):
        terms.append(terms[-1]*beta*beta/(4*j*(j+1)))
    ratio = beta*beta/(4*(depth+2)*(depth+3))
    assert 0 < ratio < 1
    tail = terms.pop()/(1-ratio)
    base = sum(terms)
    moments = [F(1)]
    for j in range(12*depth):
        moments.append(moments[-1]*F(3+2*j,6+2*j))
    # Binomial telescoping bounds the full-power remainder by k*tail/base.
    # Positive truncated series to powers k are integrated exactly.
    poly = [F(1)]
    for k in range(1,13):
        poly = mul(poly,terms)
        if k not in (6,12):
            continue
        val = sum(t*m for t,m in zip(poly,moments))
        lo = val/(base+tail)**k
        hi = val/base**k+k*tail/base
        assert lo < hi < 1 and hi-lo < F(1,10**16)
        U = (hi*10**12).__ceil__()
        assert hi < F(U,10**12) < lo+F(2,10**12)
        yield k,F(U,10**12)


def frozen(m, damages, w):
    # Return the exact optimal random sample size, charging no union bound.
    k=damages
    assert 0 <= k <= m
    n=max(0,m-(F(k,1)/(1-w)).__floor__())
    n=min(n,m-k)
    def value(t):
        return F(comb(m,t),comb(m-k,t))*w**t
    price=value(n)
    for j in {n-1,n+1} & set(range(m-k+1)):
        assert price<=value(j)
    return n,price


def scientific(q):
    # Exact two upper significant digits, even beyond IEEE-754 range.
    assert 0 < q <= 1
    j=1
    while q*10**j<10:
        j+=1
    a=(q*10**j).__ceil__()
    assert F(a-1,10**j) < q <= F(a,10**j)
    return str(a)+"e-"+str(j)


def tables():
    rows=[]
    for b in ('2','2.299188','2.510363'):
        for k,w in charges(F(b)):
            basic=w**864
            damage=[]
            for j in (0,1,6,216,432,648,720,800,864):
                n, c=frozen(864,j,w)
                damage.append([j,n,scientific(c)])
            target=F(1,2**28)
            # h(x)/log(2) <= x*(l+2) for x<=2**(-l) and l>=1.
            # l=34 suffices. A plain z certificate needs 2**(-58).
            assert F(34+2,2**34) < target
            def exp_bound(value):
                n=value.__floor__()
                assert n>0
                j=len(str(n))-1
                assert 10**j<=n<10**(j+1)
                return j
            rows.append(dict(beta=b, faces=k,
                bound_pico=int(w*10**12),
                one_side_or_both=scientific(basic),
                path_min_log10=exp_bound(2*(target/basic-1)),
                posterior_min_log10=exp_bound(F(1,2**58)/basic),
                entropy_min_log10=exp_bound(F(1,2**34)/basic),
                adapt=damage))
    return rows


def subset_checks():
    total=0
    for m in range(1,24):
        for k in range(m+1):
            for a in (F(1,11),F(1,5),F(2,7),F(3,4),F(97,100)):
                n,f=frozen(m,k,a)
                assert f==min(a**j*F(comb(m,j),comb(m-k,j)) for j in range(m-k+1))
                total+=1
    for n in range(1,9):
        for i in range(1<<n):
            hist=[0]*(n+1)
            for j in range(1<<n):
                if i&j==0:
                    hist[j.bit_count()]+=1
            assert hist==[comb(n-i.bit_count(),j) for j in range(n+1)]
    return total


def path_checks():
    count=0
    for size in (16,27,32,72):
        for mode in (0,1):
            for trial in range(17):
                i=np.arange(size)
                u=np.exp(-((i*13+trial*7)%size)/6)
                v=np.exp(-((i*11+trial*19+5)%size)/5)
                u/=np.linalg.norm(u)
                v/=np.linalg.norm(v)
                x=u.copy()
                cap=float(v@u)
                for j in range(1,11):
                    y=(j/5)**3
                    w=u+y*v if mode else np.sqrt(u*u+y*y*v*v)
                    assert np.min(w-x)>-1.e-13
                    H=(i*(trial+j+1)+j)//(1+(j%4))%(3+j%5)
                    old=float(v@x)
                    delta=0.
                    for g in np.unique(H):
                        s=H==g
                        a=w[s]
                        t=((trial+g+j)%11)/10
                        x[s]=(1-t)*x[s]+t*a*float(a@x[s])/(a@a)
                        delta+=np.linalg.norm(u[s])*np.linalg.norm(v[s])/2
                    cap+=delta
                    assert v@x<=min(old+delta,cap)+1.e-12
                    count+=1
    return count


def run():
    return dict(scalar=tables(),subset_checks=subset_checks(),path_checks=path_checks())


if __name__=='__main__':
    print(run())
