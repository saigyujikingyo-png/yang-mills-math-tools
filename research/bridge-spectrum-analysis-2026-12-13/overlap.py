"""Conditional-information certificate for the top thermal weight.

All candidate checks use fractions. The use of a hidden joint law in rational_test()
is for independent validation. The observable uses only densities at a point.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial
from collections import Counter


def readout(p,r,l=F(1)):
    p,r,l=map(F,(p,r,l))
    if l<=0 or min(p,r)<0:
        raise ValueError("nonnegative weights and a positive test scale required")
    if not p or not r:
        return F(0)
    y=4*l*p*r/((p+r)*(r+l*l*p))
    assert 0<=y<=1
    return y


def batch(values,l=F(1)):
    """values: (left kernel, right kernel) at the SAME observation.
    Prefix multiplication counts ordered different root indices once.
    """
    u=v=s=r=F(0)
    count=0
    for g,h in values:
        if min(g,h)<0:
            raise ValueError("density cannot be negative")
        r+=g*v+h*u
        u+=g
        v+=h
        s+=g*h
        count+=1
    if count<2:
        raise ValueError("two different root indices needed")
    return readout(s*(count-1),r,l)


def bound(mean,delta,l=F(1)):
    mean,delta,l=map(F,(mean,delta,l))
    if not (0<=mean<=1 and delta>=0 and l>0):
        raise ValueError("expected 0<=mean<=1, nonnegative KL and positive scale")
    return max(F(0),mean-l*delta/2)**2


def compositions(n,k):
    if k==1:
        yield (n,)
    else:
        for j in range(n+1):
            for c in compositions(n-j,k-1):
                yield (j,)+c


def empirical(roots,n,l,diagonal=False):
    # Independent noiseless point reports sampled from an exact finite law.
    left=sorted({x for x,y in roots})
    right=sorted({y for x,y in roots})
    mu=F(0)
    total=F(0)
    for counts in compositions(n,len(roots)):
        likelihood=F(factorial(n))
        for p,k in zip(roots.values(),counts):
            likelihood*=p**k/factorial(k)
        seq=[z for z,c in zip(roots,counts) for _ in range(c)]
        count=Counter(seq)
        row,col=Counter(x for x,y in seq),Counter(y for x,y in seq)
        for x,y in product(left,right):
            p=F(count[x,y],n)
            if diagonal:
                r=F(row[x]*col[y],n*n)
                v=readout(p,r,l)
            else:
                r=F(row[x]*col[y]-count[x,y],n*(n-1))
                v=batch(((F(xx==x),F(yy==y)) for xx,yy in seq),l)
                assert v==readout(p,r,l)
            mu+=likelihood*(p+r)*v/2
        total+=likelihood
    assert total==1
    return mu


def rational_test():
    # A true two-by-two half transfer and a reporting channel.
    count=0
    for a,d,b in product(range(1,6),range(1,6),range(4)):
        if a*d<b*b:
            continue
        W=[[a,b],[b,d]]
        H=sum(x*x for row in W for x in row)
        for m in (0,1,2):
            # Add independent flips at each end. This is a noisy report.
            chan=[[F(4-m,4),F(m,4)],[F(m,4),F(4-m,4)]]
            full={(x,y,c,e):F(W[x][y]**2,H)*chan[x][c]*chan[y][e]
                  for x,y,c,e in product(range(2),repeat=4)}
            def prob(**k):
                return sum(t for z,t in full.items()
                           if all(z['xyce'.index(key)]==value for key,value in k.items()))
            px=[prob(c=i) for i in (0,1)]
            ce=[[prob(c=i,e=j) for j in (0,1)] for i in (0,1)]
            tau=F(-1)
            for (x,y,c,e),p in full.items():
                if p:
                    q=ce[c][e]*prob(x=x,c=c)*prob(y=y,e=e)/(px[c]*px[e])
                    tau+=p*p/q
            assert tau>=0
            for l in (F(1,4),F(3,5),F(1),F(5,4),F(3)):
                f=F(0)
                for c,e in product(range(2),repeat=2):
                    p=ce[c][e]
                    q=px[c]*px[e]
                    f+=readout(p,q,l)*(p+q)/2
                # log(1+chi2)<=chi2. Compare against lambda_max(W)^2/H
                # without floating roots or a true dominant eigenvector.
                q=bound(f,tau,l)
                x=2*q*H-H
                assert x<=0 or x*x<=(a+d)**2*((a-d)**2+4*b*b)
                count+=1
    return count


def verify():
    n=rational_test()
    # Uniform diagonal k=4 saturates the scaled rational law for l=1/2.
    p={(i,i):F(1,4) for i in range(4)}
    q=[empirical(p,m,F(1,2)) for m in (2,3,4,5,6,7,8)]
    assert all(u<=v for u,v in zip(q,q[1:]+[F(1,2)]))
    # Including the diagonal index biases independence. With one root k=4
    # gives mean 1 at l=1 and incorrectly certifies top weight 1.
    wrong=empirical(p,1,F(1),True)
    assert wrong==1 and bound(wrong,F(0))>F(1,4)
    # A strictly positive non-uniform interior law and noisy mixture.
    positive={(0,0):F(3,8),(1,0):F(1,8),(0,1):F(1,8),(1,1):F(3,8)}
    w=[empirical(positive,m,F(1)) for m in (2,3,4,5,6)]
    assert all(u<=v for u,v in zip(w,w[1:]+[F(14,15)]))
    for l in (F(1,4),F(1),F(4)):
        values=[(F(2,7),F(5,7)),(F(2,5),F(3,17)),(F(3,2),F(1,3))]
        p0=sum(g*h for g,h in values)/3
        q0=sum(v[0]*w[1] for i,v in enumerate(values) for j,w in enumerate(values) if i!=j)/6
        assert batch(values,l)==readout(p0,q0,l)
    return dict(test_cases=n,diagonal=[str(x) for x in q],interior=[str(x) for x in w],
                wrong=str(wrong),correct="1/4")


if __name__=='__main__':
    print(verify())
