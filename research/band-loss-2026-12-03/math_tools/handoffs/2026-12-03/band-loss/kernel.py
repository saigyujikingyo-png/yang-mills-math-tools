"""Finite controls for deletion, signed cyclic sums, time ordering and merged columns."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod, ceil
import json


def deleted(n,a):
    # Finite group Z/2. The edge factor k has mean 1 under the uniform law.
    vals=(-1,1)
    m=lambda x: 1 if x<0 else 2
    k=lambda x,y: 1+a*x*y
    weights={w:prod(m(x)**2*k(x,w[i-1]) for i,x in enumerate(w))
             for w in product(vals,repeat=n)}
    raw={w:sum(m(z)**2*k(z,w[-1]) for z in vals)/(2*m(w[0])**2*k(w[0],w[-1]))
         for w in weights}
    def E(f,event=lambda w:True):
        return sum(b*f(w) for w,b in weights.items() if event(w))/sum(
            b for w,b in weights.items() if event(w))
    M=n//2
    den=E(lambda w:raw[w])
    assert den==E(lambda w:1/k(w[0],w[1]))
    per={z:E(lambda w:raw[w],lambda w:w[M]==z) for z in vals}
    assert per[-1]!=per[1]
    # Recompute h=m*T^M in the opposite half, instead of reusing the raw weight.
    T={(x,y):m(x)*m(y)*k(x,y) for x in vals for y in vals}
    powers=T
    for _ in range(1,M):
        powers={(x,y):sum(powers[x,j]*T[j,y] for j in vals) for x,y in T}
    h={(x,z):m(x)*powers[x,z] for x,z in T}
    W={(x,z):sum(h[i,z] for i in vals)/(2*h[x,z]) for x,z in T}
    for x,z in T:
        assert W[x,z]==E(lambda w:raw[w],lambda w:w[0]==x and w[M]==z)
    true=lambda w:W[w[0],w[M]]/den
    false=lambda w:W[w[0],w[M]]/per[w[M]]
    assert E(true)==E(false)==1
    # Test f(X_0)=X_0, and on all future cuts f(X_j)=X_j.
    assert E(lambda w:true(w)*w[0]**2)==1
    for j in range(1,M+1):
        target=a*E(lambda w:w[1]*w[j]/k(w[0],w[1]))/den
        assert E(lambda w:true(w)*w[0]*w[j])==target
    leak=E(lambda w:(false(w)-true(w))*w[0]*w[M])
    assert leak
    return str(leak)


def cyclic():
    count=0
    for L in [4,8,12,24,48,128,256]:
        for plus in [Q(-1),Q(1)]:
            pts=[Q(1,3),Q(7,8),Q(1),Q(15,14),Q(11,3)]
            weights=[a/(1+y**L) for a,y in zip((Q(1),Q(-3,2),plus,Q(-2),Q(1,5)),pts)]
            c=[sum(a*y**j for a,y in zip(weights,pts)) for j in range(L+1)]
            cap=sum(abs(a)*(1+y**L) for a,y in zip(weights,pts))
            u=max(map(abs,c))
            for real,im,sigma in ((-1,0,Q(1)),(0,1,Q(1,2))):
                r=t=0
                for v in reversed(c[:-1]):
                    r,t=v+real*r-im*t,im*r+real*t
                assert r*r+t*t<=(cap/sigma)**2
                J=ceil(4/sigma)
                for m in range(1,8):
                    s=m*(J-1)
                    budget=2*s*u+cap/(2**m*sigma)
                    assert r*r+t*t<=budget**2
                    count+=1
    return count


def choice(beta,sigma,first):
    # A cheap upper bound for the logarithmic cutoff. No high-degree sampling.
    J=ceil(4/sigma)
    def log2up(v):
        assert v>=1
        return (ceil(v)-1).bit_length()
    ell=ceil(68*beta)
    for _ in range(80):
        t=ell/beta
        m=ell*log2up(2*t)+ceil(18*beta)+log2up(2*(ell+1)/sigma)
        s=(J-1)*m
        if 4*first*t*t>(2*s+2)*Q(72,25):
            return ell,m
        ell*=2
    raise AssertionError('no order found')


def path():
    # For every integer table the incidence graph is a disjoint union of paths.
    # On a path with j columns, det(E*E)=j+1. Check it and a rational floor.
    count=0
    for k in range(1,9):
        for ts in combinations(range(8),k):
            for step in range(1,5):
                graph=set(ts)
                lengths=[]
                for i in ts:
                    if i-step in graph:continue
                    j=1
                    while i+step*j in graph:j+=1
                    lengths.append(j)
                    a,b=1,2
                    for _ in range(1,j):a,b=b,2*b-a
                    assert b==j+1
                    # lambda_min >= 4/(k+1)^2 via the tridiagonal leading minors.
                    d=2-Q(4,(k+1)**2)
                    a,b=1,d
                    for u in range(j):
                        assert b>=0
                        if u<j-1:assert b>0
                        a,b=b,d*b-a
                assert sum(lengths)==k
                count+=1
    return count


def det(A):
    if not A:return Q(1)
    return sum((-1)**i*v*det([r[:i]+r[i+1:] for r in A[1:]]) for i,v in enumerate(A[0]))


def space():
    vals=[Q(1),Q(1,2),Q(-1,2),Q(-1),Q(-1,2),Q(1,2)]
    points=[(t,Q(1,2)+t/4,Q(1)) for t in vals]+[(Q(1),Q(7,8),Q(1,10**6))]
    assert all(x-Q(1,2)-t/4==0 for t,x,_ in points[:-1])
    assert points[-1][1]-Q(1,2)-Q(1,4)==Q(1,8)
    A=[[Q(0)]*4 for _ in range(4)]
    for t,x,wt in points:
        v=[Q(1),t,x*x,t*x*x]
        for i,j in product(range(4),repeat=2):
            A[i][j]+=wt*(Q(4,5)-x)*v[i]*v[j]
    minors=[det([r[:i] for r in A[:i]]) for i in range(1,5)]
    assert min(minors)>0
    return list(map(str,minors))


def time():
    cases=0
    for h in (1,2,4):
        for weights in ([1,3,4,1,9],[11,7,5,2,1],[1,0,0,0,1]):
            c=[sum(w*Q(i,6)**r for i,w in enumerate(weights,1)) for r in range(25)]
            tables=list(combinations(range(9),2))
            for j in range(41):
                q=Q(j,40)
                def test(a,b):
                    s=lambda k:q*c[k]-c[k+h]
                    return s(a*2)>=0 and s(b*2)>=0 and s(a*2)*s(b*2)>=s(a+b)**2
                ok={t:test(*t) for t in tables}
                for a,b in tables:
                    for z in ((a+1,b),(a,b+1)):
                        if z in ok:
                            assert ok[a,b] or not ok[z]
                            cases+=1
    return cases


def run():
    bets=(Q(2),Q('2.299188'),Q('2.510363'),Q(4))
    sel={f'{b},{s},{a}':choice(b,s,a) for b in bets for s in (Q(1),Q(1,2),Q(1,8))
         for a in (Q(1),Q(1,5))}
    neg={f'{n},{a}':deleted(n,a) for n in (4,6,8) for a in (Q(1,5),Q(1,2),Q(5,6))}
    return dict(wrong_antipode_error=neg,cyclic_checks=cyclic(),orders=sel,
                shifted_tables=path(),partial_space_minors=space(),ordered_pairs=time())


if __name__=='__main__':print(json.dumps(run(),indent=2))
