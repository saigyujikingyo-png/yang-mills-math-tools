"""Check support and orientation. The missing time couplings are not missing spatial links."""
from itertools import product,combinations
from fractions import Fraction as Q
from math import prod,comb
import json
def geometry(L):
    def add(x,i,a=1):return tuple((s+a*(j==i))%L for j,s in enumerate(x))
    def face(x,i,j):return frozenset([(x,i),(x,j),(add(x,i),j),(add(x,j),i)])
    O=(0,0,0)
    star={(x,i) for i in range(3) for x in (O,add(O,i,-1))}
    A={(x,i):face(x,i,2) for x in product(range(L),repeat=3) for i in (0,1)}
    touched={k for k,v in A.items() if star&v}
    assert len(touched)==8
    assert all(sum(i==2 and (x[0]+x[1])%2==0 for x,i in f)==1 for f in A.values())
    for e in star:
        if e[1]==2:continue
        pairs=[v for v in A.values() if e in v]
        assert len(pairs)==2 and len(pairs[0]&pairs[1])==1
        assert all(len(v&star)==2 for v in pairs)
        assert not (pairs[0]-{e})&(pairs[1]-{e})
    for (x,i),v in A.items():
        signs=prod((-1)**y[2] if k==1 else 1 for y,k in v)
        assert signs==1-2*i
    return [L,len(A),len(touched),3*L**3-len(star)]
def axis():
    # One-dimensional sphere moments under e^(h t): the axial score identity.
    # Test at the coefficient level under Haar after stripping e^(h t).
    def u(n):
        if n%2:return Q(0)
        j=n//2
        return Q(comb(2*j,j),4**j*(1+j))
    for j in range(1,97):
        assert 3*u(j+1)==j*(u(j-1)-u(j+1))
        assert 5*(u(j+1)-u(j+3))==j*(u(j-1)-2*u(j+1)+u(j+3))
    return 192
def binomial():
    # Signed weights with positive pattern law. For general p_i the law can be correlated.
    cases=0
    for m in range(1,9):
        A=[Q(2+i%3,7) for i in range(m)]
        B=[Q(3+i%3,7) for i in range(m)]
        R=Q(2,7)
        w=Q(1,100)
        a=[Q(0)]*(m+1);base=[Q(0)]*(m+1)
        for z in product((0,1),repeat=m):
            def pm(p):return prod(x if flag else 1-x for flag,x in zip(z,p))
            mass=(1+w)*pm(A)-w*pm(B)
            assert mass>0
            a[sum(z)]+=mass;base[sum(z)]+=pm([R]*m)
        assert sum(a)==sum(base)==1
        for k in range(m+1):
            mean=sum(i*x for i,x in enumerate(a))
            h=sum((k-i)*a[i] for i in range(k));s=sum((k-i)*base[i] for i in range(k))
            assert mean>=k-h and h<=(1+w)*s
            cases+=1
    return cases
if __name__=='__main__':print(json.dumps(dict(supports=[geometry(L) for L in [4,6,8,14]],axis=axis(),hinge=binomial()),indent=2))
