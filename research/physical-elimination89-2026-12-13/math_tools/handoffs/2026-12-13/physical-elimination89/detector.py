"""Finite identities for the central-flux example in DETECTOR.md.

The oscillator traces enter as indeterminates indexed by the spatial
character and the total charge. Complex roots of unity are handled
as polynomials modulo 1+X+...+X^(p-1).
"""
from collections import defaultdict, Counter
from itertools import product

def check(p):
    coords = range(p)
    space = list(product(coords, repeat=3))
    zero = (0,0,0)
    def cross(a,b):
        return tuple((a[i-2]*b[i-1]-b[i-2]*a[i-1])%p for i in range(3))
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))%p
    def mul(z,v):
        return tuple(z*x%p for x in v)
    # Count actual lift variables and check a fixed electric projection.
    direct = Counter()
    predicted = Counter()
    ground = Counter()
    odd = defaultdict(set)
    for A,B in product(space,repeat=2):
        mu=cross(A,B)
        for i,j in product(coords,repeat=2):
            e=tuple((i*x-j*y)%p for x,y in zip(B,A))
            for r in coords:
                direct[mu,e,A,r,i*r%p]+=p
        for chi in space:
            if dot(A,chi):continue
            r=dot(B,chi)
            assert mul(r,A)==cross(chi,mu)
            if r:odd[mu,chi].add(r)
            else:ground[mu,chi]+=1
            for e in space:
                predicted[mu,e,A,r,dot(chi,e)]+=1
    tuples=set(k[:-1] for k in direct.keys() | predicted.keys())
    for w in tuples:
        assert len({direct[(*w,i)]-predicted[(*w,i)] for i in coords})==1
    for mu,chi in product(space,repeat=2):
        k=(p**3+p**2-p)*(mu==zero)
        k+=(p**3-p)*sum(chi==mul(j,mu) for j in coords)
        assert ground[mu,chi]==k
        if not k:
            assert odd[mu,chi]==set(coords)-{0}
    assert sum(ground[zero,chi] for chi in space)==p**6+p**5-p**2
    print("Heisenberg",p,"polynomial comparisons",len(tuples),
          "incompatible",sum(not ground[v] for v in product(space,repeat=2)),
          "ordinary rank",sum(ground[zero,chi] for chi in space))


def test():
    for p in (2,3):
        check(p)

if __name__=='__main__':
    assert __debug__
    test()
