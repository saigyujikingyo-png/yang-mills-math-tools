"""Exact finite checks for SP and UV; reduced combinatorics, no sampled field."""
from fractions import Fraction as Q
from itertools import product
from math import prod

# Projected residues and the gray band. Including the period as origin label
# would leave a label unmatched even on the next step's matched interior.
cases = 0
for p in (256, 512, 1024, 2052):
    for blocks in ((3,), (3,5), (3,5,7), (5,5,3,3)):
        b = prod(blocks)
        for diam in (0,1,p//512):
            assert b*diam+b-1 < b*p/64
            for residues in product(*(range(-(L//2),L//2+1) for L in blocks)):
                x=diam
                for L,d in zip(blocks,residues):
                    x=L*x+d
                assert abs(x-b*diam)<=b//2
                for L in reversed(blocks):
                    x=(x+L//2)//L
                assert x==diam
                cases+=1
p,L=512,3
left,right=-1,4
assert right-left>L*p//512 and right-left<=L*p//64
assert (right+1)//3-(left+1)//3==p//512

# Ring toy for startup. Sites declare incident flagged links, entire halos
# overlap before compounding. A forced collection must cover all flags.
def components(A, n):
    C=[]
    for x in sorted(A):
        X={(x+d)%n for d in (-1,0,1)}
        D={x}
        old,C=C,[]
        for Y,E in old:
            if X&Y:
                X|=Y
                D|=E
            else:
                C.append((Y,E))
        C.append((X,D))
    return C
def flagged_gas(n):
    labels=[]
    for bits in product((0,1),repeat=n):
        D={i for i,v in enumerate(bits) if v}
        if D and len(components(D,n))==1:
            X=components(D,n)[0][0]
            labels.append((X,D,Q(len(X)+1,7)**len(D)))
    def gas(actual, padding=False):
        valid=[v for v in labels if v[0]&actual==v[1]]
        if padding:
            valid += [(X,D,Q(0)) for X,D,_ in valid]
        def solve(active,used):
            if not active:
                return Q(1)
            z=min(active)
            return sum((w*solve(active-D,used|X) for X,D,w in valid
                        if z in D and used.isdisjoint(X) and w),Q(0))
        return solve(actual,set())
    tests=0
    for bits in product((0,1),repeat=n):
        D={i for i,v in enumerate(bits) if v}
        direct=prod(Q(len(X)+1,7)**len(E) for X,E in components(D,n))
        assert gas(D)==gas(D,True)==direct
        tests+=1
    return tests
print("hierarchical lift cases",cases,"flag configurations",sum(flagged_gas(n) for n in range(4,9)))
# ratio 1/10+1/128 propagated by 16 gives 69/40, losing two powers is necessary.
assert 16*(Q(1,10)+Q(1,128))==Q(69,40)
assert 15-Q(69,40)>12
for D in range(1,50):
    assert (3**D)*Q(1,(3**D)**12)==Q(1,3**(11*D))
print("gray band, signed projection, padded gas, amplification and UV uniqueness checked")
