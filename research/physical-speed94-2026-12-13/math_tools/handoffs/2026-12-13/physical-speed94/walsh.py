"""Independent integer checks for the signed row test and the one-sided comparison."""
from fractions import Fraction as F
from itertools import product
from math import comb
from functools import lru_cache
import json


def chain(signs):
    # Cycle of k=3 disjoint four-sets. In each set only one point may be drawn.
    ids=range(len(signs))
    @lru_cache(None)
    def walk(pool,n):
        if n==0:
            return (F(1),)
        out=[F(0)]*(n+1)
        for point in pool:
            p=(F(1)+signs[point])/2
            for k,x in enumerate(walk(tuple(q for q in pool if q//4!=point//4),n-1)):
                out[k]+=x*(1-p)/len(pool)
                out[k+1]+=x*p/len(pool)
        return tuple(out)
    return walk(tuple(ids),len(signs)//4)


def threshold_coeff(n,cut,j):
    # j fixed sign positions. Count their minus signs and the exterior minus signs.
    return sum((-1)**r*comb(j,r)*comb(n-j,s)
               for r in range(j+1) for s in range(n-j+1) if n-r-s>=cut)


def parseval():
    cases=0
    for n in (*range(1,31),32,49,64,81):
        for cut in range(n//2,n+1):
            co=[threshold_coeff(n,cut,j) for j in range(n+1)]
            assert all(abs(x)<=co[0] for x in co)
            assert sum(comb(n,j)*x*x for j,x in enumerate(co))==co[0]*2**n
            for plus in (0,n//4,cut,n):
                # Invert the Walsh series using the opposite ordering of the binomial sum.
                out=0
                for j,x in enumerate(co):
                    v=sum((-1)**r*comb(n-plus,r)*comb(plus,j-r) for r in range(j+1))
                    out+=x*v
                assert out==2**n*int(plus>=cut)
            cases+=1
    return cases


def row_test():
    # Independent two-state kernels on the vertices of a square. P_S can be signed on the band.
    n=4
    rho=[F(1,5),F(1,3),F(2,3),F(8,9)]
    energy=[1]
    for q in rho:
        energy+= [v*q for v in energy]
    I=range(1<<n)
    def sign(i,m):
        return (-1)**((i&m).bit_count())
    power=F(1,2**n)
    reached=0
    negative=0
    for R,b in ((8,1),(8,2),(16,3),(24,9)):
        z=sum(e**R for e in energy)
        # At lag b, t records the componentwise sign differences of the two endpoints.
        phi=[sum(sign(i,t)*energy[i]**b for i in I) for t in I]
        mu=[power*phi[t]*sum(sign(i,t)*energy[i]**(R-b) for i in I)/z for t in I]
        assert sum(mu)==1 and min(mu)>=0
        for mask in (1,2,3,5,10,13,14,15):
            for parity in (1,-1):
                S=[i for i in I if sign(i,mask)==parity]
                us=[power*phi[t]*sum(sign(i,t)*energy[i]**(R-b) for i in S)/z for t in I]
                negative+=int(min(us)<0)
                mass=sum(energy[i]**R for i in S)/z
                assert sum(us)==mass
                assert sum(abs(u-v) for u,v in zip(us,mu))**2<=1-mass
                for i in I:
                    signed=sum(u*sign(i,t) for t,u in enumerate(us))
                    direct=sum(energy[j]**(R-b)*energy[i^j]**b for j in S)/z
                    assert signed==direct and signed>=0
                    reached+=1
    assert negative>0
    return reached,negative


def greedy():
    tests=0
    for a,b,c in product((-1,0,2),repeat=3):
        s=tuple(x for d in (a,b,c) for x in (F(d,2),F(1,3),F(4-d,6),F(-1,2)))
        out=chain(s)
        assert sum(out)==1
        for j in (1,2,3):
            # Compare to explicit deletion of one column per group.
            direct=F(0)
            for ix in product(range(4),repeat=3):
                probs=[(s[4*r+k]+1)/2 for r,k in enumerate(ix)]
                for sig in product((0,1),repeat=3):
                    if sum(sig)<j:
                        continue
                    w=F(1,64)
                    for z,p in zip(sig,probs):
                        w*=p if z else 1-p
                    direct+=w
            assert sum(out[j:])==direct
            tests+=1
    return tests


def check():
    n,neg=row_test()
    return dict(parseval=parseval(),greedy=greedy(),signed_rows=n,negative_bands=neg)


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True))
