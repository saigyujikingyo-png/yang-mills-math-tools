"""Check the quantitative two-table bound without floating point roots."""
from fractions import Fraction as Q
from math import prod
from random import Random
from control import det

def dim(p):
    return prod(Q(p[j]-p[i],j-i) for j in range(len(p)) for i in range(j))
def check():
    rng=Random(101501)
    total=0
    for circle in [False,True]:
        for _ in range(12):
            pts=[(Q(x,19),Q(rng.randint(1,7))) for x in rng.sample(range(2,19),5)]
            f={n:sum(w*(x**n+(x**(32-n) if circle else 0)) for x,w in pts)
                for n in range(-1,33)}
            for k in range(1,5):
                def H(t):return det([[f[i+j+t] for i in range(k)] for j in range(k)])
                D,R,C=H(0),H(-1),H(1)
                assert min(D,R,C)>0 and C*R>=D**2
                for p,q in [(list(range(k)),list(range(k))),
                            (list(range(k)),list(range(1,k+1))),
                            (sorted(rng.sample(range(17),k)),sorted(rng.sample(range(17),k)))]:
                    L=det([[f[i+j] for j in q] for i in p])
                    d=sum(p)+sum(q)-k*(k-1)
                    assert (L/(dim(p)*dim(q)*D))**k>=(D/R)**d
                    if d>=k:
                        assert (L/(dim(p)*dim(q)*D))**k>=(C/D)**d
                    total+=1
    assert total==288
    return total
if __name__=='__main__':print(check(),'two-table certificates')
