"""Exact spin-column check of the half-translation seam flow and its scaling."""
from fractions import Fraction as F
from itertools import product
from math import exp, expm1, log, log1p, sqrt


def pair_kernel(u, v, r):
    return (1+r*u[0]*v[0])*(1+r*u[1]*v[1])/4


def exact_check():
    states=list(product((-1,1),repeat=2))
    for r in (F(1,3),F(1,2),F(3,4)):
        for n in (3,4,5):
            ordinary=(1+r**n)**2
            twisted=1+r**(2*n)
            total=[F(0),F(0)]
            accepted=[F(0),F(0)]
            for path in product(states,repeat=n):
                for seam in (0,1):
                    actual=F(1)
                    biases=[]
                    for i,u in enumerate(path):
                        v=path[(i+1)%n]
                        if i+1==n and seam:
                            v=v[::-1]
                        k,h=pair_kernel(u,v,r),pair_kernel(u[::-1],v,r)
                        actual*=k
                        biases.append((k-h)/(k+h))
                    sign=F(1)
                    for b in biases:
                        sign*=b
                    total[seam]+=actual
                    accepted[seam]+=actual*(1-sign)/2
            assert total==[ordinary,twisted] and accepted[0]==accepted[1]
            affinity=(1+(1-r*r)/ordinary)/2
            assert accepted[0]/ordinary<=n*affinity/2


def show(L, width):
    # L is both the spatial side and period in lattice units. One half-period
    # interchanges V disjoint pairs. Compute the tiny odd weight without subtraction.
    V=L**3//2
    n,rem=divmod(L,width)
    assert n>=2 and rem==0
    r=2.**(-width)
    log_R=V*(log1p(r**(2*n))-2*log1p(r**n))
    u=-expm1(log_R)/(1+exp(log_R))
    one_pair=(1+(1-r*r)/(1+r**n)**2)/2
    log10_switch=(log(n/2)+V*log(one_pair))/log(10)
    tv=min(1.,sqrt(-expm1(2*V*log1p(-r*r))))
    log_twice_ordinary=2*V*log1p(r*r)
    log_twice_ratio=V*(log1p(r**4)-2*log1p(r*r))
    log_z_odd=log_twice_ordinary+log(-expm1(log_twice_ratio))-log(2)
    log_upper=(n-2)*log(tv)+log_z_odd
    print(f"L={L} width={width} true odd/even {u:.12g}, "
          f"log10 ordinary switch upper {min(0.,log10_switch):.7g}, "
          f"absolute-kernel odd/even upper {exp(min(0.,log_upper)):.12g}")


if __name__=="__main__":
    exact_check()
    for L,width in ((32,1),(64,1),(64,8),(64,16),(256,32)):
        show(L,width)
