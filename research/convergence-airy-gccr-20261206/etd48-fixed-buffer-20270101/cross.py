"""CR1/2. Doubled positive transfer. Exact endpoints, floating mixed responses."""
from math import acos, fsum, log, sqrt
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from checks import power, mm, tr, check


def cross_fee(left, right):
    """Two independent draws at the same interpolation point, including beta.
    Expectation equals half the connected correlation. Integrate over [0,1]^2.
    """
    return (left[0]-right[0])*(left[1]-right[1])/4


def demo(b=2):
    t = [[3,1],[1,2]]
    states = list(product(range(2),repeat=2))
    a = [[t[i][p]*t[j][q] for p,q in states] for i,j in states]
    x = [[t[i][q]*t[j][p] for p,q in states] for i,j in states]
    rem = power(a,b-1)
    def pair(l,r):
        return sum(l[i][j]*r[j][i] for i,j in product(range(4),repeat=2))
    v,w = mm(a,rem),mm(x,rem)
    check(pair(v,v)==pair(w,w)==tr(power(t,2*b))**2)
    check(pair(w,v)==pair(v,w)==tr(power(t,4*b)))
    target = Q(pair(v,w),pair(v,v))

    @lru_cache(None)
    def step(s):
        def row(i,j,deriv):
            z = x[i][j]/a[i][j]
            return a[i][j]*z**s*(log(z) if deriv else 1)
        return tuple(mm([[row(i,j,d) for j in range(4)] for i in range(4)],rem)
                     for d in (False,True))

    def cov(s,u):
        v,d = step(s)
        w,e = step(u)
        z = pair(v,w)
        return pair(d,e)/z-pair(d,w)*pair(v,e)/z**2

    n = 80
    grid = [(j+.5)/n for j in range(n)]
    c = [cov(s,s) for s in grid]
    check(min(c)>=0 and max(abs(x-y) for x,y in zip(c,reversed(c)))<1e-12)
    angle = fsum(sqrt(z) for z in c)/n
    val = fsum(cov(s,u) for s,u in product(grid,repeat=2))/(2*n*n)
    check(abs(val+log(target))<1e-5 and acos(target)<=angle+1e-5)
    # Direct check of the independent-pair formula.
    r = [(Q(1,3),2,-1),(Q(2,3),3,3)]
    est = sum(p*q*cross_fee((Q(i),j),(Q(k),l))
              for (p,i,j),(q,k,l) in product(r,repeat=2))
    exact = (sum(p*i*j for p,i,j in r)-sum(p*i for p,i,j in r)*sum(p*j for p,i,j in r))/2
    check(est==exact)
    print("CR",b,"affinity",target,"fee/integral/angle/path",
          *(format(v,'.10f') for v in (-log(target),val,acos(target),angle)))


if __name__ == "__main__":
    for b in (2,3,4):
        demo(b)
