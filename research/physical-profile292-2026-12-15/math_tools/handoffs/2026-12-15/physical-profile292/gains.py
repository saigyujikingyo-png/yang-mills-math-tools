"""WP1–6. Finite scalar checks, including nonconstant and degenerate laws."""
import itertools
from math import comb, exp, factorial, log
from fractions import Fraction as Q
import numpy as np


def close(a, b, tol=1e-10):
    assert abs(a-b) <= tol*(1+abs(a)+abs(b)), (a,b)


def response(x, c):
    if x <= c:
        return x
    return 0. if c == 0. else c*(1+log(x/c))


def rewards(x, c, shifts):
    return sum(j*response(x*exp(-t), c) for t,j in shifts)


def hj(p, shifts):
    return sum(j*exp(-p*t) for t,j in shifts)/p


def scalar():
    n = 0
    # Midpoint integration independent of the layer integral, with explicit atoms at both ends.
    for p in [2,3,4,6,11]:
        grid = (np.arange(8192)+.5)/8192
        base = grid**(p-2)
        for shifts in [[(0,1)],[(log(2),1)],[(log(2),2),(2*log(2),-1)],
                       [(.37,2),(.74,-1)]]:
            def linear(x):
                values = np.zeros_like(grid)
                for t,j in shifts:
                    z = x*exp(-t)
                    if z>0:
                        values += j*np.where(grid<z, grid*(1+np.log(z/grid)), z)
                return values
            for w in [(1.,0.,0.),(.5,0.,.5),(.2,.35,.45),(.125,.75,.125)]:
                for x in [(0.,.42,1.),(0.,0.,0.),(1.,1.,1.),(.15,.2,.7)]:
                    ex = sum(a*b for a,b in zip(w,x))
                    gap = linear(ex)-sum(a*linear(b) for a,b in zip(w,x))
                    assert min(gap)>-1.e-12
                    c = .323
                    close(rewards(ex,c,shifts)-sum(a*rewards(b,c,shifts) for a,b in zip(w,x)),
                          np.interp(c,grid,gap), 3.e-7)
                    deficit = sum(a*b**p for a,b in zip(w,x))-ex**p
                    close(np.mean(base*gap)*p*(p-1)/hj(p,shifts),deficit,1.5e-6)
                    n += 1
    print('WP4-5 direct quadratures',n)


def sorted_price():
    n = 0
    for series in itertools.product(range(4),repeat=5):
        weights = [3,2,1,3,2]
        # Realigned minimum for each level, with a fraction of the crossing item.
        tie = sorted(range(len(series)),key=lambda i:(-series[i],i))
        for cap in range(sum(weights)+1):
            used = []
            for i in tie:
                used.append(min(weights[i],max(cap-sum(used),0)))
            for z in range(5):
                got = sum(v for i,v in zip(tie,used) if series[i]>=z)
                assert got==min(cap,sum(v for i,v in enumerate(weights) if series[i]>=z))
            # All possible integer allocations, independently.
            for h in (0,1,2):
                def phi(y):
                    return 2*max(y-h,0)-max(y-2*h,0)
                dp = [0]*(cap+1)
                for i,g in enumerate(series):
                    price = phi(g)
                    dp = [max(dp[u-v]+v*price for v in range(min(u,weights[i])+1))
                          for u in range(cap+1)]
                assert dp[cap] == sum(phi(series[i])*v for i,v in zip(tie,used))
                n += 1
    print('WP1 level fills against exact integer allocation',n)


def moments():
    n = 0
    for k in range(1,7):
        masks = [bits for bits in itertools.product([0,1],repeat=k)]
        for v in itertools.product(range(3),repeat=k):
            s = sum((-1)**(k-sum(h))*sum(a*b for a,b in zip(h,v))**k for h in masks)
            t = factorial(k)
            for a in v:
                t *= a
            assert s == t
            n += 1
    print('WP6 polarization',n)
    for p in range(2,8):
        for j in range(11):
            a = Q(j,10)
            split = a**p/p+a*(1-a**(p-1))/(p-1)
            assert split == a/(p-1)-a**p/(p*(p-1))


if __name__=='__main__':
    sorted_price()
    moments()
    scalar()
