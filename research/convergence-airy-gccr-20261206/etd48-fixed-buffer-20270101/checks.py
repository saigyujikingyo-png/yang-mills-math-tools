"""ETD48. Small exact checks, pressure brackets and finite-table evaluator. Stdlib."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt, sqrt, log, tanh, fsum, isfinite


def check(ok):
    if not ok:
        raise ArithmeticError("inconsistent bounds")


def pressure(rows, b, sites):
    """TR3: sorted (u, lo_2b, hi_2b, lo_4b, hi_4b). Add initial cost separately.
    Exact rational bounds if all inputs are exact. Caller certifies joint coverage.
    """
    rows = [tuple(map(Q, row)) for row in rows]
    if len(rows) < 2 or type(b) is not int or b < 2 or type(sites) is not int or sites <= 0:
        raise ValueError("need >=2 rows, b>=2 and positive spatial volume")
    for u, l, h, r, s in rows:
        if not (u >= 0 and -1 <= l <= h <= 1 and -1 <= r <= s <= 1):
            raise ValueError("invalid simultaneous intervals")
    lower = upper = Q(0)
    for left, right in zip(rows, rows[1:]):
        scale = 24*b*sites*(right[0]-left[0])
        if scale <= 0 or left[1] > right[2] or left[3] > right[4]:
            raise ValueError("unsorted nodes or intervals violate monotonicity")
        lower += scale*(left[1]-right[4])
        upper += scale*(right[2]-left[3])
    return lower, upper


def mm(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def power(a, k):
    n = len(a)
    b = [[int(i == j) for i in range(n)] for j in range(n)]
    if k < 0:
        raise ValueError("negative arc")
    while k:
        if k & 1:
            b = mm(a,b)
        k //= 2
        if k:
            a = mm(a,a)
    return b


def tr(a):
    return sum(x[i] for i,x in enumerate(a))


def kernel_aff(a, k, L, root):
    n = len(a)
    t, u = power(a,k), power(a,2*(L-k))
    z = tr(power(a,2*L))
    result = 0
    for v,w in product(range(n),repeat=2):
        g = [root(t[v][x]*t[w][x]) for x in range(n)]
        result += sum(g[x]*u[x][y]*g[y] for x,y in product(range(n),repeat=2))**2
    return result/(z*z)


def table(p, m, ell, e_upper, anchor=0):
    """CE2 floating prediction at an exact symmetric probability table.
    e_upper bounds class residual. anchor is an optional certified lower A_bb.
    Does not cover sampling, rounding, or table fit error. Small matrices only.
    """
    n = len(p)
    if not (n and 1 <= m <= ell and 0 <= e_upper <= 1 and 0 <= anchor <= 1):
        raise ValueError("invalid CE inputs")
    if any(len(row) != n for row in p):
        raise ValueError("square table required")
    if any(not (0 <= x <= 1 and x == p[j][i]) for i,row in enumerate(p)
           for j,x in enumerate(row)) or abs(fsum(map(sum,p))-1) > 1e-12:
        raise ValueError("expected symmetric probability table")
    h = [[sqrt(x) for x in row] for row in p]
    approx = kernel_aff(h,m,ell,sqrt)
    check(isfinite(approx))
    zlo = max(anchor,(1-e_upper)**2/n)**(ell-1)
    tv = min(1,4*ell*sqrt(e_upper)/zlo) if zlo else 1
    radius = 4*sqrt(tv)
    return approx, max(0,approx-radius), min(1,approx+radius)


def exact_interval(a, k, L):
    scale = 10**25
    def root(x, add):
        return Q(isqrt(x.numerator*scale**2//x.denominator)+add,scale)
    return tuple(kernel_aff(a,k,L,lambda x:root(x,add)) for add in (0,1))


def iso(u):
    den = sum(i*i for i in u)
    def entry(i,j):
        return Q(1,3)+Q(3,8)*Q(u[i]*u[j],den)+Q(1,8)*(int(i==j)-Q(1,3))
    return [[entry(i,j) for j in range(3)] for i in range(3)]


def tests():
    a,b = iso([1,-1,0]),iso([1,1,-2])
    for j in range(1,15):
        check(tr(power(a,j)) == tr(power(b,j)) == 1+Q(1,2)**j+Q(1,8)**j)
    ia,ib = [exact_interval(t,1,2) for t in (a,b)]
    check(ia[1] < ib[0] or ib[1] < ia[0])
    for t in (a,b):
        for L in range(1,7):
            prev = 0
            z = tr(power(t,2*L))
            for k in range(1,L+1):
                l,h = exact_interval(t,k,L)
                zk = tr(power(t,2*k))
                check(1/(z**2*zk**4) <= l <= h <= 1/z)
                check(l >= prev)
                prev = h
                if k==L:
                    check(l <= tr(power(t,4*L))/z**2 <= h)
            # CE4 replacement of one arm under the same auxiliary law.
            tmid = power(t,2*L-2)
            err = sum(t[v][x]*tmid[x][y]*abs(t[v][x]-t[v][y])
                      for v,x,y in product(range(3),repeat=3))
            z2 = tr(power(t,2))
            check(err*err <= 2*z2*(z2-z))
    for pair in (ia,ib):
        check(pair[1]-pair[0]<Q(1,10**21))
        print("NX2 exact enclosure x 10^12, rounded out:",pair[0]*10**12//1,
              pair[1]*10**12//1+1)
    # CE1: identical rows inside a cell but unequal class sizes.
    t = [[Q(1,4),Q(1,4),Q(1,2)],[Q(1,4),Q(1,4),Q(1,2)],
         [Q(1,2),Q(1,2),Q(3,1)]]
    z = tr(power(t,2))
    p = [[Q(1,4)/z,Q(1,2)/z],[Q(1,2)/z,Q(9)/z]]
    for m,L in ((1,2),(2,2),(2,3),(3,5)):
        pred,lo,hi = table(p,m,L,0)
        check(lo == hi and abs(pred-kernel_aff(t,m,L,sqrt))<1e-12)
    # Periodic 2-state transfer with entries exp(u*s_i*s_j)/2.
    # Its per-bond mean is (r+r^(j-1))/(1+r^j), r=tanh(u).
    rows = []
    for i in range(401):
        r = tanh(i/400)
        x,y = [(r+r**(j-1))/(1+r**j) for j in (4,8)]
        rows.append((Q(i,400),x,x,y,y))
    lo,hi = pressure(rows,2,1)
    cost = 2*log(1+r**4)-log(1+r**8)
    # one bond per step vs six Wilson faces per step
    check(lo/6 < cost < hi/6)
    print("TR3 Ising diagnostic",*(format(x,".8f") for x in (float(lo/6),cost,float(hi/6))))
    q = 255
    short = (1+Q(72,256))*(1-Q(36,256))
    long = 1 + Q(256,q)*Q(16,q)/(1-Q(3,2)**4/q)
    check(short>Q(110,100)>Q(107,100)>long)
    print("TR1 CE1/2/4 NX3 PASS, rational tree bounds",short,long)


if __name__ == "__main__":
    tests()
