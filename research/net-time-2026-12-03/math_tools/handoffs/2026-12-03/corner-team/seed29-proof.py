"""Exact checks for the line cost. Python stdlib, no I/O except stdout."""
from fractions import Fraction as Q
from itertools import product
from math import ceil


def log_lower(x):
    """Positive partial sum for x >= 1."""
    assert x >= 1
    t = (x-1)/(x+1)
    return 2*sum(t**i/i for i in range(1, 70, 2))


def checks():
    count = 0
    for j, b in product(range(1, 32), (1, 2, 3, 8, 17, 64)):
        s = Q(j, 32)
        delta = 1-s
        d2 = delta**2/s
        for a, frac in product((Q(1, 8), Q(1, 2), Q(1), Q(7)), (Q(1, 7), Q(1, 2), Q(1))):
            u = d2*frac
            assert b*s**b/(1-s**b)*u/(u+a*delta**2)/(1/s-s) <= u/(d2*(u+a*d2))
            assert 1/(b*delta) <= 1/(1-s**b) <= 1+s/(b*delta)
            count += 1
    # Lower Riemann sum in r^2 versus an exact rational lower bound
    # for the full logarithmic budget. The omitted endpoint log gives slack.
    for a, i in product((Q(1, 8), Q(1, 2), Q(1), Q(7)), range(1, 17)):
        u = Q(i, 4)
        budget4 = 1/(1+a)+log_lower(1+1/a)
        for n in (8, 33, 128):
            rs = [max(u, Q(4*k, n)) for k in range(1, n+1)]
            lower = sum(u/(r*(u+a*r)) for r in rs)/n
            assert 4*lower < budget4
            count += 1
    print("scalar, geometric and angular checks", count)


def table():
    # Positive rational test law, x and r both sampled at right endpoints.
    # Inverse-weighted measure equals twice the masses of the r^2 cells.
    bands = []
    for i in range(1, 9):
        x = Q(i, 4)
        atoms = []
        for j in range(1, 9):
            t = Q(max(i,j), 8)
            s = (1-t)/(1+t) if t < 1 else Q(1, 8)
            assert (1-s)**2/s >= max(x, Q(j, 4))**2
            mass = 2*Q(2*j-1,64)/(1/s-s)
            atoms.append((s, mass))
        bands.append((x*x, atoms, sum(m for _,m in atoms)))
    gamma = min(z for _,_,z in bands)
    a = Q(1, 2)
    c = (1/(1+a)+log_lower(1+1/a))/(2*gamma)
    def moment(k, v):
        return sum((4-u)*(u if v else 1)*m*s**k
                   for u, atoms, _ in bands for s,m in atoms)
    from functools import lru_cache
    moment = lru_cache(None)(moment)
    n = 0
    for b, indices, coeff in product((1, 2, 7, 13), ((0, 1, 2), (1, 3, 9), (5, 7, 8)),
                                      ((1, -2, 1), (2, 0, -1), (-7, 3, 4), (0, -2, 3))):
        f = lambda s: sum(q*s**k for k,q in zip(indices,coeff))
        A = B = T = cap0 = capb = Q(0)
        for u, atoms, D in bands:
            cap0 += u*(4-u)*sum(m*f(s) for s,m in atoms)**2/D
            capb += u*(4-u)*sum(m*s**b*f(s) for s,m in atoms)**2/D
            for s,m in atoms:
                w = (4-u)*m*f(s)**2*(1-s**b)
                A += w*u
                B += w*u*s**b
                T += w*s**b*(1-s)**2
        def quad(func):
            return sum(q*r*func(i+j) for i,q in zip(indices,coeff)
                       for j,r in zip(indices,coeff))
        dif = lambda k,v: moment(k,v)-moment(k+b,v)
        assert A == quad(lambda k: dif(k,True))
        assert B == quad(lambda k: dif(k+b,True))
        assert T == quad(lambda k: dif(k+b,False)-2*dif(k+b+1,False)+dif(k+b+2,False))
        assert 0 < B < A and T > 0
        assert capb <= c*(B+a*T)/b
        assert cap0 <= (1+c*(1+a*T/B)/b)*A
        n += 1
    print("full polynomial and reference-moment checks", n)


def edges():
    n = 0
    for m,b in product((Q(1), Q(7,3), Q(11), Q(25)), (1, 3, 10, 128)):
        M = ceil(2*m/b)
        assert m/(b*M) <= Q(1,2)
        assert sum(Q(1,k) for k in range(1,M+1)) <= 1+log_lower(Q(M))
        n += 1
    # Sufficient averaged reverse cone on three-coordinate permutation orbits.
    for i,j,k in product(range(9), repeat=3):
        L = Q(i+j+k,16)
        if L > Q(1,2):
            continue
        orbit = [Q(q,16) for q in (i,j,k)]
        assert L*sum(4-u for u in orbit) <= Q(24,7)*sum(u*(4-u) for u in orbit)
        n += 1
    # At positive mass the lower temporal factor stays fixed when x collapses.
    s0 = Q(3,4)
    for k in range(1, 33):
        u = (1-s0)**2/(k+1)
        assert (1-s0)**2*(4-u) > k*u*(4-u)
        n += 1
    print("sparsity and angular edge checks", n)


if __name__ == "__main__":
    checks()
    table()
    edges()
