"""Independent scalar checks of H1--16 and L1--9.  Standard library only."""
from cmath import exp as cexp
from fractions import Fraction as F
from itertools import product
from math import exp, fsum, log, log1p, pi, sqrt, tanh

gamma = pi / 12


def assert_close(a, b, tol=1e-11):
    if abs(a-b) > tol*(1+abs(b)):
        raise AssertionError((a, b, tol))


def ordered():
    # Direct-sum modular example, exponents divided by gamma.
    n = 0
    for j, t, f, g in product(range(40), range(2, 13), range(2, 8), range(2, 6)):
        s = t*f
        T = s*g
        def ratio(y, x):
            return F(y-1, x-1)
        assert ratio(T, s)*ratio(s, t) == ratio(T, t)
        for active in [0, 1]:
            # A direct rank path in one summand (no branch switching).
            def u(x):
                return x - (1-12*j)*(F(1, x) if active else x)
            for y, x in [(s, t), (T, s), (T, t)]:
                assert u(x) / ratio(y, x) <= u(y) <= u(x)*ratio(y, x)
                n += 1
    for k in range(1, 250):
        v = F(k, 4)
        assert v-F(4, 100)*(v+2) >= F(1, 10)
    print("R2 factors and branch shifts", n, "H8 margins", k)


def matrix_mul(a, b):
    return tuple(tuple(sum(x*y for x,y in zip(row, col))
                       for col in zip(*b)) for row in a)


def path_kernel(a, k):
    # Sum all endpoint pairs by visiting every path.
    n = len(a)
    out = [[0]*n for _ in range(n)]
    for path in product(range(n), repeat=k+1):
        p = 1
        for i,j in zip(path, path[1:]):
            p *= a[i][j]
        out[path[0]][path[-1]] += p
    return tuple(tuple(row) for row in out)


def wall_joint():
    n = 0
    for a in [((3,1,1),(1,4,1),(1,1,5)), ((4,3),(3,7)),
              ((2,1,1),(1,3,1),(1,1,2))]:
        dim = len(a)
        powers = [tuple(tuple(int(i==j) for j in range(dim)) for i in range(dim))]
        for _ in range(12):
            powers.append(matrix_mul(powers[-1], a))
        def tr(s):
            return sum(powers[s][i][i] for i in range(dim))
        paths = {k: path_kernel(a, k) for k in range(1,7)}
        for k,l in product(paths, repeat=2):
            g = sum(x*y for r1,r2 in zip(paths[k], paths[l]) for x,y in zip(r1,r2))
            assert F(g*g, tr(2*k)*tr(2*l)) == F(tr(k+l)**2, tr(2*k)*tr(2*l))
            n += 1
    bad = ((5,-1,4),(-1,5,4),(4,4,10))
    c = matrix_mul(bad, bad)
    # Eigenvalue 6 and a positive 2x2 block with determinant 8.
    assert c[0][1] == 6
    dots = [x*y for row,s in zip(bad,c) for x,y in zip(row,s)]
    assert sum(map(abs, dots))-sum(dots) == 24
    print("H15 exact path pairs", n, "signed-kernel failure", 24)


def modular_log(v):
    # f(v)=f(1/v); use the large argument expansion only.
    h = max(v, 1/v)
    return gamma*h + 2*fsum(log1p(exp(-pi*(2*k+1)*h)) for k in range(16))


def dual_peaks():
    # Four-axis direct sum Z=N+F(tx)+2F(t/x), N=2^k.
    for k, R in [(256, 4), (1024, 8), (4096, 16), (16384, 32)]:
        L = k*log(2)
        t = L/(gamma*R)
        minus = gamma*t/(L-log(2))
        plus = L/(gamma*t)
        def trace(y):
            return 1+exp(modular_log(t*y)-L)+2*exp(modular_log(t/y)-L)
        def gram(y,z):
            return trace((y+z)/2)/sqrt(trace(y)*trace(z))
        assert_close(gram(minus, plus), .5)
        assert_close(gram(1, minus), 1/sqrt(2))
        assert_close(gram(1, plus), 1/sqrt(2))
        err = 0
        for x, sign in [(minus,-1),(plus,1)]:
            for j in range(-8,9):
                s = j/4
                y = x*(1+s/L)
                err = max(err, abs(log(trace(y))-log1p(exp(sign*s))))
                p = [1/trace(y), (trace(y)-1)/trace(y)]
                q = [1/(1+exp(sign*s)), 1/(1+exp(-sign*s))]
                assert abs(p[0]-q[0]) <= 2/L
            y, z = x*(1+1/L), x*(1-1/L)
            # In this model the summand is an observable.
            tv3 = abs(1/trace(y)-1/trace(z))
            assert abs(tv3-tanh(.5)) < 1/L
        assert err < 6/L
        print("H1,H3,H5   log2N", k, "peak positions", round(minus,6), int(plus),
              "max log error", format(err, ".4g"))


def negative_windows():
    # Occupation counts for F(x/t). Exact integers through degree N.
    N = 4096
    coeff = [0]*(N+1)
    coeff[0] = 1
    for k in range(1,N+1,2):
        for _ in range(2):
            for i in range(N, k-1, -1):
                coeff[i] += coeff[i-k]
    for t in [16, 24, 32, 48, 64, 80]:
        terms = [(gamma/t-pi*j/t, exp(log(c)+gamma/t-pi*j/t-modular_log(t)))
                 for j,c in enumerate(coeff) if c]
        assert_close(fsum(p for u,p in terms), 1, 5e-12)
        assert_close(fsum(u*p for u,p in terms), -gamma*t, 2e-11)
        assert_close(fsum((u+gamma*t)**2*p for u,p in terms), 2*gamma*t, 2e-11)
        wmax = 0
        stop = 0
        partial = 0
        for start, (a,p) in enumerate(terms):
            while stop < len(terms) and terms[stop][0] >= a-2:
                partial += terms[stop][1]
                stop += 1
            wmax = max(wmax, partial)
            partial -= p
        assert .9 < wmax*sqrt(t) < 1.5
        print("L1 example  t", t, "sqrt(t) max two-wide mass", round(wmax*sqrt(t),6))


def simpson(f, a, b, n=2048):
    h = (b-a)/n
    return h/3*(f(a)+f(b)+sum((4 if i%2 else 2)*f(a+h*i)
                               for i in range(1,n)))


def contour():
    # Analytic sum with negative curved, flat zero and positive affine slopes.
    r, g, beta = .22, .06, .3
    worst = 0
    n = 0
    for t, shift, sign in product([30,60,120,240], [-beta,0,beta], [-1,1]):
        w = -.95*t
        def kernel(z):
            u = 1j*(z+shift/t)
            return (1-sign*z/r)*cexp(-1j*z*w)*(
                cexp(t*(-u+u*u/2))+1+cexp(t*u))
        direct = simpson(lambda v: kernel(v), 0, sign*r)
        curved = simpson(lambda v: (1+2j*g*v)*kernel(v+1j*g*v*v), 0, sign*r)
        vertical = simpson(lambda h: 1j*kernel(sign*r+1j*h), g*r*r, 0)
        discrepancy = abs(direct-curved-vertical)
        assert discrepancy < 3e-10
        worst = max(worst, discrepancy)
        n += 1
    # Normalize the harmonic rectangle to height one.
    edges = 0
    for i in range(129):
        for y,z in [(F(i,128),F(-1)),(F(i,128),F(1)),
                    (F(0),F(i-64,64)), (F(1),F(i-64,64))]:
            b = 2*y+z*z-y*y
            assert b >= int(y != 0)
            edges += 1
    print("L9 contour pieces", n, "max discrepancy", format(worst, ".3g"),
          "harmonic boundary points", edges)



def pinned_prefixes():
    # Arbitrary binary trees of depth three. Every probability is rational.
    hits, exits = 0, 0
    for seed in range(1, 257):
        eta = F(1, 12)
        width = 8
        arrays = [[1+(17*i**(z+1)+11*seed+z*seed*(i+3))%(seed+8)
                   for i in range(width)] for z in [1, 2]]
        if seed % 3 == 0:
            arrays[seed%2][seed%width] += 8000
        p,q = [[F(x, sum(a)) for x in a] for a in arrays]
        increments = F(0)
        stopped = F(0)
        accumulated = 0.0
        ordinary = [0.,0.,0.]
        total_aff = 0.
        def step(path, level, left, right, old, active):
            nonlocal hits, exits, stopped, accumulated, increments, total_aff
            a,b = sum(p[left:right]), sum(q[left:right])
            m,r = (a+b)/2, a/(a+b)
            if active:
                increments += m*(r-old)**2
                if level == 3 or min(r, 1-r) < eta:
                    stopped += m*(r-F(1,2))**2
                    active = False
                    if level < 3:
                        exits += 1
            if level == 3:
                return
            mid = (left+right)//2
            cp, cq = sum(p[left:mid])/a, sum(q[left:mid])/b
            v = r**2*(1-r)**2*(cp-cq)**2 * (
                1/(r*cp+(1-r)*cq)+1/(r*(1-cp)+(1-r)*(1-cq)))
            h = 1-sqrt(cp*cq)-sqrt((1-cp)*(1-cq))
            assert float(v) <= 2*float(r*(1-r))*h+1e-15
            total_aff += sqrt(a*b)*h
            hits += 1
            if active:
                accumulated += min(a,b)*h
                ordinary[level] += float(m*v)
            step(2*path, level+1, left, mid, r, active)
            step(2*path+1, level+1, mid, right, r, active)
        step(0,0,0,width,F(1,2),True)
        assert stopped == increments
        assert_close(sum(ordinary), float(stopped))
        assert accumulated + 1e-14 >= 4*float(eta*stopped)
        assert_close(total_aff, 1-sum(sqrt(a*b) for a,b in zip(p,q)))
    assert exits > 0
    print("W1--5 binary nodes", hits, "early exits", exits)


if __name__ == "__main__":
    ordered()
    wall_joint()
    dual_peaks()
    negative_windows()
    contour()
    pinned_prefixes()
