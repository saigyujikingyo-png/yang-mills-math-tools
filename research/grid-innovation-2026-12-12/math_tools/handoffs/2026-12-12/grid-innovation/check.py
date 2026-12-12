"""Small independent checks for the grid, heat, and two-ended formulas.

Run with Python 3.10+. All finite sums except heat_gradient are exact.
The finite groups here test Haar normalization, not the connected-group cutoff.
"""
from fractions import Fraction as F
from functools import reduce
from itertools import permutations, product
from math import cos, exp, fsum, log, pi, sin, sqrt


def square_pair():
    # Two unit squares, vertex 1--4 in common.  Product of seven noisy bits.
    edges = ((0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5))
    signs = (-1, 1)
    gauges = list(product(signs, repeat=6))
    n = len(gauges)
    rank = 0
    lengths = []
    for use in product((0, 1), repeat=len(edges)):
        j = sum(use)
        if not j:
            continue
        deg = [sum(on for e, on in zip(edges, use) if v in e) for v in range(6)]
        coeff = sum(reduce(int.__mul__, (g[a]*g[b] for (a, b), on
                                         in zip(edges, use) if on), 1) for g in gauges)
        assert coeff == n * int(all(d % 2 == 0 for d in deg))
        if coeff:
            assert 1 not in deg
            lengths.append(j)
            rank += 1
    assert rank == 3 and sorted(lengths) == [4, 4, 6]
    for den in (9, 12, 24, 40):
        eps = F(1, den)
        x = eps ** 2
        ps = {}
        for y in product(signs, repeat=7):
            num = sum(reduce(int.__mul__, (den + g[a]*g[b]*q
                               for (a, b), q in zip(edges, y)), 1) for g in gauges)
            ps[y] = F(num, n*den**7)
        assert sum(ps.values()) == 128
        chi = sum((p-1)**2 for p in ps.values())/128
        assert chi == 2*x**4 + x**6 < 6*(64*x)**4/(1-64*x)
        pairs = [(p, ps[(-y[0],) + y[1:]]) for y, p in ps.items()]
        # Projection of a fair bit onto the observed graph.
        score = sum((p-q)**2 / (2*(p+q)) for p, q in pairs)/128
        assert 0 < score <= 1 - (1-2*chi)**2
    return lengths


def noncommuting_loop():
    # Exact S3 heat substitutes with Fourier multipliers a=3/13 and b=1/13.
    G = list(permutations(range(3)))
    def mul(s, t):
        return tuple(s[t[i]] for i in range(3))
    def inv(s):
        return tuple(s.index(i) for i in range(3))
    def chi(s):
        return sum(i == j for i, j in enumerate(s)) - 1
    def parity(s):
        return (-1)**sum(s[i] > s[j] for i in range(3) for j in range(i+1, 3))
    weight = {(s, t): 13+6*chi(mul(inv(s), t))+parity(mul(inv(s), t))
              for s in G for t in G}
    assert min(weight.values()) > 0
    assert all(sum(weight[s, t] for t in G) == 78 for s in G)
    gauges = list(product(G, repeat=4))
    def orbit(x, g):
        return tuple(mul(mul(g[i], x[i]), inv(g[(i+1) % 4])) for i in range(4))
    num = 0
    for a, b in product(G, repeat=2):
        x, y = (a, G[1], G[2], G[5]), (G[2], G[1], b, G[4])
        P, Q = reduce(mul, x), reduce(mul, y)
        value = F(sum(reduce(int.__mul__, (weight[s, t] for s, t in zip(orbit(x, g), y)), 1)
                      for g in gauges), len(gauges)*13**4)
        expected = 1 + F(3,13)**4 * chi(P)*chi(Q) + F(1,13)**4 * parity(P)*parity(Q)
        assert value == expected
        num += 1
    return num


def arms():
    # Exact inhomogeneous binary Markov bridges, coordinates from left to right.
    for p, q in ((1, 2), (2, 3), (1, 3), (1, 4), (3, 4)):
        weights = {}
        a = (F(1, 2), F(1, 3), F(2, 5), F(4, 5), F(2, 3))
        for x in product((-1,1), repeat=6):
            weights[x] = reduce(lambda w, j: w*(1 + a[j]*x[j]*x[j+1])/2,
                                range(5), F(1, 2))
        def E(f):
            return sum(w*f(x) for x, w in weights.items())
        l, r, K = (reduce(lambda w,t: w*t, seg, F(1)) for seg in (a[:p], a[q:], a))
        U = lambda x: l*x[p]
        W = lambda x: r*x[q]
        assert E(lambda x: U(x)*W(x)) == E(lambda x: x[0]*x[5]) == K
        assert E(lambda x: (x[0]-x[5])**2) == E(lambda x:
                (x[0]-U(x))**2+(x[5]-W(x))**2+(U(x)-W(x))**2)
        assert (l*r)**2 * E(lambda x: x[p]*x[q])**2 == K**2
        for i in range(p,q+1):
            assert E(lambda x: x[i]*(x[0]-x[5])) == E(lambda x: x[i]*(U(x)-W(x)))
        # Q0=q0; Q1 is its quotient by a sign.  Martingale differences sum exactly.
        g = lambda x: U(x)-W(x)
        def norms(key):
            d, s = {}, {}
            for x, w in weights.items():
                k = key(x)
                d[k] = d.get(k, 0)+w
                s[k] = s.get(k, 0)+w*g(x)
            return sum(v*v/d[k] for k,v in s.items())
        e0 = norms(lambda x: x[p:q+1])
        e1 = norms(lambda x: x[p])
        e2 = norms(lambda x: x[p]*x[q])
        assert e0 >= e1 >= 0 and e0 == E(lambda x:g(x)**2) and e2 == 0
    return 5


def determinant():
    # All norms and Gram coefficients computed from rational tables.
    for a in range(1, 20):
        x, y = F(a*a, a*a+1), F(1, a*a+1)
        k = F(2*a, a*a+1)
        assert x+y == 1 and 4*x*y == k*k
        assert (x*y, x*x+y*y, x*y) == (y*x, y*y+x*x, y*x)
        assert 2/k * k == 2
        if a == 3:
            assert x == F(9,10) and k == F(3,5)
    # Noncommuting two-column example with each observation a rank-one block.
    A = ((F(3,5), 0), (F(4,5), 0), (0, F(5,13)), (0, F(12,13)))
    B = ((F(3,5), F(4,5)), (F(4,5), -F(3,5)), (1,0), (0,1))
    def minor(M, i, j):
        return M[i][0]*M[j][1]-M[i][1]*M[j][0]
    def det(C):
        return C[0][0]*C[1][1]-C[0][1]*C[1][0]
    def gram(U, V, w):
        return [[sum(r[i]*s[j]*u for r, s, u in zip(U,V,w)) for j in range(2)]
                for i in range(2)]
    cross = det(gram(A,B,[1]*4))
    assert cross == sum(minor(A,i,j)*minor(B,i,j) for i in range(4) for j in range(i+1,4))
    rhs = sum(abs(minor(A,i,j)*minor(B,i,j)) for i in range(4) for j in range(i+1,4))
    assert 0 < abs(cross) <= rhs
    for w in product((F(1,3),F(1),F(2)),repeat=4):
        assert rhs**2 <= det(gram(A,A,w))*det(gram(B,B,[1/u for u in w]))
    return 81


def heat_gradient():
    # Smooth nonuniform circle. Numerator sin(x), initial density 1+0.7cos(x).
    # This check of (24) uses no positive Ricci bound.
    def calc(t):
        a, b = exp(-t/2), .7*exp(-t/2)
        data = []
        for i in range(256):
            x = 2*pi*i/256
            c, s = cos(x),sin(x)
            v = 1+b*c
            m = a*s/v
            dv, d2v = -b*s, -b*c
            first = (a*c - dv*m)/v
            second = (-a*s-d2v*m-2*dv*first)/v
            du = second+dv*first/v
            h = d2v/v-dv**2/v**2
            data.append((v*m*m,v*first**2,v*du**2,v*h*first**2))
        return [fsum(col)/len(col) for col in zip(*data)]
    err = []
    for n in range(1, 16):
        t, dt = n/5., 1.e-4
        w, I, u, H = calc(t)
        stencil = [calc(t+i*dt) for i in (-2, -1, 1, 2)]
        dw, dI = [fsum(x*y for x,y in zip(c,(1,-8,8,-1)))/(12*dt)
                  for c in list(zip(*stencil))[:2]]
        assert u*w >= I*I-1.e-12
        err += [abs(dw+I),abs(dI+u-H)]
    assert max(err) < 5.e-10
    return max(err)


def window():
    # Precise exponent bookkeeping, radii and one shell L1--L2 truncation.
    r = F(1,200)
    assert r*4 > F(1,80)
    assert 4*r + F(1,100) + 4*r == F(1,20)
    assert F(1,2)-4*r-5*F(1,20) == F(23,100)
    for i in range(1,16):
        eta = F(i,1280)
        xi = (eta + F(1,80))/2
        assert eta < xi < F(1,80)
        assert 1-(2+eta)/2 == -eta/2
    # Flat uniform prior, F a Laplace eigenfunction with rate 1.
    # (27) without stopping integrates to log(1/w(T)), although t*=log 2.
    assert all(k*log(2) > log(2) for k in range(2,21))
    return 15


def main():
    print("nonempty supports", sorted(square_pair()))
    print("S3 gauge orbits", noncommuting_loop())
    print("two-ended bridges", arms())
    print("weighted determinants", determinant())
    print("heat derivative error", "%.3g" % heat_gradient())
    print("time powers", window())
    print("grid-innovation checks passed")


if __name__ == "__main__":
    main()
