"""Finite arithmetic checks for AL1-22. No simulation of a scaling limit."""
from fractions import Fraction as Q
from itertools import product
from math import exp, sqrt, fsum
from random import Random

RNG = Random(134)
counts = {}


def check(name, condition):
    if not condition:
        raise AssertionError(name)
    counts[name] = counts.get(name, 0) + 1


def close(x, y, tol=2e-11):
    return abs(x-y) < tol*(1+abs(x)+abs(y))


def averaging():
    # All residue classes partition a grid. The single class spacing
    # is four child widths. The shift of each dictionary item may differ.
    for d in (3, 4):
        b = 2
        B = 4*b
        rows = list(product(range(B), repeat=d))
        data = {q: RNG.randrange(-20, 21) for q in rows}
        total = 0
        for res in product(range(4), repeat=d):
            points = [tuple(4*j+r for j, r in zip(t, res))
                      for t in product(range(b), repeat=d)]
            check('residues', len(set(points)) == b**d)
            total += sum(data[q] for q in points)
        check('partition', total == sum(data.values()))
        for off in product((-1, 0, 1), repeat=d):
            shifted = {tuple(x+y for x, y in zip(q, off)): v
                       for q, v in data.items()}
            # Zero extension to a cube of side 4B, whose unused points
            # need not be enumerated.
            check('mask', all(-B <= x < 3*B for q in shifted for x in q)
                  and Q(sum(shifted.values()), (4*B)**d)*4**d
                  == Q(total, B**d))

    # Given the hidden label, the other cluster has a biased law.
    # Pre-sample one value per candidate label, then select the true row.
    for a, b, c in product(range(1, 6), repeat=3):
        p = [Q(a, 6), 1-Q(a, 6)]
        u = [Q(b, 6), Q(c, 6)]
        v = [Q(c, 7), Q(b, 7)]
        def law(p0, k):
            return p0 if k else 1-p0
        direct = [Q(0)]*5
        table = [Q(0)]*5
        for i, x, y in product(range(2), repeat=3):
            j = (i + 2*x - y) % 5
            direct[j] += p[i]*law(u[i], x)*law(v[i], y)
        for i, x, z, t in product(range(2), repeat=4):
            j = (i + 2*x - (z, t)[i]) % 5
            table[j] += p[i]*law(u[i], x)*law(v[0], z)*law(v[1], t)
        check('selected table', direct == table and sum(table) == 1)


def dot(a, b):
    return fsum(x*y for x, y in zip(a, b))


def norm(a):
    return sqrt(dot(a, a))


def unit(a):
    t = norm(a)
    return tuple(x/t for x in a)


def positive_bridge():
    # A genuine positive symmetric semigroup with a nonconstant top vector.
    # The individual test kernel need not be symmetric or positive definite.
    for n in range(2, 10):
        for _ in range(40):
            v = unit([RNG.uniform(-1, 2) for _ in range(n)])
            u = unit([RNG.uniform(-1, 2) for _ in range(n)])
            h = [sqrt(x*x+y*y) for x, y in zip(v, u)]
            g = unit([RNG.uniform(.05, 1) for _ in range(n)])
            b = RNG.random()
            T = [[exp(-b)*(i == j) + (exp(.21*b)-exp(-b))*g[i]*g[j]
                  for j in range(n)] for i in range(n)]
            F = [[RNG.uniform(-2, 2) for _ in range(n)] for _ in range(n)]
            def pair(left, right, test):
                return fsum(x*y*T[i][j]*test(i, j)
                            for i, x in enumerate(left) for j, y in enumerate(right))
            def diag(a):
                return pair(a, a, lambda i, j: 1)
            e = diag(h)-diag(v)-diag(u)
            e2 = fsum(T[i][j]*h[i]*h[j]*.5*(
                (v[i]/h[i]-v[j]/h[j])**2+(u[i]/h[i]-u[j]/h[j])**2)
                for i, j in product(range(n), repeat=2))
            check('AL16', e >= -1e-12 and close(e, e2))
            a = lambda i, j: abs(F[i][j])
            lhs = abs(pair(v, u, lambda i, j: F[i][j]))
            rhs = pair(v, v, a)+pair(u, u, a)+2*e
            check('AL17', lhs <= rhs+1e-12)
            z = unit([y-dot(v, u)*x for x, y in zip(v, u)])
            check('AL21', fsum(abs(x*x-y*y)+abs(2*x*y)
                               for x, y in zip(v, z)) >= 2-1e-10)
            # G_1 = W_b. Replacing its coefficient by 1 loses the drift.
            check('AL8 drift', close(diag(g), exp(.21*b)) and diag(g) > 1)
    # Repeated signs of centered insertions. A diagonal sum of time
    # multipliers must retain the total evolution (AL18).
    for n, m in product((4, 9, 16, 25), range(1, 13)):
        t = Q(1, m)
        lam = 1/sqrt(n)
        f = [Q(RNG.randint(-4, 4), 5) for _ in range(m)]
        a = b = 1
        for x in f:
            a *= float(x)*exp(lam*float(t))
            b *= x
        check('AL18 drift', close(a, float(b)*exp(lam)))


def frame_rank():
    # In a positive operator's eigenbasis the projected input columns are
    # a contraction. Each row has squared mass at most one. Use the
    # first n columns of a normalized 16 by 16 Walsh matrix, then mask.
    for n, j in product(range(1, 17), range(1, 9)):
        A = [[Q((-1)**((x & y).bit_count()), 4) if x % 5 else Q(0)
              for y in range(n)] for x in range(16)]
        b = [Q((RNG.randrange(17))**2, 256) for _ in A]
        m = [sum(z*z for z in row) for row in A]
        eps2 = Q(j*j, 64)
        rank = sum(e <= eps2 for e in b)
        check('AL19a', max(m) <= 1 and rank >=
              sum(m)-sum(e*t for e, t in zip(b, m))/eps2)


def mul(a, b):
    s, x, y, z = a
    t, u, v, w = b
    return (s*t-x*u-y*v-z*w, s*u+x*t+y*w-z*v,
            s*v+y*t+z*u-x*w, s*w+z*t+x*v-y*u)


def inv(q):
    return (q[0], -q[1], -q[2], -q[3])


def ad(q, v):
    return mul(mul(q, (0,)+tuple(v)), inv(q))[1:]


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def local_algebra():
    N = 5
    V = list(product(range(N), repeat=3))
    edges = [(x, j) for x in V for j in range(3)]
    def step(x, j):
        return tuple((t+(k == j)) % N for k, t in enumerate(x))
    def G():
        return unit(tuple(RNG.gauss(0, 1) for _ in range(4)))
    def fields(U):
        def plaquette(x, i, j):
            return mul(mul(U[x, i], U[step(x, i), j]),
                       inv(mul(U[x, j], U[step(x, j), i])))
        R, signs, code = {}, {}, {}
        for x in V:
            a, b, c = (plaquette(x, i, j) for i, j in ((0, 1), (0, 2), (1, 2)))
            def axis(q):
                return q[1:] if q[0] > 0 else tuple(-v for v in q[1:])
            r = unit(axis(a))
            t = unit(cross(r, axis(b)))
            R[x] = (r, cross(t, r), t)
            signs[x] = tuple(z[0] > 0 for z in (a, b, c))
        for x, j in edges:
            code[x, j] = tuple(dot(r, ad(U[x, j], s)) for r in R[x]
                               for s in R[step(x, j)])
        return code, signs
    U = {e: G() for e in edges}
    A, s = fields(U)
    for eps in product((-1, 1), repeat=3):
        g = {x: G() for x in V}
        moved = {(x, j): tuple((eps[j] if x[j] == 0 else 1)*a for a in
                              mul(mul(g[x], U[x, j]), inv(g[step(x, j)])))
                 for x, j in edges}
        B, t = fields(moved)
        check('flat signs', s == t)
        for e in edges:
            check('AL20', all(close(x, y) for x, y in zip(A[e], B[e])))
    # A single nonflat minus sign is invisible to Ad but not to plaquette signs.
    for e in edges[::13]:
        B, t = fields({**U, e: tuple(-x for x in U[e])})
        check('nonflat', sum(a != b for x in V for a, b in zip(s[x], t[x])) == 4
              and B == A)


if __name__ == '__main__':
    averaging()
    positive_bridge()
    local_algebra()
    frame_rank()
    print('AL134', sum(counts.values()), 'checks', counts)
