"""Finite checks for Mixed405. Standard library only. Run with python3 -IB."""
from cmath import exp, pi
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def power(m, n):
    if n == 1:
        return m
    sq = multiply(m, m)
    r = power(sq, n//2)
    return multiply(r, m) if n % 2 else r


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def norm4(a):
    inner = multiply(a, [[x.conjugate() for x in col] for col in transpose(a)])
    return sum(abs(x)**2 for row in inner for x in row)


def indices(*dims):
    return product(*(range(n) for n in dims))


def layer(p, q, dim_y, dim_z, dim_i, dim_l):
    # P and Q use the flattenings of M3. Swap the middle two input legs.
    dx = len(p)
    def entry(i1, y1, z1, l1, i0, z0, y0, l0):
        py = ((i1*dim_y+y1)*dim_i+i0)*dim_y+y0
        qz = z1*dim_z+z0
        return sum(p[x][py]*q[qz][(x*dim_l+l1)*dim_l+l0] for x in range(dx))
    return [[entry(*one, *two) for two in indices(dim_i, dim_z, dim_y, dim_l)]
            for one in indices(dim_i, dim_y, dim_z, dim_l)]


def spin():
    total = 0
    pair = list(indices(2, 2))
    for vec in [((1, 2), (2, 1)), ((2, 1), (1, 4)), ((3, 1), (2, 3))]:
        w = multiply(vec, transpose(vec))
        def site(l, r, d, u):
            return sum(a[l]*a[r]*a[d]*a[u] for a in vec)
        p = [[sum(site(l, g, y, I)*site(g, r, i, Y) for g in (0, 1))
              for I, Y, i, y in indices(2, 2, 2, 2)] for l, r in pair]
        q = [[sum(site(r, j, g, z)*site(J, l, Z, g) for g in (0, 1))
              for (l, r), (J, j) in product(pair, repeat=2)] for Z, z in pair]
        m = layer(p, q, 2, 2, 2, 2)
        # A=(3,1), C=(1,3). Quotient coordinate j=3y-x mod 8N.
        words = list(indices(2, 2, 2))
        ring = [[w[a[0]][b[-1]]*w[a[-1]][b[-1]]*int(a[1:] == b[:-1])
                 for b in words] for a in words]
        for n in range(1, 8):
            assert trace(power(m, 2*n)) == trace(power(ring, 8*n))
            total += 1
        rect = [[prod(w[a[i-1]][a[i]]*w[a[i]][b[i]] for i in (0, 1))
                 for b in pair] for a in pair]
        assert norm4(p) == norm4(q) == trace(power(rect, 4))
        # A=(6,2), C=(2,6). Coordinates i=y mod 2, j=3y-x.
        # For B=(C-A)/4 the layer advance is 4 and the shift in i is 1.
        mem = list(product(pair, repeat=3))
        transfer = [[prod(w[a[0][1-i]][b[-1][i]]*w[a[-1][i]][b[-1][i]]
                          for i in (0, 1))*int(a[1:] == b[:-1]) for b in mem] for a in mem]
        perm = [mem.index(tuple(t[::-1] for t in word)) for word in mem]
        qstep = power(transfer, 4)
        qstep = [qstep[i] for i in perm]
        assert power(qstep, 4) == power(transfer, 16)
        for ell in (1, 2):
            height = 4*ell
            direct = 0
            for word in product(pair, repeat=height):
                def get(i, j):
                    turns, j = divmod(j, height)
                    return word[j][(i-turns*ell) % 2]
                direct += prod(w[get(i,j)][get(i,j-1)] * w[get(i,j)][get(i+1,j+3)]
                               for i, j in indices(2, height))
            assert direct == trace(power(qstep, ell))
            total += 1
    return total


def roots(a):
    # Newton identities, then Durand--Kerner with independent trace checks.
    n = len(a)
    it = a
    sums = []
    coeffs = [1]
    for j in range(1, n+1):
        sums.append(trace(it))
        coeffs.append(-sum(x*y for x, y in zip(coeffs, reversed(sums)))/j)
        it = multiply(it, a)
    def poly(z):
        ans = 0
        for x in coeffs:
            ans = ans*z+x
        return ans
    radius = 2*max(abs(x)**(1/j) for j, x in enumerate(coeffs[1:], 1))
    points = [radius*exp(2j*pi*(i+.23)/n) for i in range(n)]
    for _ in range(300):
        steps = [poly(z)/prod(z-y for k, y in enumerate(points) if i != k)
                 for i, z in enumerate(points)]
        points = [x-y for x, y in zip(points, steps)]
        if max(map(abs, steps)) < 1e-10:
            break
    for j, test in enumerate(sums, 1):
        assert abs(sum(z**j for z in points)-test) <= 1e-7*(1+abs(test))
    return points


def matrices():
    rand = Random(405)
    total = 0
    best = 0
    def array(a, b):
        return [[complex(rand.uniform(-1, 1), rand.uniform(-1, 1))
                 for _ in range(b)] for _ in range(a)]
    for y, z, i, l, x in [(2,2,1,1,4), (2,2,2,1,4), (2,2,1,2,4),
                            (1,2,2,2,5), (2,1,2,2,5), (1,1,2,2,2)]:
        for _ in range(24):
            p, q = array(x, (y*i)**2), array(z*z, x*l*l)
            m = layer(p, q, y, z, i, l)
            eigen = roots(m)
            ratio = sum(abs(v)**4 for v in eigen)/(norm4(p)*norm4(q))
            assert ratio < 1+1e-9
            best = max(best, ratio)
            total += 1
    return total, best


def formulas():
    shear = contour = moments = poles = 0
    for n, L1, L2, A, V, C in product(range(5, 19), range(-2, 3), range(3),
                                      range(3), range(4), range(-2, 3)):
        # Quadratic true log trace on the surface u+Y=N(1+b).
        def g(b, w):
            u = n*b+(1-b)*w
            dy = n*b-u
            return L1*dy+Q(1,2)*(L2*dy**2-A*u**2-V*b**2)+C*u*b
        def cross(t):
            return sum(i*j*g(i*t, j*t) for i,j in product((-1,1), repeat=2))/(4*t*t)
        t = Q(1,7)
        assert (4*cross(t/2)-cross(t))/3 == C-n*A+L1
        assert (g(t,0)+g(-t,0))/t**2 == -V+2*n*C-n*n*A
        shear += 1
    for p, i, j in product(range(2, 9), range(1, 15), range(1, 19)):
        z, r = Q(i, 5), Q(j, 7)
        if z == 1 or z*r == 1:
            continue
        def f(s):
            return s**p*(1-s)
        u = z**(p+1)/(z-1)
        assert u*f(1/z) == 1
        right = sum((z*r)**d for d in range(p+1))-u*r**p
        assert (1-z*r)*right == 1-u*f(r)
        contour += 1
    for m, p in product(range(8, 32), range(2, 6)):
        s = .81
        vals = [s*exp(2j*pi*j/m) for j in range(m)]
        I = sum(abs(x)**(2*p-2)*x.imag**2 for x in vals)
        assert abs(I-m*s**(2*p)/2) < 1e-9
        for n in range(1, 2*m+1):
            assert abs(sum(x**n for x in vals)-m*s**n*(n % m == 0)) < 1e-9
            moments += 1
    # A double pole supported at a root and its rotation, no positive-axis
    # aliases above the chosen compact gap. Average all q rotated evaluations.
    for q, x in product(range(2, 27), range(1, 18)):
        z = (.02+.023j)*x
        def test(t):
            u, v = .46*t*exp(2j*pi/q), .46*t*exp(-2j*pi/q)
            return u/(1-u)**2 - v/(1-v)**2
        assert abs(sum(test(z*exp(2j*pi*j/q)) for j in range(q))) < 1e-10
        poles += 1
    return shear, contour, moments, poles


def recurrence():
    # At modulus q, paired double or higher poles have vanishing q-th
    # subsequence. Subsample after cancellation, then invert it exactly.
    count = 0
    for q, ell, deg in product(range(2, 8), range(1, 6), range(1, 5)):
        beta = Q(3, 4)
        alpha = beta**q
        seq = []
        for n in range(5, 32):
            k = q*n-ell
            seq.append((k**deg)*beta**k*int(k % q != 0))
        reduced = list(seq)
        for _ in range(deg+1):
            reduced = [reduced[0]]+[v-alpha*w for v, w in zip(reduced[1:], reduced)]
        assert not any(reduced[deg+1:])
        for _ in range(deg+1):
            for i in range(1, len(seq)):
                reduced[i] += alpha*reduced[i-1]
        assert reduced == seq
        count += 1
    return count


if __name__ == '__main__':
    print("spin joins and rational steps", spin())
    print("M4 checks, largest ratio", matrices())
    print("M15, M12, cancellation, pole tests", formulas())
    print("M17--18 subsampling and recurrence", recurrence())
