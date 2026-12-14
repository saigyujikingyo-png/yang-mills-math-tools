#!/usr/bin/env python3
"""Offline finite checks for the momentum audit. Standard library only, no I/O."""
from cmath import exp as cexp
from fractions import Fraction as Q
from itertools import product
from math import asinh, ceil, comb, cos, cosh, exp, lcm, log, pi, sin, sinh, sqrt


def check(value, label):
    if not value:
        raise AssertionError(label)


def close(a, b, tol=1e-11):
    check(abs(a-b) <= tol * (1+abs(a)+abs(b)), (a, b, abs(a-b)))


def integer_tests():
    cases = [(Q(4), Q(8), Q(32)), (Q(1),)*3, (Q(7, 3), Q(5, 11), Q(1, 7))]
    for a in cases:
        lengths = a + (Q(1), Q(2), Q(4), Q(1, 2))
        base = lcm(*(v.numerator for v in lengths))
        k0 = 16*lcm(*(int(base/v) for v in lengths))
        check(all((base/v).denominator == 1 for v in lengths), "integer cover")
        for q in range(1, 101):
            period = k0*q
            n = Q(period*3**5, base)
            check(n.denominator == 1 and n % 16 == 0, "temporal grid")
            check(all(n*x % (16*q) == 0 for x in a), "translation grid")
            scale, gamma, anchor, h0 = 7/9, 0.63, -0.31, 37.0
            h = anchor + scale*(log(period/base)+h0) - gamma
            close(log(period/base) - (h-anchor+gamma)/scale, -h0)
    for j in range(1, 161):
        modulus = lcm(*range(1, j+1))
        check(all(modulus % comb(j, k) == 0 for k in range(j+1)), "binomial")
        check(modulus*(j+1) >= 2**j, "lcm lower bound")
    bmax, q0 = 8, 17
    mods = [q0*t for t in range(1, 26)]
    modulus = lcm(*mods)
    for m in range(-5000, 5001):
        centered = [(m+q//2) % q-q//2 for q in mods]
        if max(map(abs, centered)) <= bmax:
            check(len(set(centered)) == 1, "residue alignment")
            check((m-centered[0]) % modulus == 0 and m == centered[0],
                  "integer recovery")
    check((modulus > 0) and all(modulus % q == 0 for q in mods),
          "counterexample without a label cutoff")
    # Weights for all insertions at one layer are summed before taking powers.
    for p in range(1, 20):
        degree = 2*p+4
        check(Q(degree+1, 2) > p, "Taylor exponent")
    print("PASS  integer periods, shared residues, alias counterexample, Taylor order")


def chirp_tests():
    # Finite exact algebra for CHIRP, with t in units of the short space.
    for x in (Q(1, 7), Q(7, 3), Q(4), Q(32)):
        q = ceil(4*x)
        t = x/q
        check(9*t/4 <= Q(9, 16), "label exponent")
        for i in range(33):
            s = Q(i, 128)
            angle = 1/(2*q*(1+s))-Q(1, q)
            # New pure spatial vector in (time + x, x - time) coordinates.
            check(x-q*t == 0 and x+q*t*(1+2*s) == 2*x*(1+s), "period basis")
            check(-t*(1+2*s)/(2*x*(1+s)) == angle, "chirp angle")
            for m, n in product((-7, -1, 1, 7), range(-9, 10)):
                d1 = (m-n/(2*(1+s)**2))/q
                d2 = n/(q*(1+s)**3)
                lower = Q(abs(m), 2*q)
                check(abs(d1 if abs(n) < abs(m) else d2) >= lower, "phase")
            for h in (Q(0), Q(1, 3), Q(10)):
                check(h*h*(1-4*s)+8*h >= 0, "convexity of one-sided kernel")
        check((1-4*Q(1, 8))*Q(1, 8) == Q(1, 16), "matched lower integral")
    print("PASS  chirp basis, first/second derivative split, one-sided convexity")


def shear_tests():
    sizes, b, nt = (3, 4, 2), (2, 2, 1), 5
    shape = (*sizes, nt)
    phi, psi = (Q(1, 3), Q(-1, 5), Q(1, 7)), Q(2, 9)
    p = tuple((h+f)/n for h, f, n in zip((1, -1, 0), phi, sizes))
    q = (*p, (psi + sum(w*t for w, t in zip(p, b))-2)/nt)

    def edge(x, a):
        v = list(x)
        v[a] += 1
        t, v[3] = divmod(v[3], nt)
        deck = [t]
        for i in range(3):
            l, v[i] = divmod(v[i]+t*b[i], sizes[i])
            deck.insert(i, l)
        return tuple(v), tuple(deck)

    for x in product(*(range(n) for n in shape)):
        for a in range(4):
            y, d = edge(x, a)
            # Sign of the temporal shear and winding phase, in full turns.
            value = sum((w-v)*u for w, v, u in zip(y, x, q))
            value += sum(u*v for u, v in zip(d, (*phi, psi)))
            check((value-q[a]).denominator == 1, "sheared Fourier eigenvector")
            for c in range(4):
                z, e = edge(x, c)
                z1, f1 = edge(y, c)
                z2, f2 = edge(z, a)
                check(z1 == z2 and all(d[i]+f1[i] == e[i]+f2[i]
                                      for i in range(4)), "flat deck")
    check(edge((0, 0, 0, nt-1), 3) == ((*b, 0), (0, 0, 0, 1)),
          "fourth tree cycle")
    for t, omega, angle in product((5, 18, 79), (0.0, 1e-5, 0.2, 0.91),
                                    (0.0, 1e-6, 1.94, pi)):
        om = lambda l: 4*(sinh(omega/2)**2 + sin((2*pi*l+angle)/(2*t))**2)
        omit = sum(log(om(l)) for l in range(1, t))
        if omega == 0 and angle == 0:
            expected = 2*log(t)
        else:
            expected = log(4*(sinh(t*omega/2)**2 + sin(angle/2)**2)/om(0))
        close(omit, expected)
    print("PASS  sheared tree, deck cocycle, signed color phases, deleted temporal mode")


def gap_tests():
    # Two windows and the exact integer count in (W6), including negative windings.
    period, cuts = 23, (4, 12, 22)
    windows, empty = (1, 2, 8, 9, 16, 17), (5, 6, 6)
    check(sum(empty)+len(windows) == period, "length bookkeeping")
    total = 0
    for j, t, r in product(windows, windows, range(-5, 6)):
        end = t+r*period
        counts = tuple(r + int(t > a) - int(j > a) for a in cuts)
        direct = tuple((1 if end >= j else -1)*sum(
            z % period == a for z in range(min(j, end), max(j, end))) for a in cuts)
        check(counts == direct, "signed crossings")
        check(sum(d*abs(v) for d, v in zip(empty, counts)) <= abs(end-j),
              "crossings pay full gaps")
        total += 1
    for q in (2, 3, 5, 7):
        # Exact group-ring identity. The character exponent is retained as a residue.
        for g in (1, 2, 3):
            for m in range(q):
                matrix = [[0]*q for _ in range(q)]
                for b in product(range(q), repeat=g):
                    matrix[sum(b) % q][sum(m*t for t in b) % q] += 1
                check(all(matrix[t][m*t % q] == q**(g-1) for t in range(q)),
                      "product of equal finite characters")
    print(f"PASS  {total} signed window crossings, joint character averaging")


def inverse_and_det(matrix):
    n = len(matrix)
    rows = [list(line)+[int(i == j) for j in range(n)]
            for i, line in enumerate(matrix)]
    det = 1
    for k in range(n):
        i = max(range(k, n), key=lambda j: abs(rows[j][k]))
        if i != k:
            rows[i], rows[k] = rows[k], rows[i]
            det = -det
        p = rows[k][k]
        check(abs(p) > 1e-14, "singular test matrix")
        det *= p
        rows[k] = [z/p for z in rows[k]]
        for i in range(n):
            f = rows[i][k]
            if i != k and f != 0:
                rows[i] = [a-f*b for a, b in zip(rows[i], rows[k])]
    return [row[n:] for row in rows], det


def winding_tests():
    # A charged complex Gaussian, i.e. two real colors with opposite phases.
    # The independent exact calculation is a periodic tridiagonal matrix inverse.
    size, nt, seam = 5, 14, 4
    phi = 2*pi/3
    p = phi/size
    omega = 2*asinh(sin(p/2))
    gamma, threshold = 0.7, 0.52
    windows = (1, 2, 7, 8)

    def observable(c11, c77, c17, c71, det_ratio):
        # 1{|z_1|^2 >= threshold} exp(-gamma |z_7|^2) in a complex Gaussian.
        denominator = 1+gamma*c77
        conditional = c11-gamma*c17*c71/denominator
        return cexp(-threshold/conditional)/denominator/det_ratio

    def direct(a, b, theta):
        mat = [[0j]*nt for _ in range(nt)]
        for j in range(nt):
            mat[j][j] = 2*cosh(omega)
            z = cexp(1j*(p*a if j == seam else theta+p*b if j == nt-1 else 0))
            mat[j][(j+1) % nt] = -z
            mat[(j+1) % nt][j] = -z.conjugate()
        inv, det = inverse_and_det(mat)
        return inv, det*exp(-nt*omega)

    def lifted(a, b, theta, compare=False):
        # Periodization of the infinite-line inverse and log determinant.
        angle = theta+p*(a+b)

        def cov(j, l):
            patch = p*a*(int(l > seam)-int(j > seam))
            return sum(cexp(1j*(r*angle+patch) - omega*abs(l+r*nt-j))
                       for r in range(-14, 15))/(2*sinh(omega))

        logdet = -sum(cexp(1j*r*angle-omega*nt*abs(r))/abs(r)
                      for r in range(-14, 15) if r)
        ratio = cexp(logdet)
        if compare:
            inv, det = direct(a, b, theta)
            close(ratio, det)
            for j, l in product(windows, repeat=2):
                close(cov(j, l), inv[j][l])
            close(observable(cov(1, 1), cov(7, 7), cov(1, 7), cov(7, 1), ratio),
                  observable(inv[1][1], inv[7][7], inv[1][7], inv[7][1], det))
        return observable(cov(1, 1), cov(7, 7), cov(1, 7), cov(7, 1), ratio)

    def average(a, b, compare=False):
        return sum(lifted(a, b, t*phi, compare) for t in range(3))/3

    single = [average(a, 0) for a in range(size)]
    table = {}
    for a, b in product(range(size), repeat=2):
        table[a, b] = average(a, b, True)
        close(table[a, b], single[(a+b) % size])
    for m in range(size):
        line = sum(v*cexp(-2j*pi*m*a/size) for a, v in enumerate(single))/size
        pair = sum(v*cexp(-2j*pi*m*(a+b)/size)
                   for (a, b), v in table.items())/size**2
        close(line, pair)
        if m == 1:
            check(abs(line) > 1e-10, "nonzero Fourier coefficient")
    a, b = 0.37+0.35j, -0.19-0.53j
    for t in range(3):
        close(lifted(a+size, b, t*phi-phi), lifted(a, b, t*phi))
        close(lifted(a, b+size, t*phi-phi), lifted(a, b, t*phi))
    close(average(a+size, b), average(a, b))
    close(average(a, b+size), average(a, b))
    no_average = abs(lifted(0, 0, 0)-lifted(size, 0, 0))
    check(no_average > 1e-5, "period fails with the color seam frozen")
    print("PASS  W3/W4 against 75 inverses, indicator insertion, two complex periods")
    print(f"CONTROL  fixed-color period defect = {no_average:.9g}")


def noncommuting_tests():
    # A time-dependent 2-by-2 potential and a nontrivial time holonomy O.
    # H_{t+T}=O H_t O^* and [H_t,O]!=0. The lifted Green blocks can be
    # computed without using (W3), by inversion with Dirichlet boundaries.
    period, copies = 5, 6
    angle, twist = 0.69, 0.91
    phase = cexp(1j*twist)

    def rotation(n):
        a = n*angle
        return ((cos(a), -sin(a)), (sin(a), cos(a)))

    def potential(j):
        turn, pos = divmod(j, period)
        base = ((5.6 + 0.13*pos, 0.14*(1+pos)), (0.14*(1+pos), 6.8-0.09*pos))
        o = rotation(turn)
        return [[sum(o[a][s]*base[s][t]*o[b][t]
                     for s, t in product(range(2), repeat=2))
                 for b in range(2)] for a in range(2)]

    def make_matrix(lo, hi, periodic):
        matrix = [[0j]*(2*(hi-lo)) for _ in range(2*(hi-lo))]
        for j in range(lo, hi):
            h = potential(j)
            first = 2*(j-lo)
            for a in range(2):
                for b in range(2):
                    matrix[first+a][first+b] = h[a][b]
                if j+1 < hi:
                    matrix[first+a][first+a+2] = matrix[first+a+2][first+a] = -1
        if periodic:
            o = rotation(1)
            for a, b in product(range(2), repeat=2):
                matrix[-2+a][b] = -phase*o[a][b]
                matrix[b][-2+a] = -phase.conjugate()*o[a][b]
        return matrix

    direct, _ = inverse_and_det(make_matrix(0, period, True))
    lo, hi = -copies*period, (copies+1)*period
    inverse, _ = inverse_and_det(make_matrix(lo, hi, False))
    right_error = wrong_order = 0.0
    for j, l, a, b in product(range(period), range(period), range(2), range(2)):
        correct = wrong = 0j
        for r in range(1-copies, copies):
            o, t, s = rotation(r), 2*(j-lo), 2*(l+r*period-lo)
            correct += phase**r * sum(inverse[t+a][s+c]*o[c][b] for c in range(2))
            wrong += phase**r * sum(o[a][c]*inverse[t+c][s+b] for c in range(2))
        value = direct[2*j+a][2*l+b]
        right_error = max(right_error, abs(correct-value))
        wrong_order = max(wrong_order, abs(wrong-value))
    check(right_error < 1e-12 and wrong_order > 1e-5, "noncommuting winding")
    print(f"PASS  time-dependent color blocks, W3 error = {right_error:.3g}")
    print(f"CONTROL  placing O on the wrong side = {wrong_order:.9g}")


def decay_tests():
    # Full temporal derivative of A is unavailable. The electric weight removes the loss.
    n = 2048
    for y in (5, 20, 500, 2000):
        m_pi = y**-2
        norm = sqrt(m_pi)*2*sin(pi/n)
        check(1/(n*norm) > y/(2*pi), "unweighted loss")
        check(sqrt(m_pi)/(n*norm) < 0.16, "electric compensation")
    ratios = []
    for n in (16, 64, 256, 1024):
        p = 2*pi/n
        omega = 2*asinh(sin(p/2))
        ratios.append(omega/p)
        check(omega < p, "no exact continuum slope at fixed mesh")
        if n >= 64:
            check(2*cosh(omega)-2*cosh(0.99*p) > 0, "weighted real part")
        check(2*cosh(omega)-2*cosh(p) < 0, "slope one fails on the mesh")
    check(all(x < y for x, y in zip(ratios, ratios[1:])), "continuum slope")
    print("PASS  electric compensation and low-mode rates", *(f"{x:.8f}" for x in ratios))


def shape_tests():
    # Exact equality cases for the Euclidean triangle inequality on an anisotropic torus.
    a = (Q(4), Q(8), Q(32))
    m = (2, -4, 6)
    splits = []
    for v in product(range(-4, 5), repeat=3):
        w = tuple(i-j for i, j in zip(m, v))
        dot = lambda x, y: sum(Q(i*j)/(r*r) for i, j, r in zip(x, y, a))
        if dot(v, w) >= 0 and dot(v, w)**2 == dot(v, v)*dot(w, w):
            splits.append(v)
    check(splits == [(0, 0, 0), (1, -2, 3)], "collinear occupation")
    for j in range(1, 25):
        delta = Q(1, 10*j+1)
        check((1-3*delta)*(1-delta) >= 1-4*delta, "exponent book-keeping")
    print("PASS  directional threshold, exact collinear split, gap exponent")


if __name__ == "__main__":
    integer_tests()
    chirp_tests()
    shear_tests()
    gap_tests()
    winding_tests()
    noncommuting_tests()
    decay_tests()
    shape_tests()
