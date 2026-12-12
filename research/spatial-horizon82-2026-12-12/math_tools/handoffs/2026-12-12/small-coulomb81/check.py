"""Offline integer, rational and finite-sample checks for the common time bound."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import asin, asinh, cos, fsum, pi, sin, sqrt


def need(test, label):
    if not test:
        raise ArithmeticError(label)


def inverse(a):
    n = len(a)
    rows = [[F(x) for x in row]+[F(i == j) for j in range(n)]
            for i, row in enumerate(a)]
    for i in range(n):
        p = rows[i][i]
        need(p > 0, "positive Cartan pivot")
        rows[i] = [x/p for x in rows[i]]
        for j in range(n):
            if i == j:
                continue
            p = rows[j][i]
            rows[j] = [x-p*y for x, y in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def exceptional(n):
    # Simple roots 1-3-4-5-..., with 2 attached to 4.
    a = [[2*int(i == j) for j in range(n)] for i in range(n)]
    for i, j in [(0, 2), (1, 3)] + [(k, k+1) for k in range(2, n-1)]:
        a[i][j] = a[j][i] = -1
    d = inverse(a)
    roots = [tuple(int(j == i) for j in range(n)) for i in range(n)]
    seen = set(roots)
    for v in roots:
        for j, col in enumerate(a):
            w = list(v)
            w[j] -= sum(x*y for x, y in zip(v, col))
            t = tuple(w)
            if t not in seen:
                roots.append(t)
                seen.add(t)
                need(len(seen) <= 126, "finite Weyl closure")
    m = tuple(max(col) for col in zip(*roots))
    expected = {6: (1, 2, 2, 3, 2, 1), 7: (2, 2, 3, 4, 3, 2, 1)}
    need(m == expected[n] and m in seen, "D24 highest root")
    need(len(roots) == (72 if n == 6 else 126), "D24 root count")
    need(all(min(v) >= 0 or max(v) <= 0 for v in roots), "positive roots")
    c2, c4, q = (24, 18, 32) if n == 6 else (36, 24, 54)
    for i, j in combinations_with_replacement(range(n), 2):
        need(sum(b[i]*b[j] for b in roots) == c2*d[i][j], "D24 second")
    tests = 0
    for i, j, k, l in combinations_with_replacement(range(n), 4):
        moment = sum(b[i]*b[j]*b[k]*b[l] for b in roots)
        rhs = c4*(d[i][j]*d[k][l]+d[i][k]*d[j][l]+d[i][l]*d[j][k])
        need(3*moment == rhs, "D24 fourth")
        tests += 1
    for i, mark in enumerate(m):
        if mark == 1:
            need(c2*d[i][i] == q and c4*d[i][i]**2 == q, "D24 normalization")
    gram = [[d[i][j]/(m[i]*m[j]) for j in range(n)] for i in range(n)]
    for i, j in product(range(n), repeat=2):
        centre = 0 if n == 6 and j < 4 else n-1
        extra = F(n == 7 and i == j == 1, 8)
        need(gram[i][j] <= gram[i][centre]+extra, "D25 cell")
    if n == 7:
        need(sum(abs(b[1]) == 1 for b in roots) == 70, "D26 degree one")
        need(F(4)*F(1, 8)/d[-1][-1] == F(1, 3), "D25 excess")
    return len(roots), tests


def classic(r):
    # With standard coordinate metric the sum over all roots is scalar.
    for kind in ("B", "C", "D"):
        roots = []
        if kind != "D":
            t = 1 if kind == "B" else 2
            for i in range(r):
                roots.append(tuple(int(k == i)*t for k in range(r)))
        for i in range(r):
            for j in range(i+1, r):
                for s in (-1, 1):
                    roots.append(tuple(int(k == i)+s*int(k == j) for k in range(r)))
        cad = {"B": 4*r-2, "C": 4*(r+1), "D": 4*(r-1)}[kind]
        cols = list(zip(*roots))
        for i, j in combinations_with_replacement(range(r), 2):
            need(2*sum(x*y for x, y in zip(cols[i], cols[j])) == cad*(i == j),
                 "D12/D15 metric")
        if kind != "C":
            need(2*sum(x[0] == 1 for x in roots) == cad, "D13 Q_v")
        if kind != "B":
            need(2*sum(sum(x) == 2 for x in roots) == cad*r//4, "D11 Q_s")


def power_checks():
    r0, h0 = F(7, 15), F(1, 15)
    delta, sigma, smooth = F(99, 100), F(49, 50), F(3, 10)
    lo, cutoff, price = F(7, 10), F(1, 8), F(27, 100)
    need(2*delta-1-smooth == F(68, 100), "D32 scalar error")
    need(2*delta-sigma-2*smooth == F(2, 5), "D32 tilt")
    need(smooth > price > 2*cutoff, "D36 quadratic room")
    need(F(9, 10)*cutoff > h0, "D46 tube")
    edge = r0/F(9, 10)
    need(edge == F(14, 27) < F(2, 3), "D47 crossing")
    need(min(r0*F(3, 2), edge+r0/2, 2*edge-r0/2) == lo, "D47 endpoints")
    need(F(9, 10)*F(3, 2) == F(27, 20), "D47 moving wells")
    need(F(7, 20)*cutoff > F(1, 30) == lo-F(2, 3), "D49 slack")
    need(F(8, 1)/F(22, 7)**2 > F(4, 5) > F(7, 9), "D7 slope")
    need(F(25, 12) < F(9, 4) and F(54, 35) < 2, "D23 constants")
    for r in range(2, 100):
        R = max(5, r)
        b = 2-F(1, R)
        need((2*r-1)/b <= r and R >= r and R-1 >= 4, "D19-D22")
        need(r < 5 or b == F(4*r-2, 2*r), "D22 sharpness")
    for ratio in [F(j, 100) for j in range(1, 101)]:
        # In D60-D61 set a=A=l=1 and d/a^2=ratio.
        k = (4-2*ratio)/3
        need(4*k*F(2, 3) == F(16, 9)*(2-ratio) < F(32, 9),
             "D61 corner action")


def spectrum(m, t, width=4):
    other = [sin(pi*j/width)**2+sin(pi*k/width)**2
             for j, k in product(range(width), repeat=2)]
    return fsum(2*asinh(sqrt(v+sin((2*pi*k+t)/(2*m))**2))
                for v in other for k in range(m))


def lattice(m, width, steps):
    zero = spectrum(m, 0, width)
    top = spectrum(m, pi, width)-zero
    n = 64*steps
    row = [(spectrum(m, pi*j/n, width)-zero)/top for j in range(n+1)]
    # Trapezoids only for the separate normalized primitive in D7.
    primitive = [0.]
    for a, b in zip(row, row[1:]):
        primitive.append(primitive[-1]+sqrt(max(0., a))+sqrt(max(0., b)))
    phi = row[::64]
    # The desired primitive is measured from pi back to the sample.
    u = [(1-primitive[(steps-abs(2*j-steps))*64]/primitive[-1]) *
         (1 if 2*j >= steps else -1) for j in range(steps+1)]
    return phi, u


def phase_tables(n):
    harmonic = [sin(pi*i/(2*n))**2 for i in range(n+1)]
    yield harmonic, [-cos(pi*i/n) for i in range(n+1)]
    parabola = [i*(2*n-i)/(n*n) for i in range(n+1)]
    z = [2*i/n-1 for i in range(n+1)]
    yield parabola, [2*(asin(v)+v*sqrt(1-v*v))/pi for v in z]
    yield lattice(4, 4, n)
    yield lattice(4, 9, n)
    yield lattice(10, 4, n)


def check_chambers(n):
    cases = pairs = 0
    c = [cos(pi*i/n) for i in range(n+1)]
    for row, u in phase_tables(n):
        def phi(k):
            return row[min(k % (2*n), (-k) % (2*n))]
        deficit = [1-phi(2*i) for i in range(n+1)]
        gram = [[2*(phi(i+j)+phi(i-j))-phi(2*i)-phi(2*j)
                 for j in range(n+1)] for i in range(n+1)]
        for i, j in product(range(n+1), repeat=2):
            lower = deficit[i]+deficit[j]-2*c[i]*c[j]
            need(gram[i][j] >= max(0., lower)-1e-10, "D8")
            if i >= j:
                for k in range(65):
                    lam = k/64
                    if i+j <= n and lam > phi(i+j)+1e-12:
                        continue
                    v = min(lam, phi(i+j))+min(lam, phi(i-j))+phi(j)-lam
                    need(v >= max(0., lam-phi(i))/4-1e-10, "D21")
                    pairs += 1
        for r in range(2, 10):
            for y in combinations_with_replacement(range(n+1), r):
                if sum(u[j] for j in y) > 1e-10:
                    continue
                cases += 1
                cost = sum(gram[i][j] for a, i in enumerate(y) for j in y[:a])
                bound = (r+1)*sum(deficit[j] for j in y if 2*j > n)
                need(cost >= bound-1e-8, "D9")
                if r >= 4:
                    for k, j in enumerate(y[:-1]):
                        if y[-1]+j <= n:
                            continue
                        paid = sum(1-c[i]*c[j] for l, i in enumerate(y[:-1])
                                   if k != l)
                        need(paid >= 1-c[j]-1e-9, "D17")
    return cases, pairs


def main():
    power_checks()
    for n in (6, 7):
        print("E rank, roots, quartic coefficients", n, *exceptional(n))
    for r in range(2, 18):
        classic(r)
    print("classical metric checks 48 tables")
    print("closed half chambers, single-pair prices", *check_chambers(8))
    print("D1-D62 finite checks passed")


if __name__ == "__main__":
    main()
