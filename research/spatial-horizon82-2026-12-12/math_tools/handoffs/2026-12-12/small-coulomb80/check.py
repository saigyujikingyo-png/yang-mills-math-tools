"""Offline checks for SU(N) radial barriers. No files, network or Python extensions."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import asinh, cos, fsum, hypot, log1p, pi, sin, sqrt


def need(test, label):
    if not test:
        raise ArithmeticError(label)


def fourth(xs):
    n = len(xs)
    q = 2*(n-1)
    s = sum(xs)
    x = [n*a-s for a in xs]
    v2 = sum(a*a for a in x)
    v4 = sum(a**4 for a in x)
    need(v4*n*(n-1) <= (n*n-3*(n-1))*v2*v2, "B7")
    d2 = sum((a-b)**2 for a in xs for b in xs)
    d4 = sum((a-b)**4 for a in xs for b in xs)
    need(d2*n == 2*v2 and d4*q <= d2*d2, "B8")


def grid(n, m):
    # Eigenangles in units 2*pi/m. Set the smallest residue to zero.
    # Lift a cyclic prefix of residues by one turn and remove the mean.
    q = 2*(n-1)
    factors = [2.0**k for k in (-4, 0, 5, 14)]
    sin2 = [sin(pi*i/m)**2 for i in range(m+1)]
    logs = [[log1p(a*u) for u in sin2] for a in factors]
    count = outer = boundary = ties = 0
    for rest in combinations_with_replacement(range(m+1), n-1):
        xs = (0,)+rest
        scores = []
        for j in range(n):
            y = tuple(x + m*(i < j) for i, x in enumerate(xs))
            s = sum(y)
            scores.append((4*(n*sum(x*x for x in y)-s*s), y))
        score, y = min(scores)
        den = (n-1)*m*m
        need(sum(u < den for u, _ in scores) <= 1, "B2 disjoint interiors")
        ties += sum(u == score for u, _ in scores) > 1
        fourth(y)
        hist = [0]*(m+1)
        for a, b in product(xs, repeat=2):
            hist[abs(a-b)] += 1
        chord = fsum(h*v for h, v in zip(hist, sin2))
        trace2 = fsum(cos(2*pi*x/m) for x in xs)**2 + fsum(
            sin(2*pi*x/m) for x in xs)**2
        need(abs(2*chord+trace2-n*n) <= 5e-12, "B12 trace identity")
        if score >= den:
            need(trace2 <= (n-2)**2+5e-12, "B5")
            outer += 1
            boundary += score == den
        target = sin(0.5*pi*sqrt(min(score/den, 1.0)))**2
        need(chord >= q*target-5e-12, "B10 chord")
        for a, log in zip(factors, logs):
            value = fsum(h*v for h, v in zip(hist, log))
            need(value >= q*log1p(a*target)-5e-10, "B10 logarithm")
        count += 1
    need(boundary and ties, "must sample vertices and equidistant walls")
    return count, outer, boundary, ties


def tangent():
    count = 0
    for i in (-7, -1, 0, 3, 9, 16):
        a = 2.0**i
        for j in range(1, 129):
            t = pi*j/128
            r = sin(t/2)**2
            phi = log1p(a*r)
            phi1 = a*sin(t)/(2*(1+a*r))
            b = (t*phi1/2-phi)/t**4
            need(b <= 2e-12, "B11 derivative")
            for k in range(257):
                v = pi*k/128
                x = v*v
                rhs = x*(phi/t**2+(x-t*t)*b)
                need(rhs <= log1p(a*sin(v/2)**2)+1e-10, "B11 tangent")
                count += 1
    return count


def folded():
    # Two touching balls. Test moves from the exterior which choose a
    # different centre. The tangent offset near the contact is sqrt(step).
    count = 0
    worst = 0.0
    for p in (5, 10, 16, 20):
        step = 2.0**(-p)
        for k, j, a, b in product(range(4), range(9), range(1, 9), range(-4, 5)):
            x, y = -k*step/8, j*sqrt(step)/4
            u, v = a*step/4, b*step/4
            left = hypot(1+x, y)
            right = hypot(x+u-1, y+v)
            if left <= 1 or right >= 1:
                continue
            tangent = ((1+x)*u+y*v)/left
            ratio = max(0.0, 1-right-tangent)/(u*u+v*v)
            worst = max(worst, ratio)
            need(ratio <= 5.0, "B18 exterior")
            count += 1
    need(count > 100 and worst > 0.01, "must see nonzero second-order cost")
    return count, worst


def phi_sums(lengths, axis, samples=40):
    m = lengths[axis]
    others = [a for i, a in enumerate(lengths) if i != axis]
    ab = [sin(pi*k/others[0])**2+sin(pi*j/others[1])**2
          for k in range(others[0]) for j in range(others[1])]

    def raw(theta):
        return fsum(2*asinh(sqrt(sin((2*pi*k+theta)/(2*m))**2+a))
                    for k in range(m) for a in ab)
    zero = raw(0)
    return [raw(pi*j/samples)-zero for j in range(samples+1)]


def original_lattice():
    seen = 0
    for axes in ((4, 4, 4), (4, 5, 6), (5, 5, 13), (4, 9, 11)):
        n = 40
        rows = [phi_sums(axes, i, n) for i in range(3)]
        for i, row in enumerate(rows):
            slopes = [(row[k+1]-row[k])/(2*n-2*k-1) for k in range(n)]
            need(min(slopes) > 0 and all(b >= a-2e-12 for a, b in
                                        zip(slopes, slopes[1:])), "B14 convexity")
            for j in range(3):
                if axes[i] < axes[j]:
                    continue
                need(all(axes[i]*u <= axes[j]*v+2e-10
                         for u, v in zip(row, rows[j])), "B15 order")
            seen += 1
    return seen


def powers():
    r, v, s, d = F(7, 15), F(12, 25), F(49, 50), F(99, 100)
    g = F(7, 10)
    need(2*v < s and v > r and s-2*v == F(1, 50), "B13 small angles")
    need(2*d-1-F(1, 4) == F(73, 100) > g, "B21 derivative")
    need(F(47, 50)-r/2 == F(53, 75) > g, "B21 integrated cost")
    need(2*v > F(47, 50) and 2*v > 2*r, "B22 absorption")
    need(F(1, 2)-r == F(1, 30), "B30 low threshold")
    need(F(1, 2)+r/2 == F(11, 15) > g, "B31 first order")
    need(1-r/2 == F(23, 30) > g, "B31 second order")
    need(F(2, 3)+F(1, 30) == g, "B34 threshold")
    need(F(1, 2)+F(1, 30) < F(2, 3), "B37 high branch")


def static_cases():
    # Uniform rational enclosure in B42-B46, using e>2 and pi<22/7.
    need(F(22, 7)**4/8 < 13, "B42 integral")
    err = F(13, 16**2) + 15*F(22, 7)*16/(2**16)
    need(err < F(1, 16) and F(1, 2**48) < F(1, 16), "B43")
    need(F(15*6, 17*4) == F(45, 34) and
         1-F(5, 4)/F(45, 34) == F(1, 18), "B46")
    circles = 0
    for r in range(2, 33):
        for kind in ("B", "C"):
            if kind == "C" and r % 2:
                continue
            # The angles are in pi units, j in half-integer units.
            if kind == "C":
                x, j, single = [0]*(r//2)+[1]*(r//2), [1]*r, 2
            else:
                x, j, single = [1]*r, [2]+[0]*(r-1), 1

            def roots(y):
                out = [sign*single*v for sign in (-1, 1) for v in y]
                for k, v in enumerate(y):
                    for z in y[:k]:
                        out.extend((v+z, v-z, -v+z, -v-z))
                return out
            q = sum(abs(a) == 2 for a in roots(j))
            npi = sum(a % 2 for a in roots(x))
            if kind == "C":
                need(q == r*(r+1) and npi == r*r, "B45")
            else:
                need(q == 4*r-2 and npi == 2*r, "B47")
            circles += 1
    vals = phi_sums((16, 4, 4), 0)
    for j, val in enumerate(vals[1:], 1):
        t = pi*j/(len(vals)-1)
        ratio = 16*val/(t*(2*pi-t)/(2*pi))
        need(15/16 <= ratio <= 17/16, "B43 actual spectrum")
    return circles, 16*vals[-1]/(pi/2)


def main():
    powers()
    counts = [grid(n, 8) for n in range(2, 10)]
    for n in range(2, 33):
        for k in range(1, n):
            fourth((0,)*k+(1,)*(n-k))
        fourth(tuple(range(n)))
        fourth(tuple((i*i*67+947*i+389) % 29 for i in range(n)))
        if n >= 3:
            need((2*n-3)**2 >= 4*(n-1), "B6 endpoint")
    print("SU(N) grid, outside, boundary, ties", *map(sum, zip(*counts)))
    print("scalar supports", tangent())
    print("switched centres, largest sampled residual", *folded())
    print("original lattice rows", original_lattice())
    print("static cases, m*Phi(pi)/F(pi) at (16,4,4)", *static_cases())
    print("B1-B47 sampled identities and exact exponent checks passed")


if __name__ == "__main__":
    main()
