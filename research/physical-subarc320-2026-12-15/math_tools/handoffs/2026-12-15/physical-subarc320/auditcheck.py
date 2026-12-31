"""Independent finite checks for the two-cut argument. Python standard library only."""
from collections import Counter
from fractions import Fraction as F
from math import ceil, comb, cos, exp, fsum, pi
from pathlib import Path
import re


def geometry(out):
    for Y in (F(19, 2), F(23), F(303, 13), F(81, 2)):
        for x in (1 - 1 / Y, F(1), 1 + 1 / Y):
            j = ceil(Y / x)
            for p in (2, 5, 7):
                for m in range(p+1):
                    delta = F(m, p)
                    q = j + 2 * delta
                    t = Y / q
                    for r in range(-3, 4):
                        w = r + delta
                        if 3 * abs(w) > q:
                            continue
                        U, V = Y / (q-2*w), 2*Y*q / (q+2*w)
                        s, h = (U+V/(2*q))/2, (U-V/(2*q))/2
                        theta = h / Y
                        assert s == Y*q/(q*q-4*w*w)
                        assert U*V == 2*s*Y
                        assert (j-2*r)*s - V/2 == 0
                        assert (j-2*r)*h + V/2 == Y
                        for y in (F(3, 4), F(7, 8), F(1), F(17, 16)):
                            A, B = (s, h, 0), (-V/2, V/2, 0)
                            W = ((j*s-V/2)/2, (j*h+V/2)/2, y)
                            P = tuple(c-r*a for a, c in zip(A, W))
                            R = tuple(2*c-j*a-b for a, b, c in zip(A, B, W))
                            assert P == (0, Y/2, y) and R == (0, 0, 2*y)
                            assert tuple(2*a-b for a, b in zip(P, R)) == (0, Y, 0)
                            assert (A[0]*B[1]-A[1]*B[0])*y == s*P[1]*R[2]
                            assert (j*t-Y)/2 == -delta*t
                            out["basis"] += 1
                        inc = F(1, 23)
                        q1, w1 = q+2*inc, w+inc
                        theta1 = 2*w1 / (q1*q1-4*w1*w1)
                        s1 = Y*q1 / (q1*q1-4*w1*w1)
                        assert (theta1-theta) / inc == 2/((q+2*w)*(q1+2*w1))
                        assert s1-s == -Y*(theta1-theta)
                        for k in (-10**9, -1, 3, 10**18+1):
                            freq = 2*k / q**2
                            assert k*theta == freq*w + 4*freq*w**3/(q*q-4*w*w)
                            out["phase"] += 1


def beta_coeffs(R, n):
    # Q'(B) = (2n-1)! / (n-1)!^2 * [B(1-B)]^(n-1).
    # Integrate term by term, then expand B^l directly.
    q = [F(0)] * ((2*n-1)*R+1)
    for i in range(n):
        ell = n + i
        m = ell * (R-1)
        c = F(n*comb(2*n-1, n)*(-1)**i*comb(n-1, i), ell*(R-1)**m)
        for k in range(m+1):
            q[ell+k] += c * comb(m, k) * (-1)**k * R**(m-k)
    return q


def polynomial(out):
    for R in (3, 5, 8, 14):
        for n in (1, 2, 3, 5):
            q = beta_coeffs(R, n)
            assert all(a == 0 for a in q[:n]) and q[n] > 0
            assert sum(q) == 1
            assert sum(abs(a)/100**j for j, a in enumerate(q)) <= F(1, 8)**n
            assert 1 + sum(abs(a) for a in q) <= 16**(2*n)
            for i in range(1, 2*n+1):
                actual = -sum(c*comb(k, i) for k, c in enumerate(q) if k >= i)
                expected = 0 if i < 2*n else comb(2*n-1, n)*F(R, 2*(R-1))**n
                assert actual == expected
                out["jet"] += 1
            for z in (F(0), F(1, 5), F(3, 4), F(1), F(13, 8), F(R-1), F(R)):
                b = z * ((R-z)/(R-1))**(R-1)
                p = sum(comb(2*n-1, i)*b**i*(1-b)**(2*n-1-i) for i in range(n))
                assert p == 1 - sum(c*z**k for k, c in enumerate(q))
                assert 0 <= p <= 1
                out["complement"] += 1
            for d in (1, 3):
                L, sigma = 4*d*(len(q)-1), F(1, 2)
                # Each triple contains multiplicity, sign of the insertion, e^(lambda/L).
                rows = [(10**350, 1, F(1)), (2, 1, F(3, 4)), (5, 1, F(5, 4)),
                        (3, -1, F(2, 3)), (7, -1, F(1)), (2, -1, F(7, 6))]
                def trace(m, twist=False):
                    return sum(mult*(sign if twist else 1)*u**m for mult, sign, u in rows)
                scalar = trace(L) - sum(c*trace(L-d*j, True) for j, c in enumerate(q))
                spectral = 0
                for mult, sign, u in rows:
                    z = u**(-d)
                    b = z*((R-z)/(R-1))**(R-1)
                    p = sum(comb(2*n-1, i)*b**i*(1-b)**(2*n-1-i) for i in range(n))
                    spectral += mult*u**L*(p if sign == 1 else 2-p)
                assert spectral == scalar
                diff = sigma*(trace(L-1)-2*trace(L)+trace(L+1))
                assert diff == sum(mult*(sigma*u)**(L-1)*(sigma*u-sigma)**2
                                   for mult, _, u in rows) / sigma**L
                out["joint_trace"] += 1


def schur(out):
    # H has a known spectral decomposition. The triangular matrix has
    # off-diagonal entries 2 H_ij above the diagonal, 0 below it, and
    # r_i = H_ii + O(gamma^2) + i O(gamma) on the diagonal.
    sigma, eta, b0 = F(1, 2), F(1, 16), F(1, 8)
    grid = (F(11, 16), sigma, F(3, 16), F(1, 32), F(7, 16), F(5, 16), F(7, 8))
    for size in (3, 5, 7):
        eigen = grid[:size]
        for seed in range(1, 9):
            for denom in (1000, 3000):
                gamma = F(1, denom)
                v = [denom] + [((seed*i+2*i*i) % 9)-4 for i in range(1, size)]
                scale = sum(a*a for a in v)
                # Columns of O are the coordinates of the Schur vectors in the H basis.
                O = [[(i == j) - F(2*a*b, scale) for j, b in enumerate(v)]
                     for i, a in enumerate(v)]
                ids = range(size)
                H = [[sum(eigen[k]*O[k][i]*O[k][j] for k in ids) for j in ids] for i in ids]
                b = [H[i][i] for i in ids]
                mod2 = [(b[i] + (i % 3-1)*gamma**2)**2 +
                        ((seed*i % 5-2)*gamma)**2 for i in ids]
                dist2 = [mod2[i] - 2*sigma*(b[i]+(i % 3-1)*gamma**2) + sigma**2 for i in ids]
                far = [mod2[i] >= b0**2 and dist2[i] > eta**2 for i in ids]
                order = sorted(ids, key=lambda i: (far[i], mod2[i]), reverse=True)
                var = [sum(H[i][j]**2 for j in ids if j != i) for i in ids]
                lower = [sum(H[i][j]**2 for j in ids if order.index(j) > order.index(i))
                         for i in ids]
                maxcol = max(lower)
                keep = [k for k in ids if abs(eigen[k]-sigma) >= eta/4]
                for L in (8, 24, 48):
                    wt = [mod2[i]**(L//2) if far[i] else 0 for i in ids]
                    V = sum(wt[i]*var[i] for i in ids)
                    assert V == sum((wt[i]+wt[j])*H[i][j]**2 for i in ids for j in range(i))
                    assert V <= 2*sum(wt[i]*lower[i] for i in ids)
                    good = [i for i in ids if far[i] and var[i] <= 4*maxcol]
                    assert 2*sum(wt[i] for i in good) >= sum(wt)
                    out["weighted"] += 1
                    for i in good:
                        t = sum(eigen[k]*O[k][i]**2 for k in keep)
                        hi = sum(eigen[k]**L*O[k][i]**2 for k in keep)
                        paid = sum(eigen[k]**(L-1)*(eigen[k]-sigma)**2*O[k][i]**2 for k in ids)
                        assert abs(b[i]-sigma) >= eta/2 and b[i] >= b0/2
                        assert b[i]-t <= 16*var[i]/eta**2
                        assert mod2[i] <= t*t+100000*gamma**2
                        assert t**L <= hi <= 16*paid/eta**2
                        out["spectral"] += 1
    # Two finite counterchecks for shortcuts that would invalidate this proof.
    a, b = F(3, 8), F(13, 32)
    def g(z):
        return z**7 * (z-sigma)**2
    assert 2*g((a+b)/2) > g(a)+g(b)
    # A zero weight first cannot pay for a nonzero second row from lower entries.
    assert (0+1)*F(1, 16)**2 > 2*(0*F(1, 16)**2 + 1*0)
    out["counterchecks"] += 2


def sampled_aliases(out):
    # Diagnostic quadrature only. No finite computation certifies the uniform estimates.
    Y, u, D = 4096, 1/32, 10.0
    def value(offset, ell, slope):
        q, k = Y + 2*offset, ell*Y*Y//2
        weight = exp(-2*slope*Y*offset/q)
        vals = []
        for r in range(-Y//16, Y//16+1):
            w = r+offset
            if abs(w) >= Y/16:
                continue
            z = min(1.0, 2-32*abs(w)/Y)
            taper = z*z*(3-2*z)
            W = 3*u if w == 0 else (cos(2*pi*u*w)-cos(4*pi*u*w))/(2*u*pi*pi*w*w)
            d = q*q-4*w*w
            envelope = -D*w*w/Y + slope*Y*Y/q*4*w*w/d
            vals.append(W*taper*exp(envelope)*cos(2*pi*k*(2*w/d)))
        return weight*(1-fsum(vals))
    results = []
    for ell in (1, 2, -3, 31):
        for slope in (-0.5, 0, 1/3):
            def integral(n):
                return fsum(value((i+0.5)/n, ell, slope) for i in range(n))/n
            B1, B2 = integral(128), integral(256)
            assert abs(B1-B2) < 2e-4 and B2 > 0.5
            results.append((value(0, ell, slope), B2, abs(B1-B2)))
            out["quadrature"] += 1
    print("smallest unshifted deficit %.6g, smallest averaged deficit %.6g, largest refinement change %.6g" %
          (min(v[0] for v in results), min(v[1] for v in results), max(v[2] for v in results)))


if __name__ == "__main__":
    total = Counter()
    for check in (geometry, polynomial, schur, sampled_aliases):
        check(total)
    source = Path(__file__).with_name("Audit.md")
    for link in re.findall(r"\]\(([^)]+\.md)\)", source.read_text(encoding="utf-8")):
        assert (source.parent / link).is_file(), link
        total["links"] += 1
    print(dict(total))
    print("total", sum(total.values()))
