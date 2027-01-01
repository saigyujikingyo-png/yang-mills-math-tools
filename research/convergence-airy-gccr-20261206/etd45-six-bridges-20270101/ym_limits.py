"""ETD45-LIM. Exact 2x2 checks only. No Wilson data or spectral certification."""
from fractions import Fraction as F


def matrix(a, b, c, d):
    return tuple(map(F, (a, b, c, d)))


I = matrix(1, 0, 0, 1)
Z = matrix(0, 0, 0, 0)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def mul(a, b):
    return tuple(sum(a[2*i+k] * b[2*k+j] for k in range(2))
                 for i in range(2) for j in range(2))


def scale(s, a):
    return tuple(s*x for x in a)


def det(a):
    return a[0]*a[3]-a[1]*a[2]


def inv(a):
    return scale(1/det(a), matrix(a[3], -a[1], -a[2], a[0]))


def psd(a):
    return a[1] == a[2] and min(a[0], a[3], det(a)) >= 0


def bounded(a, b):
    return psd(add(b, a)) and psd(sub(b, a))


def powers(a, n):
    p = [I]
    for _ in range(n):
        p.append(mul(a, p[-1]))
    return p


def l1():
    # D has low projection p. B has the slow projection E.
    p = matrix(1, 0, 0, 0)
    e = scale(F(1, 25), matrix(9, 12, 12, 16))
    b = add(scale(F(1, 4), I), scale(F(1, 2), e))
    d = add(scale(F(1, 4), I), scale(F(1, 2), sub(I, p)))
    # Use a lower cut 1/4 and upper cut 3/4. EF with F=p.
    assert mul(e, e) == e and mul(b, e) == scale(F(3, 4), e)
    assert mul(d, p) == scale(F(1, 4), p)
    assert mul(sub(b, d), sub(b, d)) == scale(F(9, 100), I)
    assert mul(p, mul(e, p)) == scale(F(9, 25), p)
    assert (F(3, 10)/F(1, 2))**2 == F(9, 25)
    # Rare slow atom: at fixed j roots tend to 1-1/j, then to 1 as j grows.
    for j in (3, 7, 30):
        for r in (1, 2, 8, 100):
            a = (1-F(1, j))*F(1, 2)**r + F(1, j)*(1-F(1, j))**r
            assert 0 <= a-F(1, 2)**r <= F(1, j)


def l23():
    tests = 0
    for n in (1, 2, 3, 8, 17, 48, 64):
        for sign in (-1, 1):
            # H=I. Noncommuting hatted Gram. K carries one slow direction.
            kappa = eta = F(1, 64)
            h = matrix(1, sign*kappa, sign*kappa, 1)
            k = matrix(F(1, 4*n), 0, 0, F(1, 2))
            kh = add(k, matrix(F(1, 128*n), 0, 0, -F(1, 128)))
            assert bounded(sub(h, I), scale(kappa, I))
            assert bounded(sub(kh, k), scale(eta, add(k, scale(F(1, n), I))))
            assert psd(kh) and psd(sub(h, kh))
            x = sub(I, k)
            y = mul(inv(h), sub(h, kh))
            assert mul(x, y) != mul(y, x)
            a, b = powers(x, n), powers(y, n)
            e = sub(h, I)
            # Discrete Duhamel and Abel summation, in coordinates.
            err = sub(mul(h, b[n]), a[n])
            raw = mul(e, a[n])
            early = Z
            m = n//2
            for j in range(n):
                left = mul(mul(h, b[n-1-j]), inv(h))
                s = mul(mul(left, e), sub(a[j], a[j+1]))
                if j < m:
                    early = add(early, s)
                raw = add(raw, sub(s, mul(mul(left, sub(kh, k)), a[j])))
            assert raw == err
            if m:
                trans = [mul(mul(h, b[n-1-j]), inv(h)) for j in range(m)]
                abel = sub(mul(trans[0], e), mul(mul(trans[m-1], e), a[m]))
                for j in range(1, m):
                    abel = add(abel, mul(mul(sub(trans[j], trans[j-1]), e), a[j]))
                assert abel == early
            # sqrt((1+kappa)/(1-kappa)) <= 65/63
            budget = kappa + F(65, 63)*(4*kappa + 2*eta)
            assert bounded(err, scale(budget, I))
            assert (1-F(1, n))**n <= F(1, 2)
            tests += 1
    # Raw cross test fails on a stationary/fast pair at large n.
    n = 100000
    assert (kappa/2)**2 > F(1, n)*(F(1, 2)+F(1, n))
    return tests


def l4():
    t = matrix(F(3, 4), F(1, 4), F(1, 4), F(3, 4))
    # Positive trial h=(1,2), K=Dirichlet(h)+signed row defect.
    form = matrix(F(1, 2), -F(1, 4), -F(1, 4), F(1, 8))
    defect = matrix(-F(1, 4), 0, 0, F(1, 8))
    assert psd(form) and add(form, defect) == sub(I, t)
    assert not psd(defect) and not psd(scale(-1, defect))


def l5():
    d = matrix(F(1, 2), F(1, 4), F(1, 4), F(1, 2))
    assert psd(d) and psd(sub(I, d))
    assert mul(d, d)[0]-d[0]**2 == F(1, 16)
    assert d[0]+d[1] == F(3, 4)

if __name__ == "__main__":
    l1()
    count = l23()
    l4()
    l5()
    print("ETD45-LIM: separated projectors, rare tails, %d pencil pairs,"
          " signed trial and omitted return checks passed" % count)
