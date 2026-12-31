"""Independent rational checks for the estimates used in Rebound516."""
from collections import Counter
from fractions import Fraction as F
from math import ceil, isqrt


def column_det(a, b):
    return a[0]*b[1] - a[1]*b[0]


def scaled_columns(a, b, d):
    # Multiply the t+y row by 1+d and the y-t row by 1-d.
    def transform(t, y):
        u, v = (t+y)*(1+d), (y-t)*(1-d)
        return (u-v)/2, (u+v)/2
    return transform(*a), transform(*b)


def run(m, lam, T=None):
    assert F(1, 2**m) <= lam < F(2, 2**m)
    out = Counter()
    if T is None:
        R, r, tau, scale = m**4, m**8, m**4, m*m
    else:
        R, r = m*T*T, m*T**3
        tau, scale = (isqrt(m-1)+1)*T, m*T
        assert (tau*r)**2 <= 4*m**3*T**8
        assert T <= (m-1).bit_length()
        out["changed_parameters"] += 1
    d = F(1, R)
    target = scale / (R*R*lam)
    n = isqrt(target.numerator // target.denominator)
    X = F(R * (n + int(n*n < target)))
    y = X*(1-d*d)
    q = y/d
    M = lam*X*y
    assert X % R == 0 and q.denominator == 1
    assert (X-R)**2 * lam < scale <= X*X * lam
    assert F(99, 100)*scale < M < F(101, 100)*scale
    if T is None:
        assert M/R < F(1, 1000)
    else:
        assert M/R < F(101, 100*T)
        assert M/(tau*tau) < F(101, 100*T)
    out["parameters"] += 1
    a, b = scaled_columns((1, 0), (0, X), d)
    assert a == (1, d)
    assert X*d == int(X*d)
    assert (b[0] - X*d*a[0], b[1] - X*d*a[1]) == (0, y)
    assert column_det(a, b) == y
    for tangent in (2*X, 2*X*(1+d)):
        s0 = tangent / ceil(2*tangent)
        assert F(1, 4) <= s0 <= F(1, 2)
        assert (tangent / s0).denominator == 1
    W, Y = (F(1, r), d), (0, y)
    F1 = (q*W[0]-Y[0], q*W[1]-Y[1])
    assert F1 == (y*R/r, 0)
    assert W[0] / F1[0] == 1/q
    assert column_det(F1, W) == column_det(W, Y)
    out["lattice_changes"] += 2
    base = [F(i, 8) for i in (3, 4, 5, 8, 14, 16, 18, 24, 32)]
    menu = ({F(1, 8), d, d*3/2, 2*d} |
            {min(alpha, 1) for alpha in base} |
            {alpha/r for alpha in base})
    assert min(menu) >= F(1, 8*r) and max(menu) <= 1
    def check_box(shape, wanted):
        u, k, h, j = sorted(shape)
        K, H, J = k/u, h/u, j/u
        assert u in menu and 1 <= K <= tau*r
        assert X/(10*r) <= H <= J <= 10*r*X
        assert lam*H*J/K == wanted
        assert F(101, 100) + (K*K-1)/ (1000*(tau*r)**2) < F(102, 100)
        out["boxes"] += 1
    for t, x, yy, z in [(F(1), X, y, F(1)), (F(1, r), X/r, y, F(1)),
                        (F(1, r), X/r, y/r, F(1, r))]:
        for alpha in base:
            check_box((alpha*t, x, yy, z), M/alpha)
            check_box((t, x, yy, alpha*z), M/alpha)
    for beta in (F(1), F(3, 2), F(2)):
        check_box((beta*d, X/r, y*R/r, F(1)), M*R*R/(beta*r*r))
    # No compactness constant is tested numerically. These are the worst
    # polynomial factors in the three extensions, with coefficient one.
    assert lam * tau*r * (1 + 10*r*X + 400*r*r) < F(1, m)
    assert F(102, 100) / F(7, 4) < F(60, 100)
    assert F(102, 100) / F(3, 8) < F(29, 10)
    assert F(60, 100) + F(1, 8) < F(75, 100)
    assert F(102, 100) / 2 < F(55, 100)
    out["exponents"] += 5
    for s, b, c in [(X, y, F(1)), (y, X/r, F(1, r))]:
        assert s/r > tau and c in menu
        K, H = tau/c, b/c
        assert 1 <= K <= tau*r and H > 1
        bound = s * b * c / c**4 * (F(102, 100)*lam/(K*K) + 4*lam/(H*H))
        assert bound == F(102, 100)*M/(tau*tau) + 4*lam*s/(b*c)
        assert bound < 2*M/(tau*tau)
        rho = (s-tau)/(s/r-tau)
        assert 1 <= rho/r <= 1 + 4*r*tau/X
        # The two bounds for the target are affine in ell and P. Their
        # extrema, including the largest loss, occur at rectangle vertices.
        for P in (F(0), bound):
            for ell in (-10*M, -M/8):
                low = P/(r*r) - rho*(P-ell)/r
                high = P/(r*r) - (P-ell)/(r*rho)
                assert -11*M <= low <= high <= -M/(32*r*r)
                assert ell - low <= 4*M/(tau*tau)
                out["shrink_vertices"] += 1
            # Even in the limit rho=r the left endpoint can move past
            # -10 M. Keeping the old cutoff at the target would lose roots.
            if P:
                assert P/(r*r) - rho*(P+10*M)/r < -10*M
                out["cutoff_controls"] += 1
    assert F(1, 4) + F(303, 100) + F(3, 12) < 4
    assert F(2, 100)*400/4 == 2
    # log(3/2) >= (3/2 - 1)/(3/2) = 1/3 and log(2) <= 1.
    assert F(99, 100)*M + F(ceil(M), 3) - 1 > F(102, 100)*M + M/4
    out["iteration"] += 1
    return out


if __name__ == "__main__":
    results = Counter()
    for m in (512, 513, 552, 617, 895, 1024, 1501, 2048):
        for num in (100, 101, 125, 155, 199):
            results.update(run(m, F(num, 100 * 2**m)))
    print(dict(results))
    adjusted = Counter()
    for m in (512, 719, 1053, 2048):
        for T in (3, 4, 6, 7, (m-1).bit_length()):
            for num in (100, 199):
                adjusted.update(run(m, F(num, 100 * 2**m), T))
    print(dict(adjusted))
