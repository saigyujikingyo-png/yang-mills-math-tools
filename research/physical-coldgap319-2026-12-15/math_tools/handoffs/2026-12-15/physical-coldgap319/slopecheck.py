"""Finite exact checks for Rescale and Fluctuation. Standard library only."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import re


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def graph(theta, i):
    c, s = (1-theta**2)/(1+theta**2), 2*theta/(1+theta**2)
    return (c, s) if i == 0 else (-s, c)


def check_projection():
    # B(theta) has eigenvalues 1+eps and b. The moving core is graph(theta,0).
    f = (F(0), F(1))
    count = 0
    for j, m, p, e in product(range(-8, 9), range(2, 11), range(2, 10), (-1, 0, 1)):
        theta, b, eps = F(j, 32), F(m, 7), F(e, 10**8)
        v, w = graph(theta, 0), graph(theta, 1)
        assert dot(v, v) == dot(w, w) == 1 and dot(v, w) == 0
        x, y = dot(f, v)**2, dot(f, w)**2
        assert x + y == 1 and x <= 4*theta**2 and y >= F(1, 2)
        g = tuple(fi-dot(f, v)*vi for fi, vi in zip(f, v))
        assert dot(g, g) == y
        qf = (1+eps)*x + b*y
        qg = (1+eps)*dot(v, g)**2 + b*dot(w, g)**2
        assert qg/y-qf == x*(b-1-eps)
        assert y*(qg/y)**p <= b**p
        assert ((1+eps)*x+b*y)**p <= (1+eps)**p*x+b**p*y
        assert abs(((1+eps)*v[0]**2+b*v[1]**2)-1) <= abs(eps)+abs(b-1)*4*theta**2
        count += 1
    return count


def poly_mul(f, g):
    out = [F(0)]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            out[i+j] += x*y
    return out


def check_interpolation():
    # Remainder of y**L modulo the node polynomial is the Hermite interpolant.
    count = 0
    for r, s, t in product((1, 2, 3), (1, 2, 3), (1, 2, 3)):
        for nodes in ((F(1, 4), F(2, 3), F(1)),
                      (F(1, 10**8), F(1, 2), F(1, 2)+F(1, 10**9))):
            m = (r, s, t)
            order = sum(m)
            mod = [F(1)]
            for y, n in zip(nodes, m):
                for _ in range(n):
                    mod = poly_mul(mod, [-y, F(1)])
            a = [F(1)] + [F(0)]*(order-1)
            for L in range(5*order+1):
                if L >= 3*order:
                    for y, n in zip(nodes, m):
                        for j in range(n):
                            # Repeated log-derivatives test the t**j exp(lambda t) terms.
                            assert sum(x*k**j*y**k for k, x in enumerate(a)) == L**j*y**L
                            count += 1
                a = [x-a[-1]*b for x, b in zip([F(0)]+a[:-1], mod)]
    return count


def check_slope():
    count = 0
    # Derivative of exp(-YC) R^(2p) exp(x_w mu).
    for root, tau, xn, w, p in product((2, 5, 11, 27), (1, 2, 3), (F(9, 10), F(1)),
                                       range(-3, 4), range(5)):
        Y = tau*root**2
        a, s, slope = F(1, 9), -F(2, 11), F(1, 7)
        C = a+s*F(w, root)
        derivative = (xn+F(w, root))*slope-C-F(2*p, Y)
        assert root*(derivative+F(2*p, Y)) == root*(xn*slope-a)+w*(slope-s)
        count += 1
    # Gaussian moments test regression and the variance of its projection.
    for tau, b, a, s, power in product((1, 2, 5), (F(1, 9), F(3, 2)), (F(1, 7), F(2, 7)),
                                         (-F(1, 6), -F(2, 3)), range(1, 20)):
        var = tau*b
        def moment(j):
            return F(0) if j%2 else var**(j//2)*F(factorial(j), 2**(j//2)*factorial(j//2))
        assert (s-a)/var * moment(power+1) == (s-a)*power*moment(power-1)
        assert ((s-a)/var)**2*moment(2) == (s-a)**2/var
        count += 1
    return count


def check_newton():
    count = 0
    for x, y in product(range(1, 5), repeat=2):
        roots = [F(1), F(x, 5), F(y, 5), F(0)]
        for c in (F(1), F(3, 2), F(5, 3)):
            coeff = [F(1)]
            for z in roots:
                coeff = poly_mul(coeff, [F(1), -c*z])
            power = [sum((c*z)**j for z in roots) for j in range(len(roots)+1)]
            for j in range(1, len(roots)+1):
                assert -sum(power[i]*coeff[j-i] for i in range(1, j+1)) == j*coeff[j]
                count += 1
    return count


if __name__ == "__main__":
    counts = {f.__name__: f() for f in
              (check_projection, check_interpolation, check_slope, check_newton)}
    base = Path(__file__).resolve().parent
    for file in base.glob("*.md"):
        body = file.read_text()
        for target in re.findall(r"\]\(([^)]*\.md)\)", body):
            assert (base/target).is_file(), target
        for left, right in ((r"\[", r"\]"), (r"\(", r"\)"), (r"\begin{split}", r"\end{split}")):
            assert body.count(left) == body.count(right), (file, left)
    print(counts, "total", sum(counts.values()))
