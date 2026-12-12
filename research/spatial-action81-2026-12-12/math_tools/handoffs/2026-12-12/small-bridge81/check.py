"""Deterministic small-matrix and exact arithmetic checks for W1--W22."""
from fractions import Fraction as F
from math import asin, asinh, atan, cos, exp, hypot, log, pi, sin, sinh, sqrt
from pathlib import Path
import re


I = (1, 0, 0, 1)


def mul(a, b):
    return tuple(a[2*i]*b[j]+a[2*i+1]*b[2+j] for i in range(2) for j in range(2))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def tr(a):
    return a[0]+a[3]


def det(a):
    return a[0]*a[3]-a[1]*a[2]


def inv(a):
    d = det(a)
    return (a[3]/d, -a[1]/d, -a[2]/d, a[0]/d)


def sq(a):
    return sum(x*x for x in a)


def close(x, y, tol=2e-9):
    assert abs(x-y) <= tol*(1+abs(x)+abs(y)), (x, y)


def diag(x, y, angle):
    c, s = cos(angle), sin(angle)
    return (x*c*c+y*s*s, (x-y)*s*c, (x-y)*s*c, x*s*s+y*c*c)


def varying_trial(n, delta):
    # A rotating signed H with both positive and zero eigenvalues of H^2.
    # The full polar dilation is unnecessary here since H itself is symmetric.
    k = n-1
    path = []
    logdet = frozen = 0
    for j in range(1, n):
        t = j/n
        rho = delta+1/j+1/(n-j)
        a = sin(7*t)
        b = 0 if (n//4 <= j <= n//2) else cos(3*t)
        angle = 1.4*sin(4*t)

        def spectral(fun):
            return diag(fun(a), fun(b), angle)

        def freq(x):
            return 2*asinh(hypot(x, rho)/2)

        H = spectral(lambda x: x)
        Q = spectral(lambda x: x*x)
        D = spectral(freq)
        R = spectral(lambda x: exp(-freq(x)))
        A = spectral(lambda x: 1/sqrt(2*sinh(freq(x))))
        theta = spectral(lambda x: atan(x/delta))
        W = mul(A, A)
        close(sq(sub(mul(W, sub(I, mul(R, R))), R)), 0)
        path.append((H, Q, A, R, D, theta, W, rho, a, b, angle))
        # Exact Schur recursion for log det J (in floating point).
        block = sub(Q, (-2, 0, 0, -2))
        if j > 1:
            block = sub(block, inv(pivot))
        pivot = block
        assert pivot[0] > 0 and det(pivot) > 0
        logdet += log(det(pivot))
        frozen += 2*(asinh(abs(a)/2)+asinh(abs(b)/2))

    assert logdet >= frozen-1e-8
    logjac = log(det(path[0][2]))
    reduced = log(det(path[-1][2]))
    expected2 = tr(path[0][6])+tr(path[-1][6])
    theta_sum = variation = 0
    changed = False
    for j, (H, Q, A, R, D, theta, W, rho, a, b, angle) in enumerate(path):
        expected2 += tr(mul(Q, W))
        if j+1 == k:
            break
        HH, QQ, AA, RR, DD, tt, WW, rho2, aa, bb, ang = path[j+1]
        logjac += log(det(AA))+0.5*log(det(sub(I, mul(R, R))))
        reduced -= tr(D)/2
        # W8, including noncommuting consecutive covariance matrices.
        coupling = mul(mul(AA, R), A)
        step = tr(W)+tr(WW)-2*tr(coupling)
        expected2 += step
        diff = sub(AA, A)
        variation += sq(diff)
        stationary = 2*tr(mul(W, sub(I, R)))
        linear = 2*tr(mul(diff, mul(A, sub(I, R))))
        close(step, sq(diff)+stationary+linear)
        close(stationary+tr(mul(Q, W))+rho**2*tr(W), 2)
        changed |= sq(sub(mul(H, HH), mul(HH, H))) > 1e-10
        # W11, varying H at a fixed rho.
        def fixed(x):
            return 1/sqrt(2*sinh(2*asinh(hypot(x, rho)/2)))

        moved = diag(fixed(aa), fixed(bb), ang)
        cost = tr(mul(sub(HH, H), sub(tt, theta)))
        assert -1e-12 <= cost <= sq(sub(HH, H))/delta+1e-12
        assert sq(sub(moved, A)) <= 10*cost/delta**2+1e-10
        assert sq(sub(AA, moved)) <= 10*(rho-rho2)**2/min(rho, rho2)**3+1e-10
        theta_sum += cost
    assert changed
    close(logjac, reduced)
    assert expected2/2-k-logjac >= logdet/2-1e-8
    assert expected2/2-k <= 10*(1+variation)
    u = [sub(y[0], x[0]) for x, y in zip(path, path[1:])]
    parts = tr(mul(u[-1], path[-1][5]))-tr(mul(u[0], path[0][5]))
    parts += sum(tr(mul(sub(u[j-1], u[j]), path[j][5])) for j in range(1, k-1))
    close(parts, theta_sum)
    assert theta_sum >= 0


def powers():
    for i in range(25):
        s = F(i, 24)
        p = (1+s)/(2+s)
        assert F(1, 2) <= p <= F(2, 3)
        assert 2-p*(3+s)/(1+s) == p
        assert min(p, 1-p/2, 2-2*p, 2-p) == p
        assert (2+s)*p == 1+s
        q = s/2
        assert min(1-q, 2-3*q, 2-2*q, 1, F(2, 3)) >= q
    for n in (16, 31, 129, 2048):
        for delta in (n**(-2/3), n**(-.5), 1):
            varying_trial(n, delta)
    print("W3--W15 powers, noncommuting Markov identity and Schur comparison OK")


def multipliers():
    # W16 exact trigonometric moments at m=4, and exact lower constants.
    assert 1/(1-F(11, 20)**2/2) < F(19, 16)
    values = (F(0), F(1, 2), F(1), F(1, 2))
    assert sum(values)/4 == F(1, 2)
    assert sum(x*x for x in values)/4 == F(3, 8)
    for m in (3, 4, 7, 16, 39, 100, 400):
        P = I
        f = values if m == 4 else [(1-cos(2*pi*j/m))/2 for j in range(m)]
        q = [(x/m)**2 for x in f]
        for x in q:
            P = mul((1+x, 1, x, 1), P)
        assert P[1] >= m and tr(P) >= F(19, 8)
        close(det(P), 1)
        # The real transverse adjoint eigenvalue for the SU(2) angle.
        for x in f:
            angle = 2*asin(x/(2*m))
            close((cos(angle)-1)**2+sin(angle)**2, (x/m)**2)
        for r in (3, 6, 10):
            u, v = 0, 1
            for x in q*r:
                u, v = (1+x)*u+v, x*u+v
            if m == 4:
                direct = I
                for _ in range(r):
                    direct = mul(P, direct)
                assert direct[1] == u
            frozen = r*sum(2*asinh(sqrt(x)/2) for x in q)
            assert log(u)-frozen >= r/20
    print("W16 exact rational constants, scalar transfer and SU(2) mode OK")


def twist_and_volume():
    # W19, common A_3 cycle: w x_i = x_i - a_i for three SU(4) centres.
    for label in (1, 2, 3):
        a = [F(label, 4)]*3+[-F(3*label, 4)]
        x = [sum(a[:j+1]) for j in range(4)]
        x = [val-sum(x)/4 for val in x]
        assert sum(x) == 0 and [x[j]-x[j-1] for j in range(4)] == a
    # W21--W22. H and its spectral arctangent agree across the twist,
    # but need not commute with the rotation realizing the twist.
    for n in (2, 7, 12, 31, 64):
        h = 1/n
        delta = h**(2/3)
        def pair(j):
            t = j*h
            u = sin(2*pi*t)
            v = 0.22+cos(2*pi*t)
            angle = 1.25*t
            return (diag(u, v, angle), diag(atan(u/delta), atan(v/delta), angle))

        def step(j):
            return sub(pair(j+1)[0], pair(j)[0])
        z = [tr(mul(step(j), sub(pair(j+1)[1], pair(j)[1]))) for j in range(n)]
        parts = sum(tr(mul(sub(step(j-1), step(j)), pair(j)[1])) for j in range(n))
        close(sum(z), parts)
        assert min(z) >= -1e-11 and sum(z[1:-1]) <= sum(z)+1e-11
    for a in (F(0), F(1, 9), F(1, 6)):
        exponents = (1-3*a, F(2, 3)-4*a, F(1, 3)-2*a)
        assert min(exponents) >= 0
        assert (min(exponents) == 0) == (a == F(1, 6))
    print("W17--W22 common rotation, twisted summation and volume powers OK")


def documents():
    base = Path(__file__).resolve().parent
    tags = []
    for path in sorted(base.glob("*.md")):
        content = path.read_text()
        for left, right in [(r"\(", r"\)"), (r"\[", r"\]"), (r"\begin{", r"\end{")]:
            assert content.count(left) == content.count(right), (path, left, right)
        for uri in re.findall(r"\]\(([^()\s]+)\)", content):
            if not uri.startswith(("http://", "https://", "#")):
                assert (base/uri.split("#", 1)[0]).is_file(), (path, uri)
        tags.extend(re.findall(r"\\tag\{([^}]+)\}", content))
    assert sorted(tags) == sorted("W"+str(i) for i in range(1, 23))
    print("W1--W22 document links, delimiters and equation tags OK")


if __name__ == "__main__":
    powers()
    multipliers()
    twist_and_volume()
    documents()
