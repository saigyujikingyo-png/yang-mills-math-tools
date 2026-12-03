"""Finite checks for seed4-sources.md. No simulation or external packages."""
from fractions import Fraction as F
from itertools import product
from math import acosh, cos, cosh, exp, fsum, gcd, isclose, log, log1p, pi, sin, sinh, sqrt
from random import Random


def spectra():
    rng = Random(402196)
    for _ in range(360):
        N = rng.choice((24, 40, 72, 120))
        m = rng.randrange(1, N // 4 + 1)
        a = 1 / N
        s = 2 * m * a
        t = 2 * rng.randrange(1, N // 6)
        k = 2 * rng.randrange(N // 4, N // 2)
        E = [rng.random() * 9 for _ in range(12)]
        th = [2 * pi * rng.randrange(N) / N for _ in E]
        b = [30 * (rng.random() - .5) for _ in E]

        def Z(n):
            return fsum(exp(-a * n * x) for x in E)

        def law(n):
            z = Z(n)
            return [exp(-a * n * x) / z for x in E]

        def X(n):
            return Z(n) * Z(2 * N - n) / Z(N)**2

        def D(n):
            return 1 - Z((n + N) // 2)**2 / (Z(n) * Z(N))

        w, wk = law(N), law(k)
        assert 1 - 1e-12 <= X(k) <= X(t) + 1e-12
        assert -1e-12 <= D(k) <= D(t) + 1e-12
        tv = fsum(abs(p-q) for p, q in zip(w, wk)) / 2
        assert tv**2 <= D(k) + 1e-12
        assert isclose(fsum(p*p/q for p, q in zip(w, wk)), X(k), abs_tol=1e-12)
        mean = fsum(p*x for p, x in zip(w, E))
        var = fsum(p*(x-mean)**2 for p, x in zip(w, E))
        assert var * (a * (N-t))**2 <= acosh(sqrt(X(t)))**2 + 1e-12

        def R(j):
            return fsum(p*cos(j*x) for p, x in zip(w, th))

        def current(j):
            return fsum(p*h*sin(j*x) for p, h, x in zip(w, b, th))

        delta = 1 - R(2*m)
        delta_k = fsum(p*(1-cos(2*m*x)) for p, x in zip(wk, th))
        assert delta**2 <= 2 * X(k) * delta_k + 1e-12
        charge = fsum(p*h*h for p, h in zip(w, b))
        total = 2*a*fsum(current(j) for j in range(1, 2*m, 2))
        error = fsum(R(j-1)-R(j+1)-2*a*current(j) for j in range(1, 2*m, 2))
        assert isclose(delta, total+error, abs_tol=1e-12)
        assert total**2 <= s*s * charge * delta / 2 + 1e-11
        assert delta <= s*s * charge / 2 + 2*max(0., error) + 1e-12


def shapes():
    for Q in range(3, 103):
        # Express vectors in units (sqrt(Q-1),1), then change the basis.
        v, w = (1, 1), (0, Q)
        z = tuple(x-y for x, y in zip(w, v))
        def dot(a, b):
            return (Q-1)*a[0]*b[0] + a[1]*b[1]
        assert dot(v, z) == 0
        assert dot(v, v) == Q and dot(z, z) == Q*(Q-1)
        assert v[0]*z[1]-v[1]*z[0] == Q
        assert F(Q, Q**2 + 1).denominator > 1
        for m in (9, 27, 81):
            N = Q*m
            k = 2 * round(m*sqrt(Q-1)/2)
            l = round(m*sqrt(Q))
            b = round(m*sqrt(Q*(Q-1)))
            if not (k < l and b < N):
                continue
            r, h = F(k, l), F(b, N)
            # Arbitrary log partition values, including an extensive term.
            fk, fl, fb, ft = (F(23*k*N+7, 3), F(23*l*N+5, 3),
                              F(23*l*b+1, 3), F(23*k*N-9, 3))
            Ht = (fk-r*fl)/(1-r)
            Hx = (fb-h*fl)/(1-h)
            rot = (r/h)*fb-ft
            assert fk-ft == (1-r)*Ht-(r/h)*(1-h)*Hx+rot


def spectator():
    # Direct trace of one line of spins closed by the spatial permutation.
    for N in range(3, 9):
        for shift in range(1, N):
            q = N // gcd(shift, N)
            y = F(4, 5)**N
            z = F(0)
            for x in product((-1, 1), repeat=N):
                w = F(1)
                for j in range(N):
                    w *= (1+y*x[j]*x[(j+shift) % N])/2
                z += w
            assert z == (1 + y**q)**(N//q)
    P, s = 8, 2
    Q = P // s
    for D in (9, 81, 729, 6561, 59049):
        a = 1/D
        N, t = P*D, 2*D
        h = N*a**3/2
        logX = N**3 * log1p((sinh((N-t)*a**3/2)/cosh(h))**2)
        logR = N**3 * (log1p(exp(-2*Q*h))/Q-log1p(exp(-2*h)))
        assert 0 <= logX <= P**5*a/4 + 1e-12
        assert logR + 48*N**4*a**6 < 0
        print(D, format(logX, '.9g'), format(logR/N**3, '.9g'))


if __name__ == '__main__':
    assert __debug__
    spectra()
    shapes()
    spectator()
