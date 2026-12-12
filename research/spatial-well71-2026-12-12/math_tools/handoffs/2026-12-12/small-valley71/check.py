"""Arithmetic and independent finite checks for the scalar low-mode proof."""
from fractions import Fraction as F
from math import (exp, expm1, asinh, sinh, cosh, sin, cos, sqrt, factorial,
                  pi, log)
from random import Random


def close(a, b, tol=3e-12):
    assert abs(a-b) <= tol*(1+abs(a)+abs(b)), (a, b)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def norm2(v):
    return dot(v, v)


def cross(x, y):
    return tuple(x[(i+1) % 3]*y[(i+2) % 3]-x[(i+2) % 3]*y[(i+1) % 3]
                 for i in range(3))


def qprod(p, q):
    a, x = p
    b, y = q
    return a*b-dot(x, y), tuple(a*v+b*u+w for u, v, w in zip(x, y, cross(x, y)))


def qexp(x):
    n = sqrt(norm2(x))
    t = sin(n)/n if n else 1.
    return cos(n), tuple(t*a for a in x)


def su2():
    rng = Random(491)
    for _ in range(180):
        X, Y = [tuple(rng.randrange(-5, 6) for _ in range(3)) for _ in range(2)]
        a, b, c = norm2(X), norm2(Y), norm2(cross(X, Y))
        assert a*b-dot(X, Y)**2 == c
        # [x,y]=2 x cross y, so the squared ad Hilbert-Schmidt norm is 8|x|^2.
        E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        assert sum(4*norm2(cross(X, e)) for e in E) == 8*a
        Q = 2*c
        L = F(16, 24)*(norm2(cross(X, cross(X, Y)))+norm2(cross(Y, cross(X, Y))))
        assert L == F(a+b, 3)*Q
        for k in (.13, .04, .007):
            p, q = [qexp(tuple(k*u for u in z)) for z in (X, Y)]
            # Compute half the squared commutator norm without loss near one.
            a1, u = qprod(p, q)
            a2, v = qprod(q, p)
            val = ((a1-a2)**2+sum((i-j)**2 for i, j in zip(u, v)))/2
            sinc = lambda u: sin(u)/u if u else 1
            target = Q*k**4*(sinc(k*sqrt(a))*sinc(k*sqrt(b)))**2
            close(val, target)
            assert (1-(a+b)*k*k/3)*Q*k**4-1e-13 <= val <= Q*k**4+1e-13
            # The absolute bound below also covers collinear and vanishing pairs.
            rem = abs(val-Q*k**4+float(L)*k**6)
            assert rem <= Q*(a+b)**2*k**8+1e-12
    assert 3*(9/2)**(1/3) < 27/4
    close((9*3/8)*8**(1/3), 27/4)


def gaussian():
    # Direct integral against the claimed positive eigenfunction in dimension one.
    for tau, lam in [(.3, .1), (.8, 1.1), (1.6, 2.), (3., 7.)]:
        th = 2*asinh(sqrt(tau*lam)/2)
        close(cosh(th), 1+tau*lam/2)
        close((cosh(th)+sinh(th))**(-.5), exp(-th/2))
        for x in (-.6, .05, .32):
            width = sqrt(tau)
            step = .006*width
            out = 0.
            for j in range(-2400, 2401):
                y = j*step
                out += exp(-lam*(x*x+y*y)/4-(x-y)**2/(2*tau)-sinh(th)*y*y/(2*tau))
            out *= step/sqrt(2*pi*tau)
            close(out, exp(-th/2-sinh(th)*x*x/(2*tau)))

    for b in (.1, 1., 2.7):
        last = 2*b
        for z in (.0003, .1, .75, 4., 10.):
            v = asinh(b*z)
            d = lambda t: -expm1(-4*asinh(b*t))
            phi = 1+(expm1(-3*v)/3+expm1(-5*v)/5)/(2*b*z)
            n = 10000
            direct = (d(z)+sum((2 if j % 2 == 0 else 4)*d(z*j/n)
                               for j in range(1, n)))/(3*n)
            close(phi, direct, 5e-10)
            assert d(z)/2 <= phi+1e-12
            assert phi/z <= last+1e-10
            last = phi/z

    rng = Random(227)
    for _ in range(500):
        xi = [rng.random() for _ in range(3)]
        assert 3*exp(-sum(xi)/2) <= sum(exp(-.75*(sum(xi)-a)) for a in xi)+1e-12
        x = [rng.random() for _ in range(3)]
        w = [v/sum(x) for v in x]
        u = [rng.random()**2 for _ in range(3)]
        u = [v/sum(u) for v in u]
        f = lambda z: -expm1(-4*asinh(sqrt(z)))
        assert f(dot(w, u))+1e-14 >= sum(p*f(t) for p, t in zip(w, u))
        assert asinh(sqrt(sum(x))) <= sum(asinh(sqrt(t)) for t in x)
    assert 1/(4*(1-exp(-2))) < 1/3
    assert sqrt(7/8)-1/sqrt(3) > 1/3


def ims():
    # Signed kernels and signed vectors for both localization identities.
    rng = Random(83)
    for _ in range(16):
        n = 7
        M = [[rng.uniform(-1, 1) for _ in range(n)] for _ in range(n)]
        K = [[(M[i][j]+M[j][i])/2 for j in range(n)] for i in range(n)]
        f = [rng.uniform(-1, 1) for _ in range(n)]
        t = [rng.uniform(-.8, .8) for _ in range(n)]
        apply = lambda x: [z-dot(row, x) for z, row in zip(x, K)]
        form = lambda x: dot(x, apply(x))
        u, v, w = [[h(z) for z in t] for h in (cos, sin, exp)]
        times = lambda x, y: [a*b for a, b in zip(x, y)]
        def diff(h):
            return sum(K[i][j]*f[i]*f[j]*(h[i]-h[j])**2/2
                       for i in range(n) for j in range(n))
        close(form(times(f, u))+form(times(f, v))-form(f), diff(u)+diff(v))
        close(form(times(f, w))-dot(times(times(f, w), w), apply(f)), diff(w))
        for i in range(n):
            for j in range(n):
                assert (u[i]-u[j])**2+(v[i]-v[j])**2 <= (t[i]-t[j])**2+1e-14
                close((w[i]-w[j])**2/(2*w[i]*w[j]), cosh(t[i]-t[j])-1)


# Exact noncommutative polynomials to weighted degree four.
def degree(word):
    return len(word)+2*word.count('L')


def add(*terms):
    out = {}
    for obj in terms:
        for k, v in obj.items():
            out[k] = out.get(k, 0)+v
    return {k: v for k, v in out.items() if v}


def prod(x, y):
    return add(*[{s+t: a*b} for s, a in x.items() for t, b in y.items() if degree(s+t) <= 4])


def mul(x, a, b=1):
    return {s: v*F(a, b) for s, v in x.items()}


def comm(x, y):
    return add(prod(x, y), mul(prod(y, x), -1))


def power(x, n):
    z = {'': 1}
    for _ in range(n):
        z = prod(z, x)
    return z


def series(x):
    return add(*(mul(power(x, n), 1, factorial(n)) for n in range(5)))


def taylor():
    T, U, L = {'T': 1}, {'U': 1}, {'L': 1}
    H = add(T, U)
    M = series(mul(add(L, mul(U, -1)), 1, 2))
    A = prod(M, prod(series(mul(T, -1)), M))
    R = add(L, mul(comm(T, comm(T, U)), -1, 12), mul(comm(U, comm(U, T)), 1, 24))
    model = add(series(mul(H, -1)), R, mul(add(prod(H, R), prod(R, H)), -1, 2))
    assert A == model
    assert prod(A, {k: (-1)**degree(k)*v for k, v in A.items()}) == {'': 1}
    assert add(R, mul(comm(H, comm(T, U)), 1, 12)) == add(L, mul(comm(U, comm(U, T)), -1, 24))

    # For Q=x^4, [U,[U,T]] x^m = -16 x^(m+6).
    for n in range(12):
        def apply(word, n):
            c = F(1)
            for op in reversed(word):
                if op == 'T':
                    c *= F(-n*(n-1), 2)
                    n -= 2
                else:
                    assert op == 'U'
                    n += 4
            return c, n
        out = [(v*apply(k, n)[0], apply(k, n)[1]) for k, v in comm(U, comm(U, T)).items()]
        assert sum(a for a, _ in out) == -16
        assert all(j == n+6 for _, j in out)

    # For a purely harmonic potential, (4) gives the independent coefficient.
    for k in (.01, .025, .04):
        for omega in (.5, 1., 1.5):
            exact = asinh(k*omega/2)/k
            pred = omega/2-k*k*omega**3/48
            assert abs(exact-pred) < k**4*omega**5/400+1e-15


def run():
    if not __debug__:
        raise RuntimeError('Enable assertions for cold replay.')
    su2()
    print('Wilson SU(2) commutator, sixth-order term and spectral units passed')
    gaussian()
    print('one-dimensional oscillators, angular averaging and counting constants passed')
    ims()
    print('signed kernel IMS and exponential-weight identities passed')
    taylor()
    print('exact noncommutative coefficients through order four and compression sign passed')
    print('small-valley71 checks passed')


if __name__ == '__main__':
    run()
