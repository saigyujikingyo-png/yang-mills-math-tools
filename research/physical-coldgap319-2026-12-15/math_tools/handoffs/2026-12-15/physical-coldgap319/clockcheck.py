"""Run from the project root with python3 -IB Sandbox/Clock422/check.py."""
from cmath import exp as cexp
from fractions import Fraction as Q
from math import ceil, cosh, exp, isclose, log, log1p, pi, sqrt


def modular_checks():
    count = 0
    for p in (2, 3, 5, 7, 11, 17, 23, 37, 53, 83):
        S, x = Q(7 * p, 2), Q(6, 5)
        for b in range(1, p):
            l = pow(b, -1, p)
            s = (1 - b * l) // p
            assert p * s + b * l == 1
            for c in range(p):
                C1 = (x, b * S / p, Q(c, p))
                C2 = (Q(0), S, Q(0))
                col1 = tuple(p * u - b * v for u, v in zip(C1, C2))
                col2 = tuple(l * u + s * v for u, v in zip(C1, C2))
                assert col1 == (p * x, 0, c)
                assert col2 == (l * x, S / p, Q(l * c, p))
                assert col1[0] * col2[1] == S * x
                count += 1
        ltot = [(1 + a ** 2) for a in range(p)]
        num = sum(ltot[j] for k in range(p) for j in range(p)
                  if min(k, p - k) <= min(j, p - j))
        assert num <= sum((2 * min(j, p - j) + 1) * ltot[j] for j in range(p))
        if p % 2:
            assert num == sum((2 * min(j, p - j) + 1) * ltot[j] for j in range(p))
        for r in range(1, p // 8 + 1):
            N = p // (4 * r)
            freq = [Q(N - abs(i), N * N) for i in range(-N + 1, N)]
            assert sum(freq) == 1 and freq[N-1] == Q(1, N) <= Q(8 * r, p)
            for k in range(-r, r + 1):
                val = abs(sum(cexp(2j*pi*b*k/p) for b in range(N))/N)**2
                fourier = sum(float(z)*cexp(2j*pi*k*i/p)
                              for i, z in zip(range(-N + 1, N), freq))
                assert abs(val-fourier) < 2e-13 and val >= 4 / pi**2
                count += 1
    return count


def pressure_checks():
    count = 0
    for h in range(1, 40):
        s = Q(h, 40)
        ratio = 1 / (s*s*(2-s*s))
        for p in [Q(j, 40) for j in range(41)] + [1 / (2 - s*s)]:
            lower = max(p / (s*s), p + (1 - p) / (s*s))
            assert lower >= ratio > 1
            if p == 1 / (2 - s*s):
                assert lower == ratio
            for j in range(1, 8):
                v1 = Q(j, 7)
                vs = min(v1, 1 / lower)
                assert 1 - v1 >= 1 - s*s*(2-s*s)*v1/vs
                count += 1
    for x in [Q(i, 6) for i in range(1, 18)]:
        for K in range(3, 18):
            for p in [3, 7, 11, 19]:
                S, U = p * K, p * x
                assert U * K == S * x
                for a in (0, 1, 3):
                    # B(y) = y^(-a-1) saturates when a = 0.
                    D = S / x**(a+1)
                    q = Q(3, 7)
                    assert U*(q*K+Q(1,K**(a+1))) <= q*S*x + D*(x/K)**2
                    count += 1
    return count


def finite_low_checks():
    count = 0
    for d in range(1, 8):
        for q in (Q(1, 7), Q(1, 13)):
            c1 = Q(1, 4)
            x1 = c1/q
            nu = [Q(j*j, 8) for j in range(d)]
            C = sum(exp(-float(x1*w)) for w in nu)
            for c2 in (Q(2, 7), Q(3, 5), Q(2, 3)):
                x2 = c2/q
                assert [x2*(c1/c2)*w for w in nu] == [x1*w for w in nu]
                for H in (100, 200):
                    for phi in (0.05, 0.35, 0.65, 1):
                        v1 = (H-log(C)+log(phi))/float(q)
                        v2 = (H-log(C))/float(q)
                        assert abs(float(q)*(v2-v1)+log(phi)) < 1e-12
                        count += 1
    # coefficient of t^k in e^t - 2 e^(2t) + e^(3t) for k=0,1,2,3
    assert [Q(1 - 2*2**k + 3**k, den) for k,den in enumerate((1,1,2,6))] == [0,0,1,2]
    return count


GAMMA = pi/12


def log_f(v):
    # Direct expansion even on the small side. Truncation is only for numerics.
    return GAMMA*v + 2*sum(log1p(exp(-(2*j+1)*pi*v))
                           for j in range(ceil(45/(2*pi*v))+1))


def log_sum(terms):
    h = max(terms)
    return h + log(sum(exp(t-h) for t in terms))


def excess(kind, d, u, T, x):
    L = [log_f(max(v, 1/v)) for v in (T*x, T/x, T/x)]
    V = u**4*T*x
    if kind == 1:
        return log_sum(L) - (GAMMA-d)*V
    return log_sum([log_sum([4*t for t in L]) - (4*GAMMA-d/2)*V,
                    sum(L) - (3*GAMMA-d)*V])


def root(left, right, fn):
    fl = fn(left)
    assert fl * fn(right) <= 0
    for _ in range(70):
        mid = (left + right)/2
        if fl * fn(mid) > 0:
            left = mid
        else:
            right = mid
    return (left + right)/2


def model_checks():
    count = 0
    for n in range(5, 150):
        v = n / 100
        assert abs(log_f(v) - log_f(1/v)) < 1e-12
        count += 1
    for r in (1,4):
        a = [1] + [0]*96
        for k in range(1,97,2):
            for _ in range(2*r):
                for j in range(96, k-1, -1):
                    a[j] += a[j-k]
        assert a[1] == 2*r and all(n > 0 for n in a)
        for v in (0.35, 0.6, 1.0, 2.0):
            log_value = r*GAMMA*v+log(sum(n*exp(-pi*j*v) for j,n in enumerate(a)))
            assert isclose(log_value,r*log_f(v),rel_tol=1e-12,abs_tol=1e-12)
            count += 1
    for m in (20, 32, 45):
        d = 1/m
        for kind, r in ((1,1),(2,4)):
            eps = r*GAMMA - (d if kind == 1 else d/2)
            for H in (80, 120, 160):
                def log_X(u):
                    a = log1p(exp(excess(kind,d,u,1,1)-H))
                    b = log1p(exp(excess(kind,d,u,2,1)-H))
                    return H+2*a-b

                def crossing(u, M):
                    L = log_X(u)
                    return log_sum([H,excess(kind,d,u,M*L,1)])-L-log(2)

                u1,u2 = [root(0.999,1.02,lambda u:crossing(u,M)) for M in (m,m+1)]
                assert abs(crossing(u1,m))+abs(crossing(u2,m+1)) < 2e-10
                assert u1 < u2 and abs(u1-1) < 0.1/H
                q = r*GAMMA-eps*u1**4
                a = q if kind == 1 else 3*GAMMA-(3*GAMMA-d)*u1**4
                assert q > 0 and (a == q if kind == 1 else a-q > d/3)
                c = d*1.10
                T = H/c
                left = root(0.5,1,lambda x:excess(kind,d,u1,T,x)-H)
                right = root(1,4,lambda x:excess(kind,d,u1,T,x)-H)
                assert left < 1 < right
                assert abs(right*q/c-1) < 1e-10
                count += 1
            x = 0.25
            for z in (3.3, sqrt(13), 3.9):
                A = r*GAMMA*z/x-eps*x*z
                assert A > 0 and r*GAMMA/z-eps*z < 0
                if kind == 2:
                    assert A > GAMMA*(x/z+z/x+1/(x*z))-(3*GAMMA-d)*x*z
                for S in (8, 16, 32, 64):
                    v = x/(S*z)
                    good = exp(r*log_f(v)-r*GAMMA/v)-exp(r*GAMMA*(v-1/v))
                    assert abs(good-1)<2e-10
                    # Normalized positive central difference from the leading term.
                    a1, a2 = [r*GAMMA*z/y-eps*y*z for y in (x-1/S,x+1/S)]
                    assert exp(S*(a1-A))+exp(S*(a2-A))-2 > 1
                    count += 1
    return count


if __name__ == '__main__':
    for name, fn in (("modular",modular_checks),("pressure",pressure_checks),
                     ("low",finite_low_checks),("models",model_checks)):
        print(name, fn())
