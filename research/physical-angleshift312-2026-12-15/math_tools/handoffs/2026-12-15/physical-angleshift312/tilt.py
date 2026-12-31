"""Finite algebra checks for Tilt373. Python standard library, no writes."""
from collections import Counter
from fractions import Fraction as Q
from math import exp, expm1, gcd, isclose, prod

count = Counter()


def require(group, condition):
    if not condition:
        raise AssertionError(group)
    count[group] += 1


def add(a, b, scale=1):
    return tuple(x + scale * y for x, y in zip(a, b))


def signed_area(a, b):
    return a[0] * b[1] - a[1] * b[0]


def chart(kappa):
    def convert(a):
        return kappa * (a[0] + a[1]), kappa * (a[1] - a[0])

    def invert(a):
        return (a[0] - a[1]) / (2 * kappa), (a[0] + a[1]) / (2 * kappa)

    f_area = kappa
    g_area = 1 / (2 * kappa)
    for q in (1, 2, 3, 8, 13, 45, 72, 101):
        for t in (Q(2, 11), Q(1), Q(19, 4)):
            for u in range(-12, 13):
                v = Q(u, 96)
                T = q * t
                W, R = (t * (1 + v), -t * v), (Q(0), T)
                U, U0, V = kappa * t, kappa * t * (1 + 2 * v), 2 * kappa * T * (1 + v)
                phi, psi = 1 / (2 * q * (1 + v)) - Q(1, q), q * v / (1 + 2 * v)
                X, B = convert(W), convert(R)
                require('first cut', X == (U, phi * V))
                require('first cut', add(B, X, -q) == (0, V))
                require('first area', f_area * signed_area(W, R) == g_area * U * V)
                W0, R0 = invert((U0, phi * V)), invert((0, V))
                require('second cut', W0 == (t * (1 + 2 * v), 0))
                require('second cut', add(R0, W0, q) == (psi * W0[0], T * (1 + v)))
                require('second area', f_area * signed_area(W0, R0) == g_area * U0 * V)
                require('unequal volume', (U == U0) == (v == 0))
                for mu in (-0.75, 0.0, 0.7):
                    density = Q(2, 17)
                    bG = g_area * density
                    d = bG * V - mu
                    first, second = exp(-float(U * d)), exp(float(U0 * mu - bG * U * V))
                    diff = -first * expm1(float(2 * U * v * mu))
                    require('fixed subtraction', isclose(first - second, diff, rel_tol=2e-12, abs_tol=2e-14))


def phase():
    for q in (11, 107, 2011):
        for a in (Q(1, 2), Q(2, 3), Q(3, 4)):
            T = q
            K = 10 ** 144
            sigma = Q(1, 10 ** int(144 * a))
            require('curvature', K * sigma * sigma <= 1)
            for x0 in (-T, -1, 0, 1, T):
                for y0 in (-1, 1):
                    x, y = sigma * x0, sigma * y0
                    D = (1 + x)**2 + y**2
                    require('curvature', 2 * K * abs(D - 1) <= 6 * T / sigma)
                    for sign in (-1, 1):
                        l = 2 * K - sign * (T**4 / sigma + 1)
                        imaginary = y * (Q(K, q) - l / (2 * q * D))
                        require('far phase', imaginary * y0 * sign >= Q(T**4, 5 * q))
                        j = sign * 10 ** 48
                        numerator = y * (1 + 2 * x) - 2 * y * x
                        D2 = (1 + 2 * x)**2 + 4 * y**2
                        p = Q(K, q) * y + j * q * numerator / D2
                        require('compact phase', p * y0 >= Q(K, 2 * q) * sigma)
            P = 0
            for step in range(1, 21):
                M = 2 ** (step - 1) * K
                require('integer packet', Q(q, 10) >= 1)
                require('packet expansion', T**(P+4) <= T**(P+6))
                require('next center', 2 * M == 2**step * K)
                P += 6
            for J in range(1, 46):
                for eta in (Q(1, 17), Q(1, 9), Q(1, 5)):
                    loss = eta / (8 * J)
                    for j in range(1, J + 1):
                        gain = 2 * j * (a - loss)
                        require('mass margin', gain >= 2 * j * a - eta/4)
                        require('single integer margin', gain - a > (2 * j - 1) * a - eta)

def geometry():
    for N in (3, 5, 8, 12, 28, 61):
        for d in range(1, 14):
            for p in range(-17, 18):
                if not p or gcd(p, d) != 1:
                    continue
                period = d * N // gcd(p, N)
                actual = next(j for j in range(1, d * N + 1) if (j * p) % (d * N) == 0)
                require('closed short displacement', actual == period)
                require('period lower bound', period * abs(p) >= d * N)
                k, l = 211, -3
                require('phase conversion', period * (l - Q(k*p, d*N)) == period*l - p*k//gcd(p, N))
        if N % 2 == 0:
            require('diagonal basis', add((N, 0), (1, 1), -N//2) == (N//2, -N//2))
    for a in range(1, 12):
        for b in range(1, 12):
            for c in range(1, 12):
                scales = (Q(a, b), Q(c, a), Q(3, c))
                contraction = prod(max(1, 1/t) for t in scales)
                charge = prod(max(t, 1/t) for t in scales)
                require('stretch factors', charge == prod(scales) * contraction**2)



def rate():
    for J in range(1, 53):
        for i in range(2 * J):
            q0, t = 18241, Q(1, 7)
            T = q0 * t
            L = (2 ** ((i + 1) // 2)) * T
            u = t / (2 ** (i // 2))
            P = 12 * J + 8 - 6 * i
            kappa = Q(1, 1 + i % 2)
            nxt = 2 ** ((i + 2) // 2) * T
            require('heat rates', L / u == (2 ** i) * q0)
            require('heat rates', nxt == 2 * kappa * L)
            require('heat rates', t / 2 ** ((i + 1) // 2) == kappa * u)
            require('heat rates', P >= 14)
            if i % 2 == 0:
                j = i // 2
                factor = (L / T)**2 * (t / u)**4
                require('linear window factor', factor == 2 ** (6 * j))
                require('dyadic entropy scale', L / T * (t / u)**3 == 2 ** (4 * j))


def negative_controls():
    # Counting repeated overlapping images by addition can fail even for two centers.
    images = [{1, 2, 3, 4}, {1, 2, 3, 4}]
    require('overlap control', len(set.union(*images)) < sum(map(len, images)))
    # A phase at a fixed non-zero seam cannot be used as an unsigned moment.
    pairs = [(0, 1), (1, 1)]
    require('cancellation control', sum((-1)**m * w for m, w in pairs) == 0)
    require('cancellation control', sum(w for _, w in pairs) == 2)


if __name__ == '__main__':
    for transition in (Q(1), Q(1, 2)):
        chart(transition)
    phase()
    geometry()
    rate()
    negative_controls()
    for label in sorted(count):
        print(f'{label:28} {count[label]:8}')
    print(f'PASS {sum(count.values()):,}')
