"""Finite checks only. All identities and inequalities below use rational arithmetic."""
from fractions import Fraction as F
from math import comb
from random import Random
from collections import Counter

rng = Random(431)
count = Counter()
zero = (F(0), F(0))
one = (F(1), F(0))


def add(*z):
    return tuple(sum(c) for c in zip(*z))


def scale(x, z):
    return x*z[0], x*z[1]


def mul(z, w):
    a, b = z
    x, y = w
    return a*x-b*y, a*y+b*x


def norm2(z):
    return z[0]**2 + z[1]**2


def power(z, n):
    if n < 0:
        return power(scale(1/norm2(z), (z[0], -z[1])), -n)
    r = one
    while n:
        if n % 2:
            r = mul(r, z)
        z = mul(z, z)
        n //= 2
    return r


def unit(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def minus(z):
    return scale(-1, z)


def randz():
    return F(rng.randrange(-6, 7), 4), F(rng.randrange(1, 7), 4)


for _ in range(80):
    u = unit(F(rng.randrange(-30, 31), 10))
    radius = F(rng.randrange(1, 25), rng.randrange(1, 25))
    rho = scale(radius, u)
    D2 = norm2(add(one, minus(u)))
    V = max(abs(radius-1), abs(1/radius-1))
    X = add(scale(2, one), minus(rho), minus(power(rho, -1)))
    for j in range(1, 8):
        centre = add(*(scale((-1)**abs(k)*comb(2*j, j+k), power(rho, -k)) for k in range(-j, j+1)))
        assert centre == power(X, j)
        count['S3'] += 1
        # V <= D/(16j) gives (1+1/(16j))^(2j)-1 < 1/4.
        # Otherwise use |X| <= (D+V)^2.
        rhs = D2**j/4+2*(16*j+1)**(2*j)*V**(2*j)
        assert norm2(add(centre, minus(scale(D2**j, one)))) <= rhs**2
        count['S4_error'] += 1
        assert norm2(add(one, minus(power(rho, -1))))**j <= 2**(2*j-1)*(D2**j+V**(2*j))
        count['S4_shift'] += 1

for m in (2, 3, 4, 7):
    for q in (3, 8, 16):
        rho = (randz(), randz(), one, one)
        roots = [power(z, q) for z in rho]
        for j in range(4):
            for n in (5, 6, 11):
                def trace(t, k):
                    return add(*(power(r, q*t-k) for r in rho), scale(-100000, one))

                lhs = add(*(scale((-1)**(v+j-k)*comb(m, v)*comb(j, k), trace(n+2*m+v, k))
                            for v in range(m+1) for k in range(j+1)))
                rhs = add(*(mul(mul(power(z, n+2*m), power(add(one, minus(z)),m)),
                                power(add(power(r, -1), minus(one)), j)) for z,r in zip(roots, rho)))
                assert lhs == rhs
                count['one_power'] += 1

for _ in range(40):
    roots = [randz() for _ in range(rng.randrange(1, 12))]
    b = F(rng.randrange(1, 101), 100)
    z = scale(b, unit(F(rng.randrange(-10, 11), 10)))
    for r in roots:
        # Reverse triangle estimate after squaring off both radicals.
        norm = norm2(r)
        diff = norm2(add(scale(b,one),minus(r)))
        rad = b*b+norm
        assert rad <= diff or (rad-diff)**2 <= 4*b*b*norm
        dist = norm2(add(z, minus(r)))
        assert dist <= rad or (dist-rad)**2 <= 4*b*b*norm
        count['log_interval'] += 1

print(dict(count), 'total',sum(count.values()))
