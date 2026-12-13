"""Finite checks for integer identities and errors in ALIAS, UNITS, BINARY."""
from fractions import Fraction as F
from math import cos, gcd, log, pi
from random import Random


def units(q):
    return [a for a in range(q) if gcd(a, q) == 1]


def lines():
    count = alarms = 0
    for p in (3, 5, 7, 11, 17, 23, 29, 31, 37, 41, 43, 53):
        for a in (1, 2, 4):
            q = a*p
            us = units(q)
            assert {pow(i, -1, q) for i in us} == set(us)
            for j in (-10001, -5, -1, 0, 1, 5, 10, 10001):
                for d in us:
                    r = pow(d, -1, q)
                    # The determinant in the exchanged y,time plane has modulus 1.
                    k = (r*d-1)//q
                    assert d*r-k*q == 1
                    assert F((a*j*d*r) % q, q) == F(j % p, p)
                    count += 1
            for h in range(-2*q, 2*q+1):
                avg = sum(cos(2*pi*((d*h) % q)/q) for d in us)/len(us)
                exact = F((p if h % p == 0 else 0)-1, p-1)
                if a == 2:
                    exact *= (-1)**(h % 2)
                if a == 4:
                    exact *= (1, 0, -1, 0)[h % 4]
                assert abs(avg-exact) < 1e-13
                if h and h % p == 0 and abs(exact) > F(1, p-1):
                    alarms += 1
                count += 1
    assert alarms > 0
    return count, alarms


def modular():
    # Nonconstant real examples with the involution on Fourier space imposed.
    import numpy as np
    rng = np.random.default_rng(2913)
    tested = 0
    for p in (3, 5, 11, 19, 31):
        for a in (1, 2, 4):
            q = p*a
            us = units(q)
            b, d = np.indices((q, q))
            inv = np.array([pow(j, -1, q) if j in us else 0 for j in range(q)])
            for _ in range(5):
                orig = rng.random((q, q))
                orig = orig + orig[-b, -d]
                # Make sign changes on either axis preserve the table.
                orig = orig + orig[-b, d]
                wave = orig + orig[(b*inv[d]) % q, inv[d]]
                wave[0, 0] += wave.sum()
                w = np.fft.fft2(wave).real/(q*q)
                assert np.min(w) > 0 and abs(w.sum()-wave[0, 0]) < 1e-8
                assert np.max(abs(wave[:, us]-wave[(b[:, us]*inv[us]) % q,
                                                       inv[us]])) < 1e-10
                c = np.array([np.mean(np.cos(2*pi*(np.asarray(us)*h % q)/q))
                              for h in range(q)])
                for j in range(q):
                    lhs = np.sum(w*c[d]*np.cos(2*pi*(j*b % q)/q))
                    rhs = np.sum(w*c[(j*b+d) % q])
                    assert abs(lhs-rhs) < 1e-8
                    if a == 1:
                        horizontal = np.sum(w[(d == 0) & (b != 0)])
                        oblique = np.sum(w[((d+j*b) % q == 0) & (b != 0)])
                        assert oblique <= horizontal + 2*w.sum()/q
                    tested += 1
    return tested


def binary():
    rng = Random(913)
    count = 0
    for p in (5, 11, 31, 67, 131, 257, 509):
        samples = [(rng.randint(-p*p, p*p), rng.random()) for i in range(45)]
        samples.extend(((p, 1.), (0, 3.)))
        def cost(j):
            return sum(w*(1-cos(2*pi*((n*j) % p)/p)) for n, w in samples)
        vals = [cost(j) for j in range(p)]
        assert abs(sum(vals)/p - sum(w for n, w in samples if n % p)) < 1e-11
        for j, v in enumerate(vals):
            upper = sum(cost(1 << k)**.5 for k in range(j.bit_length()) if j >> k & 1)
            assert v <= upper**2+1e-11
            count += 1
    return count


def exponents():
    for rho in (F(1), F(17, 16), F(3, 2), F(19, 10), F(199999, 100000)):
        theta, eps, eta = ((2-rho)/k for k in (4096, 4, 10))
        assert 1+2*rho+288*theta < 6
        assert rho/2-1+128*theta < -eps and rho-1+2*eta < 1-eta
        assert 11*7*log(2) > 5 and 80-7*log(8) > 5
    return 5


if __name__ == "__main__":
    print("换轴和单位平均、须保留的别名项", *lines())
    print("整张 Fourier 表的单位和", modular())
    print("二进制角度", binary())
    print("严格幂余量", exponents())
