"""Checks for shear_wall_screening.md. Run with python3 -B -m scalar.shear_wall_screening."""
from fractions import Fraction as F
from math import factorial
import json


def exact_geometry():
    # A rational frame change, followed by exact extremal and degenerate checks.
    assert F(1, 4) + F(3, 4) == 1
    assert -F(1, 4) + F(3, 4) == F(1, 2)
    assert 2 * 3 * (1 - F(1, 2)) == 3
    # The antipodal bound is (3/2-t)^2-(2-2t)=(t-1/2)^2.
    assert [F(9, 4) - 2, -3 + 2, 1] == [F(1, 4), -1, 1]
    assert (2-2*F(1, 2)) == (F(3, 2)-F(1, 2))**2
    # For L = a 2x2 lower-left block, both characteristic polynomials
    # are X^2 - (2-||L||^2) X + 1-||L||^2+det(L)^2.
    from itertools import product
    count = 0
    for a, b, c, d in product(range(-3, 4), repeat=4):
        tr = a*a+b*b+c*c+d*d
        det = (a*d-b*c)**2
        for i, j, k in ((a*a+c*c, b*b+d*d, a*b+c*d),
                        (a*a+b*b, c*c+d*d, a*c+b*d)):
            assert i+j == tr and (1-i)*(1-j)-k*k == 1-tr+det
        count += 1
    # A lower bound for exp(88) from a finite series proves the example.
    beta = 200
    exp88 = sum(F(88**i, factorial(i)) for i in range(180))
    assert (6*24**3)**2 * beta**15 * 10**24 < exp88**2
    return dict(block_checks=count, optimal_action_loss=3,
                antipodal_score="3/2", beta_200_scaled_upper="<1e-12")


def sample_geometry():
    # Mathematical claims do not depend on the floating point sample.
    import numpy as np
    rng = np.random.default_rng(64731)
    for j in range(512):
        x, y, h = rng.normal(size=(3, 4, 4))
        for a in (x, y, h):
            a /= np.linalg.norm(a, axis=1)[:, None]
        h *= 4
        if j % 4 == 0:
            y[1] = x[1]
        if j % 4 == 1:
            y[2] = -x[2]
        if j % 4 == 2:
            x[:] = x[0]
            y = -x
            h[:] = 0
        m, d = (x+y)/2, (x-y)/2
        def perp(i):
            return np.linalg.svd(np.stack([x[i], y[i]]), full_matrices=True)[2][2:].T
        u, v = perp(1), perp(2)
        left, _, right = np.linalg.svd(u.T @ v)
        w1 = np.linalg.norm(d[1]) * (u @ left[:, 0])
        w2 = np.linalg.norm(d[2]) * (v @ right[0])
        assert w1 @ w2 >= d[1] @ d[2]-1e-12
        def score(a):
            return (a[1:]*a[:-1]).sum() + (h[1:3]*a[1:3]).sum()
        scores = []
        for sign in (-1, 1):
            r = np.sqrt(3)*sign/2
            delta = np.stack([d[0], d[1]/2+r*w1, -d[2]/2+r*w2, -d[3]])
            for z in (m+delta, m-delta):
                assert abs(np.linalg.norm(z, axis=1)-1).max() < 1e-12
            scores.append(score(m+delta)+score(m-delta))
        loss = score(x)+score(y)-sum(scores)/2
        assert loss <= 3 + 1e-12
        if j % 4 == 2:
            assert abs(loss-3) < 1e-12
    return {"two_path_samples": j+1, "seed": 64731}


def caps():
    xi = F(1, 1000)
    radius = 2 + 6*xi
    assert 1-(radius/4)**2 > F(86, 100)**2
    tail = (4-radius)*(F(11, 100)**2-F(2, 100)**2)/2
    assert tail > F(1, 100)
    neighbor = 2*F(3, 4)**2-1-3*xi
    g = 3-6*xi+neighbor-1
    assert g > F(21, 10)
    max_principle = F(10, 21)*(F(3, 4)+F(4, 3))
    assert max_principle < 1
    assert F(1, 4)+F(2, 7)<1
    # A concrete asymptotic check. V_c <= a^(-4), log(1/a) <= 3 beta.
    # At beta=10^11, one may take b=110 and epsilon_b <= 1/8.
    beta, b, m = 10**11, 110, 400_000_000
    s0 = xi*xi/2
    assert 4*F(22, 7)**2*beta*F(3, 4)**(b-1) < F(1, 4)
    assert 8*(b-1)*24*50**3 < (beta//100)**2//2
    assert m*s0/8 > 3*6
    # For this beta, (8 b p_beta)^M <= exp(-19 beta).
    # v_{sqrt(s0/384)} >= (1/30000)^3/24.
    assert F(1, 30000)**2 <= s0/384
    assert 8*b*(24*30000**3)**4 < 2**300
    assert m*(s0*beta/8-300) > 19*beta
    return dict(chord_tail_exponent=str(tail), restricted_dot=str(g),
                comparison_factor=str(max_principle), example_beta=beta,
                sample_window=b, example_windows=m)


def slab():
    # Wall w is iid with rare probability p. Conditional on the wall,
    # symmetric signs propagate with correlation r only between two rare
    # sites. f=1_{w=rare} sign. Event E={both rare} saturates the cross bound
    # when r -> 1. The weighted rare-site example tests concentration.
    p, r = F(1, 101), F(9999, 10000)
    states = [(w, x) for w in range(2) for x in [-1, 1]]
    mu = [(p if w else 1-p)/2 for w, x in states]
    K = [[mu[j]*(1+r*w*t*x*y) for j, (t, y) in enumerate(states)] for w, x in states]
    E = [[K[i][j]*states[i][0]*states[j][0] for j in range(4)] for i in range(4)]
    assert all(sum(row) == 1 for row in K)
    assert all(mu[i]*K[i][j] == mu[j]*K[j][i] for i in range(4) for j in range(4))
    def trace_power(mat, n):
        t = mat
        for _ in range(1, n):
            t = [[sum(t[i][k]*mat[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
        return sum(t[i][i] for i in range(4))
    for n in range(2, 26, 2):
        assert trace_power(E, n) == p**n*(1+r**n)
        assert trace_power(K, n) == 1+(p*r)**n
        assert trace_power(E, n)/trace_power(K, n) <= (2*p)**n
    f = [w*x for w, x in states]
    norm = sum(m*v*v for m, v in zip(mu, f))
    cross = sum(mu[i]*E[i][j]*f[i]*f[j] for i in range(4) for j in range(4))
    assert norm == p and cross/norm == p*r
    assert sum(mu[i]*sum(E[i]) for i in range(4)) == p*p
    assert cross/norm > p*p
    return dict(ordinary_probability=str(p*p), norm_E=str(p),
                relative_cross=str(cross/norm), trace_checks=12)


def refresh():
    count = 0
    for j in range(1, 24):
        p = F(1, j+1)
        for k in range(1, 2*j+3):
            v = 1-(1-p)**k
            u = 1-(1-2*p+p*p)**k
            assert 2*v-u == v*v and v <= min(1, p*k)
            if k > j:
                assert v > F(63, 100)
            count += 1
    return dict(product_examples=count)


def kinetic():
    cases = 0
    for d in (1, 2, 3, 8, 16, 32, 64):
        for s in (1, 2, 3, 7, 12, 51, 110, 330):
            for i in range(101):
                x = F(i, 100)
                y = x**(2*d)
                assert 1-y*y >= F(4*d, s)*y*(1-x**s) + (1-y)**3/3
                cases += 1
    return dict(remainder_cases=cases)


def main():
    print(json.dumps(dict(geometry=exact_geometry(), samples=sample_geometry(),
                          caps=caps(), slab=slab(), refresh=refresh(), kinetic=kinetic()),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
