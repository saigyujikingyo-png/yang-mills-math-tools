"""Finite checks for AUDIT.md and STABILITY.md. No writes, network, samples or sampling of gauge paths."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod, log, log1p, exp
from random import Random
import json
from scipy.special import ive


def point(path):
    return tuple(path.count(i) for i in range(4))


def step(v, i):
    return tuple(x+(d == i) for d, x in enumerate(v))


def path_edges(path, weight, counter):
    v = (0, 0, 0, 0)
    for i in path:
        counter[v, i] += weight
        v = step(v, i)


def surface(old, new, faces):
    """Keep the signs of boundary edges. Each adjacent swap adds one oriented square."""
    work = list(old)
    for i, a in enumerate(new):
        j = work.index(a, i)
        while j > i:
            b = work[j-1]
            v = point(work[:j-1])
            faces[v, min(a, b), max(a, b)] += 1 if b < a else -1
            work[j-1], work[j] = a, b
            j -= 1
    assert tuple(work) == new


def verify(old, new, faces):
    diff = Counter()
    path_edges(old, 1, diff)
    path_edges(new, -1, diff)
    for (v, i, j), sign in faces.items():
        assert abs(sign) == 1
        diff[v, i] -= sign
        diff[step(v, i), j] -= sign
        diff[step(v, j), i] += sign
        diff[v, j] += sign
    assert not any(diff.values())


def geometry():
    rows = []
    for q in range(2, 11):
        space = times = interior = cross = 0
        mx = [0, 0]
        for v in product(range(q+1), repeat=3):
            p = tuple(i for i in range(3) for _ in range(v[i]))
            inside = all(0 < x < q for x in v)
            if not inside:
                # Permute a whole block to obtain a boundary path, then move the time step.
                b = p
                if 0 not in v:
                    a = v.index(q)
                    b = (a,)*q + tuple(i for i in p if i != a)
                faces = Counter()
                surface(p+(3,), b+(3,), faces)
                surface(b+(3,), (3,)+b, faces)
                surface((3,)+b, (3,)+p, faces)
                verify(p+(3,), (3,)+p, faces)
                for base, i, j in faces:
                    if j == 3:
                        assert any(base[k] in (0, q) for k in range(3) if k != i)
                assert len(faces) <= 4*q*q+3*q
                mx[1] = max(mx[1], len(faces))
                times += 1
            for i in range(3):
                if v[i] == q:
                    continue
                old = p+(i,)
                new = tuple(sorted(old))
                faces = Counter()
                surface(old, new, faces)
                verify(old, new, faces)
                assert len(faces) <= 2*q
                mx[0] = max(mx[0], len(faces))
                space += 1
                other = all(0 < x+(j == i) < q for j, x in enumerate(v))
                interior += int(inside and other)
                cross += int(inside != other)
        assert (space, times, interior, cross) == (3*q*(q+1)**2, (q+1)**3-(q-1)**3,
                                                 3*(q-2)*(q-1)**2, 6*(q-1)**2)
        rows.append(dict(q=q, spatial=space, boundary_time=times, internal=interior, crossing=cross,
                         largest_fills=mx))
    return rows


def powers():
    assert -Q(1, 40)+Q(3, 1000)+Q(1, 100) == -Q(3, 250)
    assert Q(7, 18)+Q(3, 5) == Q(89, 90) and Q(10, 18) < Q(3, 5)
    assert Q(7, 17)+Q(10, 17) == 1
    assert Q(6, 10) == Q(3, 5) and Q(4, 10)+Q(3, 5) == 1
    assert Q(3, 108) == Q(1, 36)
    for j in range(1001):
        s = Q(j, 2000)
        assert s <= ((1-s)**-2-1)/2 <= s+6*s*s <= 4*s
    return {"scalar_grid":1001, "linear_boundary_exponent":"-3/250",
            "upstream_growth_limit_for_power_test":"1/17", "new_little_o_power":"1/10",
            "total_weight_coefficient_strict":"1/108"}


def bessel():
    """Floating diagnostics only. Avoid underflow by restricting n and the small argument."""
    cnt = 0
    for beta, j in product([.25, .75, 1., 2.299188, 2.510363, 4., 16., 64., 256.], range(49)):
        def f(x):
            return log(ive(j+1, x))-log(ive(1, x))
        def deriv(x):
            return j+x*(ive(j+2, x)/ive(j+1, x)-ive(2, x)/ive(1, x))
        A = deriv(beta)
        assert deriv(beta/2)+1e-10 >= A >= deriv(beta*2)-1e-10
        assert f(2*beta)-f(beta) >= 3*A/8-1e-10
        for delta in [1/128, 1/16, 1/8, 1/4, 1/2]:
            r = exp(f((1-delta)*beta)-f(beta))
            for i in range(9):
                s = delta*i/8
                minuslog = f(beta)-f((1-s)*beta)
                assert s*A-1e-10 <= minuslog <= (s+6*s*s)*A+1e-10
                error = abs(1-s/delta*(1-r)-exp(-minuslog))
                assert error <= min(2*s*delta*(6*A+8*A*A), 8*s*A)+1e-10
                cnt += 1
    return cnt


def mixtures():
    """Rational positive label laws with R(lambda)=lambda^j. The normalized rows need weights."""
    rng = Random(120329)
    trials = 80
    patterns = bad = 0
    d = Q(1, 4)
    for _ in range(trials):
        soft = [Q(rng.randrange(1, 8), 32) for _ in range(5)]
        s = [Q(3, 4), Q(3, 8)]+soft
        labels = [[0]*7]+[[rng.randrange(4) for _ in s] for _ in range(3)]
        weights = [Q(1, 4)]*4
        fweights = [Q(x, 10) for x in (1, 1, 3, 5)]
        # spectral values for the two fixed faces times independent chord factors
        target = [prod((1-t)**j if t>d else 1-t/d+t/d*(1-d)**j
                       for t, j in zip(s, l)) for l in labels]
        count = mass = num = den = wrong = Q(0)
        for b in product([0, 1], repeat=len(soft)):
            p = prod((t/d if bit else 1-t/d) for t, bit in zip(soft, b))
            coeff = [1-s[0], 1-s[1]]+[1-d*bit for bit in b]
            v = [prod(t**j for t, j in zip(coeff, l)) for l in labels]
            n = sum(w*x for w, x in zip(fweights, v))
            z = sum(w*x for w, x in zip(weights, v))
            mass += p
            count += p*(2+sum(b))
            num += p*n
            den += p*z
            wrong += p*n/z
            patterns += 1
        assert mass == 1 and count <= sum(s)/d
        assert den == sum(w*x for w, x in zip(weights, target))
        assert num == sum(w*x for w, x in zip(fweights, target))
        bad += wrong != num/den
    assert bad > 0
    return {"laws":trials, "patterns":patterns, "unweighted_normalization_failed":bad}


def hidden():
    out = []
    for n in (100, 10000, 1000000, 100000000, 10000000000):
        b = log(n)
        # Bounds on the whole-layer ratio from the positive power series and |(log z)'| <= 1.
        v = n*log1p(-1/n)
        radius = b*b/(4*(n+2))+b/n
        low, high = exp(v-radius), exp(v+radius)
        if n >= 10000:
            assert .36 < low < exp(-1) < high < .38
        out.append({"N":n, "one_face_gap_at_most":str(Q(1,n)),
                    "all_faces_float_diagnostic":[round(low, 11),round(high, 11)]})
    return out


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(dict(geometry=geometry(), exponents=powers(), bessel_checks=bessel(),
                          mixture_checks=mixtures(), hidden_label=hidden()), indent=2))
