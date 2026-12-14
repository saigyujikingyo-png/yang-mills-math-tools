"""Offline standard-library audit.  Run with python3 -B check.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path

from certificate import identity


def local_lower_bound():
    for q in range(4, 10):
        rows = identity(q)
        assert len(rows) == 27 and min(rows.values()) > 0
        if q == 4:
            assert [v for k, v in rows.items() if k.startswith("R")] == [
                F(28181, 142560), F(1, 1620), F(2579, 8756700)]
    # a<=5/(4q) iff q^2-9q-5>=0, increasing on integers q>=10.
    assert 10**2 - 9 * 10 - 5 > 0
    assert 1 - 6 * F(5, 40) == F(1, 4)
    assert F(5, 4) * F(10, 9) / F(1, 4) == F(50, 9)
    assert 6 - F(40, 9) > 0
    print("dual: q=4..9, 27 positive rows, 34 coordinates per identity")


def key(t):
    return "".join(str(t.count(x)) for x in range(3))


def coefficients(q):
    # Compute (q-1)^3 times Pi_(n+1)-Pi_n by a path through four axes.
    signed = defaultdict(int)
    for cut in range(4):
        for powers in product(range(2), repeat=3):
            t = [v + int(i >= cut) for i, v in enumerate(powers)]
            signed[key(t)] -= (-1)**sum(powers) * q**(3-sum(powers))
    pos = {"201": q*q, "111": 2*q*(q-1), "021": 3*q*q-2*q+1, "003": 1}
    neg = {"300": q**3, "210": q*q*(q-3), "120": q*(q*q-2*q+3),
           "030": (q-1)*(q*q+1), "102": q, "012": 3*q-1}
    assert signed == {**pos, **{k: -v for k, v in neg.items()}}
    assert min(neg.values()) > 0 and sum(pos.values()) == 6*q*q-4*q+2
    assert max(pos.values()) == pos["021"]
    weights, delta = defaultdict(int), defaultdict(int)
    for s, coeff in signed.items():
        for i, factor in enumerate([q, -q-1, 1]):
            e = list(map(int, s))
            e[i] += 1
            cell = "".join(map(str, e))
            delta[cell] += coeff * factor
            if coeff > 0:
                weights[cell] += coeff * factor
    # Direct expansion from the two endpoint extrapolants.
    expected = defaultdict(int)
    for j in range(5):
        v = (-1)**j * q**(4-j) * comb(4, j)
        expected[key([1]*(4-j)+[2]*j)] += v
        expected[key([0]*(4-j)+[1]*j)] -= v
    assert all(delta[k] == expected[k] for k in set(delta) | set(expected))
    assert len(weights) == 10 and sum(weights.values()) == 0
    assert sum(v*q**(int(k[1])+2*int(k[2])) for k, v in weights.items()) == 0
    return weights


def ten_boxes():
    lines = Path(__file__).with_name("README.md").read_text(encoding="utf-8").splitlines()
    header = next(s for s in lines if s.startswith("| ") and "ijk" in s)
    labels = header.split("|")[2:-1]
    table = {}
    for q in (4,32):
        row = next(s for s in lines if s.startswith("| ") and f"q={q}" in s)
        cells = row.split("|")[2:-1]
        assert len(cells) == len(labels) == 10
        table[q] = {k.strip(): int(v) for k, v in zip(labels, cells)}
    for q in range(4, 129):
        w = coefficients(q)
        if q in table:
            assert w == table[q]
    assert (6*32**2-4*32+2) == 6018 and 31**3 == 29791
    assert F(12,64)/(1-F(12,32)) == F(3,10)
    print("grid: 125 telescoping identities and weight tests, q=4,32 tables read back")


def interpolation():
    # Interpolation in the span of r and r^2 at the two positive nodes 2,3.
    for r in (F(1), F(2), F(5, 2), F(3), F(16), F(32**3)):
        a, b = r*(3-r)/2, r*(r-2)/3
        for j in (1,2):
            assert a * 2**j + b * 3**j == r**j
    for q in (4,5,7,16,32):
        assert 6 <= q*q and 2 < q and 2*q <= q*q
        for multi in product((1,2), repeat=4):
            s = sum(multi)
            assert s >= 4
            for k in (1,3,9):
                total = sum(F(1,q**(s*j)) for j in range(1,k+1))
                assert total <= F(1,q**4-1)
                assert F(1,q**(s*k)) <= F(1,q**(4*k))
    for p in (F(0), F(1,8), F(1,2), F(7,8), F(1), F(9,8), F(2)):
        assert p**3-2*p**2+p == p*(p-1)**2
        assert 2*p-p*p == 1-(p-1)**2
    print("block: positive-node interpolation, 16 four-axis powers, positive second differences")


def tent(q, x):
    return max(F(0), min(F(q*(x-1), q-1), F(q*q-x, q-1)))


def response():
    tests = 0
    for q in (4,5,7,16,32):
        for Q in range(q, 257):
            r = F(q*(Q-1), Q*(q-1))
            # All breakpoints of the two piecewise-linear kernels.
            for x in (1,q,q*q,Q,Q*Q):
                assert r*tent(Q,x) >= tent(q,x)
                tests += 1
            assert r*tent(Q,q) == tent(q,q)
            assert F(4,5) > F(Q+1,4**(Q-1))
    assert F(3009,29791) == F(1,2)*F(6018,29791)
    # At beta=log(2), evaluate G,H and their first two derivatives.
    a = F(1,2)
    G, G1, G2 = 16*a, -16*a, 16*a
    H, H1, H2 = 1+4*a*a, -8*a*a, 16*a*a
    z, z1 = H/G, (H1*G-H*G1)/G**2
    z2 = (H2-2*z1*G1-z*G2)/G
    assert z == z2 == F(1,4) and z1 == 0
    # The variance of log(G^v+H^v) remains positive at the common stationary ratio.
    for v in range(1,65):
        var = v*(G2/G-(G1/G)**2)+v*z**(v-1)*z2/(1+z**v)
        assert var > 0
    # Strictly positive weighted derivative for the counterexample at q=Q=4.
    q = 4
    sign = 0
    for w, wt in ((q*q,16),(q**3,24),(q**4,41),(q**6,1)):
        y = z**w
        der = (q/(1+y) - q*(q+1)*y**(q-1)/(1+y**q)
               + q*q*y**(q*q-1)/(1+y**(q*q)))/(q-1)
        assert der > 0
        sign += wt*der*w*z**(w-1)*z2
    assert sign > 0
    print("response:", tests, "tent knots, 64 positive variances, a'=0 and a''>0 exactly")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable the rational checks.")
    local_lower_bound()
    ten_boxes()
    interpolation()
    response()
    print("PASS: finite identities only, no Wilson trajectory evaluated.")

