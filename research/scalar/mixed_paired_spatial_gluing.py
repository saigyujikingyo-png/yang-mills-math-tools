"""Deterministic checks for the rectangular Wilson trace criterion. No sampling."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial, log, log1p

import numpy as np


def purity(r):
    return (1 + r**2) / (1 + r)**2


def fourth(r):
    return (1 + r**4) / (1 + r)**4


def inverse_interval(p, bits=65):
    """Outward dyadic enclosure for the binary odds at a specified collision."""
    assert Q(1, 2) <= p <= 1
    low, high = 0, 2**bits
    while high - low > 1:
        mid = (low + high) // 2
        if purity(Q(mid, 2**bits)) >= p:
            low = mid
        else:
            high = mid
    return Q(low, 2**bits), Q(high, 2**bits)


def expanded_odds(r, axes=3):
    lower, upper = r, r
    for _ in range(axes):
        lower = inverse_interval(fourth(lower))[0]
        upper = inverse_interval(fourth(upper))[1]
    return lower, upper


def certify_thresholds():
    lower, upper = Q(117521923334, 10**13), Q(117521923336, 10**13)
    assert expanded_odds(lower)[1]**2 < lower
    assert expanded_odds(upper)[0]**2 > upper
    raw_min, raw_max = fourth(upper), fourth(lower)
    print(f"odds threshold in [{float(lower):.13f}, {float(upper):.13f}]")
    print(f"purity at right/left odds = {float(purity(upper)):.14f}, "
          f"{float(purity(lower)):.14f}")
    print(f"one-step raw moment at right/left odds = {float(raw_min):.14f}, "
          f"{float(raw_max):.14f}")
    seed = Q(1, 100)
    h0, h1 = expanded_odds(seed)
    c = Q(901, 100)
    assert h1 <= c * seed and c*c*seed < 1
    print(f"H(0.01) = {float(h0):.12f}; certified c <= {float(c)}; "
          f"mass times seed length >= {-log(float(c*c*seed)):.9f}")
    seed_small = Q(1, 6000)
    kp_entropy = Q(5184, 2**24)
    assert 1 - kp_entropy >= purity(seed_small)
    print(f"SU(2) beta=0.001, seed n=6: S <= {float(kp_entropy):.10f}; "
          f"asymptotic lattice gap >= {-log(float(c*c*seed_small))/6:.9f}")


def logq(x):
    return log(x.numerator) - log(x.denominator)


@lru_cache(None)
def ising(n, length, q, twisted_time=False):
    """Exact Ising partition, weight q for aligned bonds, two periodic axes."""
    rows, width = max(n, length), min(n, length)
    swap_axes = n < length
    signs = np.array(list(product((1, -1), repeat=width)), dtype=np.int8)
    neighbors = np.roll(signs, -1, axis=1)
    if twisted_time and swap_axes:
        neighbors[:, -1] *= -1
    within = np.sum(signs == neighbors, axis=1)
    between = np.sum(signs[:, None, :] == signs[None, :, :], axis=2)
    weights = np.array([q**j for j in range(2*width+1)], dtype=object)
    transfer = weights[between + within[None, :]]
    power = np.linalg.matrix_power(transfer, rows)
    if twisted_time and not swap_axes:
        return sum(power[j, len(signs)-1-j] for j in range(len(signs)))
    return np.trace(power)


@lru_cache(None)
def z4(n, length, q=2, neutral=False):
    """All six Wilson faces of the Z2 torus n x length x 1 x 1."""
    volume = n * length
    spins = ising(n, length, q)
    gauge = 1 + Q(q - 1, q + 1)**volume
    if neutral:
        spins = Q(spins + ising(n, length, q, True), 2)
        gauge = Q(1)
    return Q(q*(q+1), 8)**volume * gauge * spins**2


def direct_twists(n=2, length=2, q=2):
    """Enumerate every original link; return the eight genuine temporal twists."""
    volume = n * length
    size = 2**(4*volume)
    states = np.arange(size, dtype=np.uint64)
    masks = [(states >> j & 1).astype(np.int8) for j in range(4*volume)]
    def step(v, mu):
        t, x = divmod(v, length)
        return (((t + 1) % n)*length + x if mu == 0 else
                t*length + (x+1) % length if mu == 1 else v)
    faces = []
    for v in range(volume):
        t, x = divmod(v, length)
        for mu in range(4):
            for nu in range(mu+1, 4):
                odd = (masks[4*v+mu] ^ masks[4*step(v,mu)+nu] ^
                       masks[4*step(v,nu)+mu] ^ masks[4*v+nu])
                sheet = (mu == 0 and t == n-1 and
                         (nu != 1 or x == length-1))
                faces.append((odd, 2**(nu-1) if sheet else 0))
    out = []
    for twist in range(8):
        positive = sum(1 - (odd ^ int(bool(twist & sheet))) for odd,sheet in faces)
        counts = np.bincount(positive)
        out.append(Q(sum(int(count)*q**j for j,count in enumerate(counts)), size))
    return out


def check_rectangles():
    exact = direct_twists()
    assert exact[0] == z4(2,2)
    assert sum(exact)/8 == z4(2,2,neutral=True)
    assert z4(3,4) == z4(4,3)
    assert z4(3,4,neutral=True) != z4(4,3,neutral=True)
    print("4D Z2: all 65,536 link states and eight central twists verified")
    n = 3
    anchor = z4(n,2*n)**2 / z4(2*n,2*n)
    for length in (6,7,8,10,12):
        new = z4(n,length)**2 / z4(2*n,length)
        # Rational verification even when length/n is not integral.
        assert new**n <= anchor**(length-n)
        print(f"Z2 n={n}, M={length:2d}: S={logq(new):.8f}, "
              f"convex upper={(length/n-1)*logq(anchor):.8f}")
    m = 4
    length = m*n
    norm = z4(n,2*n)
    moment_a = z4(n,length)/norm**(m//2)
    moment_b = z4(2*n,length)/norm**m
    assert z4(n,length)**2/z4(2*n,length) == moment_a**2/moment_b
    assert moment_a <= 1 and moment_b <= 1
    s0 = logq(anchor)
    d0 = logq(z4(2*n,2*n)**2/z4(4*n,2*n))
    crossed = -logq(moment_a)
    assert abs(logq(new) - (2*s0 + d0 - 2*crossed)) < 1e-10
    print(f"Z2 fourfold check: signed={logq(new):.9f}, "
          f"raw unsigned={2*s0+d0:.9f}, subtracted={2*crossed:.9f}")


def product_example():
    """Different axis species: all spatial terms linear in temporal length."""
    from math import prod
    def pressure(sides, v):
        return sum(prod(sides)//side * log1p(v**side) for side in sides)
    def entropy(n, sides, v):
        return 2*pressure((n,*sides),v)-pressure((2*n,*sides),v)
    n = 4
    m = (3,4,5)
    v = 0.55
    seed = entropy(n, (2*n,)*3,v)
    larger = entropy(n, tuple(n*k for k in m),v)
    expected = prod(m)/8
    assert abs(larger/seed-expected) < 1e-10
    print(f"axis-product S_big/S_seed = {larger/seed:.7f} "
          f"(physical volume ratio {expected:.7f})")


def degree_36_counts():
    """Enumerate t-x incidence matrices at equality of the double-cut count."""
    pure, mixed, hybrid = 0, 0, 0
    for anchors in product(range(-1, 6), repeat=6):
        columns = []
        for x in range(6):
            column = sorted(1 if anchor == -1 else 2*int(anchor == x)
                            for anchor in anchors)
            if column != [1]*6 and column != [0]*5+[2]:
                break
            columns.append(column)
        if len(columns) == 6:
            if all(anchor == -1 for anchor in anchors):
                pure += 1
            elif all(anchor >= 0 for anchor in anchors):
                mixed += 1
            else:
                hybrid += 1
    assert (pure,mixed,hybrid) == (1,factorial(6),0)
    face_sheets = 3 * 6**2
    assert Q(2*face_sheets,6**3) == 1
    print(f"degree 36: {pure} pure, {mixed} cube matchings, {hybrid} "
          f"mixed/pure hybrids; {face_sheets} flat t-x sheets in the 6^4 torus")


if __name__ == "__main__":
    certify_thresholds()
    check_rectangles()
    product_example()
    degree_36_counts()
