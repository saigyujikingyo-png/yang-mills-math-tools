"""Exact tests of the parity identities and finite joint-modulus controls."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm, prod


def require(condition):
    if not condition:
        raise AssertionError("parity certificate failed")


SUBSETS = tuple(range(1, 8))
AXES = (1, 2, 4)
GRID = tuple(map(Q, (1, Q(3, 2), 2, Q(5, 2))))


def rates(x, D):
    return {S: (D if S == 7 else Q(1))
            * prod(1 / u if S & i else u for u, i in zip(x, AXES))
            for S in SUBSETS}


def minima(R):
    return {I: min(r for S, r in R.items() if I & S == I) for I in SUBSETS}


def replace(x, i, v):
    return tuple(v if j == i else u for u, j in zip(x, AXES))


def polynomial(R, t, terms):
    """Formal sum in exp(-W), with the common factor L^6/8 removed."""
    coeff = {}
    for I, sign in terms:
        for S, r in R.items():
            if I & S == I:
                coeff[t*r] = coeff.get(t*r, 0) + sign * (8 >> S.bit_count())
    return {e: c for e, c in coeff.items() if c}


def verify_parity():
    count = 0
    for D in (Q(1), Q(4), Q(9)):
        for x in product(GRID, repeat=3):
            R = rates(x, D)
            d = minima(R)
            if max(x)**2 <= D:
                for i in AXES:
                    require(d[7 ^ i] == R[7 ^ i])
                    require(d[i] == min(R[i | j] for j in AXES if j != i))
            if len(set(x)) == 1:
                a = x[0]
                require(a * min(d.values()) == min(a*a, 1, D / a**2))
            for i, u in zip(AXES, x):
                for v in GRID:
                    if v >= u:
                        continue
                    r = v/u
                    small = rates(replace(x, i, v), D)
                    b = minima(small)
                    for I in SUBSETS:
                        require(r*d[I] <= b[I] <= d[I]/r)
                        if I & i:
                            continue
                        J = I | i
                        terms = ((I, 1), (J, -1))
                        # Exact signed identity (49) at all formal W.
                        P = polynomial(R, v/2, terms)
                        require(P == polynomial(small, u/2, terms))
                        require(min(r*d[I], b[J]) == min(r*d[J], b[I]))
                        if d[I] != d[J]:
                            low = min((I, J), key=d.get)
                            require(b[low] == r*d[low])
                        if min(b[I], b[J]) > r * min(d[I], d[J]):
                            require(d[I] == d[J])
                            require(not P or min(P) >= u * min(b[I], b[J])/2)
                        count += 1
    return count


def verify_example():
    for a in (Q(1, 2), Q(1), Q(3, 2), Q(2), Q(5, 2)):
        R = rates((a, a, a), Q(4))
        d = minima(R)
        require(a * min(d.values()) == min(a*a, 1, 4/a**2))
        p = polynomial(R, Q(1), ((2, 1),))
        q = polynomial(R, Q(1), ((3, 1),))
        if 1 <= a < 2:
            require(p[min(p)] == (4 if a == 1 else 2)*q[min(q)])
        if 1 < a < 2:
            h = polynomial(R, Q(1), ((2, 1), (3, -2), (7, 1)))
            require(not h or min(h) > 1/a)
    x, y, z = Q(5, 4), Q(3, 2), Q(7, 4)
    d = minima(rates((x, y, z), Q(4)))
    require(d[2] == x/(y*z) < d[3] == z/(x*y))
    return x, y, z, d[2], d[3]


def verify_joint():
    # For each q | L, the Fourier polynomial has equal coefficients
    # in all q residue classes, so it vanishes at each nontrivial qth root.
    L = lcm(*range(2, 11))
    tests = 0
    x = (Q(3, 2), Q(7, 5), Q(9, 8))
    t = Q(5, 13)
    R = rates(x, Q(4))
    for q in range(2, 11):
        counts = [0] * q
        for m in range(1-L, L):
            counts[m % q] += L-abs(m)
        require(counts == [L**2 // q] * q)
        small = rates(replace(x, 1, q*t), Q(4))
        for S in SUBSETS:
            if not S & 1:
                require(t*R[S] == x[0]/q*small[S])
        for h in range(1, q):
            if gcd(h, q) != 1:
                continue
            inv = pow(h, -1, q)
            for b, c in product(range(q), repeat=2):
                # Both the angle substitution and the dual residue
                # substitution are permutations by a unit.
                B, C = inv*b % q, inv*c % q
                require((B*h % q, C*h % q) == (b, c))
                for S in SUBSETS:
                    p = all(not S & i or not f
                            for i, f in zip(AXES, (h, b, c)))
                    qdual = all(not S & i or not f
                                for i, f in zip(AXES, (inv, B, C)))
                    require(p == qdual)
                    if p:
                        require(t*R[S] == x[0]/q*small[S])
                    tests += 1
    return L, tests


def verify_lifts():
    # Inverting odd Fourier modes leaves the translation by q/2 invariant.
    # Check the identity after clearing the common q denominator.
    tests = 0
    for q in (4, 8, 16, 32):
        for m in range(q):
            full = q if m == 0 else 0
            even = q//2 if m % (q//2) == 0 else 0
            require(2*(full-even) == q*((m == 0)-(m == q//2)))
        for r, s in product(range(1, q//2, 2), repeat=2):
            lifts = {(r+i, s+j) for i, j in product((0, q//2), repeat=2)}
            require(len(lifts) == 4 and all(u % 2 and v % 2 for u, v in lifts))
            require(4*Q(4, q**2) == Q(4, (q//2)**2))
            tests += 1
    return tests


def verify_corners():
    # Log_a f at A, B and a one-edge corner.  The implication only
    # uses order; include every possible lower-energy tie pattern.
    corners = 0
    for A in range(-6, -3):
        for B in range(max(-4, A), min(0, A+2)+1):
            for C in range(max(-2, B), min(0, B+2)+1):
                T, short = (A, B) if B > A else (B, C)
                require(short > T and T <= -4)
                corners += 1
    patterns = 0
    for bits in range(1, 128):
        active = {i for i in SUBSETS if bits & (1 << (i-1))}
        if not all(not (i ^ j) or (i ^ j) in active
                   for i in active for j in (1, 2)):
            continue
        require(3 in active or 7 in active)
        patterns += 1
    return corners, patterns


if __name__ == "__main__":
    print("Exact (49)-(51) comparisons:", verify_parity())
    print("Counterexample (x, y, z, d_2, d_12):",
          *(str(x) for x in verify_example()))
    print("Joint moduli 2..10 (L, comparisons):", verify_joint())
    print("Dyadic odd-odd lift groups:", verify_lifts())
    print("Two-corner slope samples and closed tie patterns:", verify_corners())
