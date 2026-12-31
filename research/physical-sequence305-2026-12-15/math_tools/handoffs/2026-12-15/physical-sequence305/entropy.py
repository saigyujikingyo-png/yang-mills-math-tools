"""Independent integer checks for Capacity C7 and the two endpoint notes.

Run with python3 -IB entropy.py. No data files required.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb


def multiply(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[i+j] += a*b
    return out


def div_laplacian(coeff):
    """Exact division by 8-X over Z[X]."""
    result = [0] * (len(coeff)-1)
    head = 0
    for j in range(len(coeff)-1, 0, -1):
        head = 8*head - coeff[j]
        result[j-1] = head
    assert 8*head == coeff[0]
    assert multiply([8, -1], result) == coeff
    return result


def polynomials(m):
    # C_m(X) = 8^m T_m(X/8), formed without rational intermediates.
    before, now = [1], [0, 1]
    for _ in range(1, m):
        after = [0] + [2*c for c in now]
        for j, c in enumerate(before):
            after[j] -= 64*c
        before, now = now, after
    now[0] -= 8**m
    q = div_laplacian([-c for c in now])
    denominator = (m*m*8**(m-1))**3
    remainder = multiply(q, multiply(q, q))
    complement = [-a for a in remainder]
    complement[0] += denominator
    inverse = div_laplacian(complement)
    return remainder, inverse, denominator


def moments(coords, degree):
    # Interlace one-dimensional walks. None means the factor e^(2t).
    m = [1] + [0]*degree
    for dest in coords:
        if dest is None:
            axis = [2**j for j in range(degree+1)]
        else:
            axis = [comb(j, (j+dest)//2) if j >= dest and (j+dest)%2 == 0
                    else 0 for j in range(degree+1)]
        m = [sum(comb(j, k)*m[k]*axis[j-k] for k in range(j+1))
             for j in range(degree+1)]
    return m


def check_rows():
    r, g, den = polynomials(24)
    for dim, j, lo, hi in [(4, 1, 688705, 688748), (3, 1, 1233683, 1234920),
                           (3, 2, 277083, 278319)]:
        def value(poly, lag, offset):
            coord = [lag, offset, 0, 0 if dim == 4 else None]
            return Q(sum(a*b for a, b in zip(poly, moments(coord, len(poly)-1))), den)

        # At nonzero lag the constant part of 1-(q2+q3)/Delta vanishes.
        center = 4*(value(g, j, 0)-value(g, j, 1))
        radius = Q(2, dim)*value(r, 0, 0)
        assert Q(lo, 10**7) < center-radius < center+radius < Q(hi, 10**7)
        print("dimension", dim, "lag", j, float(center-radius), float(center+radius))
    lower = Q(685, 10000)**2 - (Q(1, 8)-Q(685, 10000))**2/4
    original = 2*(Q(1, 6)-Q(123, 1000))**2
    stronger = 2*Q(28, 1000)**2+5*(Q(1, 6)-Q(123+27, 1000))**2
    assert lower > Q(389, 100000) > Q(382, 100000) > original
    assert lower > Q(3, 1000) > stronger
    print("C7 and Low section 5", float(lower), float(original), float(stronger))


def check_low():
    count = 0
    for n in range(1, 11):
        for row in product((0, 1), repeat=n):
            points = [j for j, a in enumerate(row) if a]
            m = len(points)
            ext = [i + n*t for t in range(3) for i in points]
            for j in range(1, n+3):
                values = [sum(row[(a+b)%n] for b in range(j)) for a in range(n)]
                pairs = sum(max(0, j+ext[a]-ext[a+1]) for a in range(m))
                triples = sum(max(0, j+ext[a]-ext[a+2]) for a in range(m))
                assert pairs == sum(max(0, v-1) for v in values)
                assert triples == sum(max(0, v-2) for v in values)
                assert 0 <= sum(v%2 for v in values)-j*m+2*pairs <= 2*triples
                count += 1
    print("Low L3 cycle-window tests", count)


def check_high():
    # On cycles of length > 4*range the first four cumulants per site
    # have no connected configurations winding nontrivially round the cycle.
    tests = 0
    for w in [(3,), (2, 1), (3, -2), (7, 3, 1), (2, -3, 4), (8, 3, 2, 1)]:
        k = len(w)
        n = 4*k+1
        b = [sum(w[i]*w[i+j] for i in range(k-j)) for j in range(1, k+1)]
        c = [sum(w[i]*b[i+j]+b[i]*w[i+j] for i in range(k-j))
             for j in range(1, k+1)]
        a = sum(v*v for v in w)
        B = sum(u*v for u, v in zip(w, b))
        D = (sum(u*v for u, v in zip(w, c)) + Q(sum(v*v for v in b), 2)
             - Q(3*a*a-2*sum(v**4 for v in w), 12))
        moments = [0]*5
        all_bits = (1 << n)-1
        for signs in range(1 << (n-1)):
            energy = sum(v*(n-2*((signs ^ ((signs << j) | (signs >> (n-j))))
                                  & all_bits).bit_count()) for j, v in enumerate(w, 1))
            for j in range(5):
                moments[j] += energy**j
            tests += 1
        mass, m1, m2, m3, m4 = moments
        assert m1 == 0 and m2 == a*n*mass and m3 == 6*B*n*mass
        assert m4*mass-3*m2*m2 == 24*D*n*mass*mass
    print("High quartic pressure, signs up to global reversal", tests)


if __name__ == "__main__":
    check_rows()
    check_low()
    check_high()

