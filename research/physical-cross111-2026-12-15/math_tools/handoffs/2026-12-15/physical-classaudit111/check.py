"""Offline, read-only finite checks. Only Python's standard library is used."""

from fractions import Fraction as Q
from itertools import product


STATES = range(4)
PAIRS = tuple(product(STATES, repeat=2))
F = (1, -1, 1, -1)


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in STATES) for i in STATES)


def times(a, b):
    return matrix(lambda i, j: sum(a[i][k] * b[k][j] for k in STATES))


def insert(a, b):
    return matrix(lambda i, j: sum(a[i][k] * F[k] * b[k][j] for k in STATES))


def pair(a, b):
    return sum(a[i][j] * b[i][j] for i, j in PAIRS)


def bridge_checks(weight, radius):
    # The symmetric transfer has unequal row sums and strictly positive
    # diagonal dominance. All common scalar normalizations cancel.
    assert all(weight[i][j] == weight[j][i] == weight[i ^ 1][j ^ 1] > 0
               for i, j in PAIRS)
    assert all(2 * weight[i][i] > sum(weight[i]) for i in STATES)
    assert sum(weight[0]) != sum(weight[2])
    length = 8 * radius
    t = [matrix(lambda i, j: int(i == j))]
    for _ in range(length):
        t.append(times(t[-1], weight))
    assert t[length][0][0] != t[length][2][2]
    mid = insert(t[2 * radius], t[2 * radius])
    means = [sum(t[k][i][j] * t[length-k][i][j] * F[i] * F[j]
                 for i, j in PAIRS) for k in range(length+1)]
    assert pair(mid, mid) == means[length//2] == min(means)
    for k in range(length//2+1):
        assert pair(insert(t[k], t[length//2-k]), mid) == means[k + length//4]
    total, clipped, retained = 0, 0, 0
    full = insert(t[radius], t[radius])
    for a in range(1, radius+1):
        j_a = insert(t[a], t[a])
        den = t[2*a]
        r = matrix(lambda i, j: Q(j_a[i][j], den[i][j]))
        assert all(abs(r[i][j]) <= 1 and r[i ^ 1][j ^ 1] == -r[i][j]
                   for i, j in PAIRS)
        side = t[radius-a]
        # The numerator for the endpoint predictor equals that for F.
        weighted = matrix(lambda i, j: den[i][j]*r[i][j])
        assert times(times(side, weighted), side) == full
        for zeta in (Q(1, 256), Q(1, 16), Q(1, 8)):
            mask = matrix(lambda i, j: abs(r[i][j]) > zeta)
            cut = matrix(lambda i, j: j_a[i][j] * mask[i][j])
            coarse = times(times(side, cut), side)
            # Exact conditional numerator bound for Z, including the
            # original bridge denominator of the larger interval.
            for i, j in PAIRS:
                assert abs(full[i][j]-coarse[i][j]) <= zeta*t[2*radius][i][j]
                total += 1
                clipped += not mask[i][j]
                retained += mask[i][j]
    return total, clipped, retained


def constants():
    count = 0
    for v, ratio, d, factor in product((Q(1, 2), Q(1, 97), Q(1, 2**40)),
                                       (1, 3, 82), (2, 37), (1, 12, 10**9)):
        q, va = v / ratio, min(Q(1), factor*v)
        zeta, eta = q/(8*v), q/(8*va)
        eps = q/(16*v)
        alpha = eta*q*q/(512*d*v*v)
        expected = q/4 - eps*(v+q/4)
        assert 3*q/8-zeta*v == q/4
        assert expected >= 11*q/64
        assert v*v*2*alpha*d/eta <= (q/16)**2
        p = q*q/(256*v)
        assert (expected-q/16)**2 >= p*v
        norm_upper = min(Q(1), va/zeta)
        heat_tail = q*q/(512*v*norm_upper)
        assert 0 < heat_tail < 1 and p-heat_tail*norm_upper == p/2
        count += 1
    return count


def star_chain(k):
    # n=k^3 makes theta=n^(-4/3) rational. Work on one arm in the odd
    # sector. The second arm doubles all quadratic forms and inner products.
    n = k**3
    theta = Q(1, k**4)
    v = theta / (2**(n+1)-1)
    mass = [2**i*v/2 for i in range(n+1)]
    assert 2*sum(mass) == theta and 1-theta > 0
    phi = [Q(1)] + [Q(1, n*2**i) for i in range(1, n+1)] + [Q(0)]
    c = [v*(1+Q(i, n))/(2*(phi[i]-phi[i+1])) for i in range(n+1)]
    assert all(c[i] >= 2*n*mass[i] for i in range(1, n+1))

    def generator(h, i):
        left = c[i-1]*(h[i]-h[i-1]) if i else Q(0)
        right = c[i]*(h[i]-h[i+1])
        return (left+right)/mass[i]

    u = [1] + [0]*(n+1)
    f = [1] + [-1]*n + [0]
    assert all(generator(phi, i) == phi[i] for i in range(n+1))
    assert 2*sum(mass[i]*phi[i]*f[i] for i in range(n+1)) == 0
    assert 2*sum(mass[i]*f[i]**2 for i in range(n+1)) == theta
    assert 2*sum(mass[i]*u[i]*f[i] for i in range(n+1)) == v
    atoms = [(1-theta, 0, 0)]
    atoms.extend((mass[i], sign*u[i], sign*f[i])
                 for sign in (1, -1) for i in range(n+1))
    for value in (-1, 0, 1):
        assert sum(prob*(visible-value) for prob, predictor, visible in atoms
                   if predictor == value) == 0
    energy = 2*sum(mass[i]*u[i]*generator(u, i) for i in range(n+1))
    assert energy == v/(1-Q(1, 2*n)) <= 2*v
    assert v-energy/4 >= v/2
    assert 4*v*energy/32 <= (v/2)**2

    # Verify by exact LDL pivots that the restriction h_0=0 lies above
    # n/6. The proof for all n uses 3-2*sqrt(2)>1/6 instead.
    assert Q(17, 6)**2 > 8
    pivot = Q(0)
    for i in range(1, n+1):
        diag = c[i-1]+c[i]-n*mass[i]/6
        pivot = diag if i == 1 else diag-c[i-1]**2/pivot
        assert pivot > 0
    return n


def main():
    kernels = (((9, 1, 2, 1), (1, 9, 1, 2), (2, 1, 6, 2), (1, 2, 2, 6)),
               ((13, 4, 1, 2), (4, 13, 2, 1), (1, 2, 9, 3), (2, 1, 3, 9)))
    results = [bridge_checks(w, r) for w in kernels for r in (1, 2, 4, 8, 13)]
    totals = tuple(map(sum, zip(*results)))
    assert totals[0] == totals[1]+totals[2] and min(totals) > 0
    print("nested bridge entries, clipped, retained", *totals)
    print("heat and hard-window constants", constants())
    print("odd chain exact cancellation and restricted LDL", [star_chain(k)
                                                            for k in (2, 3, 4, 5)])
    print("Finite checks passed. No claim about the Wilson hard window.")


if __name__ == "__main__":
    main()
