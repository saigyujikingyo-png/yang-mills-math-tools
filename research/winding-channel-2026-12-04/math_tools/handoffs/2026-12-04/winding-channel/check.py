"""Exact finite checks for the conditional straight-winding predictions."""
from fractions import Fraction as F
from itertools import product


def epsilon_at_most(beta, length, lines, target):
    """m(6 beta) < 4 beta/(4 beta+1); bound exp(x)-1 by x/(1-x)."""
    assert length >= 4 and length % 2 == 0 and 0 < target < 1
    t = (4 * beta / (4 * beta + 1)) ** (length // 2)
    x = 4 * lines * t / (1 - t)
    return x < 1 and x < target / (1 + target)


def cutoff_checks():
    for beta, first in [(F("2.299188"), 368), (F("2.510363"), 404)]:
        def certified(length):
            return epsilon_at_most(beta, length, 3 * length**2, F(1, 100))
        assert certified(first) and not any(certified(l) for l in range(4, first, 2))
        # The numerator L^2 c^(L/2) decreases beyond this point; the
        # denominator 1-c^(L/2) increases.
        c = 4 * beta / (4 * beta + 1)
        assert ((first + 2) ** 2) * c < first**2
        print("beta", beta, "three-axis relative Haar error < 1/100 from even L =", first)


def colour_check():
    # A periodic 4^4 complex. Test the actual four SU(2) link slots per face,
    # keeping x-directed links at time zero, indices (t,x,y,z; direction).
    L = 4
    def shift(site, axis):
        return tuple((v + (j == axis)) % L for j, v in enumerate(site))
    checked = 0
    for site in product(range(L), repeat=4):
        for p in range(4):
            for q in range(p+1, 4):
                edges = [(site, p), (shift(site,p), q), (shift(site,q), p), (site,q)]
                active = [s for s,d in edges if d == 1 and s[0] == 0]
                if len(active) == 2:
                    left, right = active
                    assert left[1] == right[1]
                    assert (left[2]+left[3]-right[2]-right[3]) % 2 == 1
                    checked += 1
    assert checked == 2 * L**3
    print("same-coordinate, opposite-colour face pairs", checked)


def conditional_projections():
    # Exact scalar check of (2) with arbitrary exterior subsets B,
    # finite non-uniform exterior law, and a three-point Haar surrogate.
    prior = [F(1,10), F(2,10), F(3,10), F(4,10)]
    haar = F(1,3)
    rows = [(1,-1,0), (0,1,-1), (-1,0,1), (1,0,-1)]
    tests = [[F(j) for j in values] for values in product((-1,0,2), repeat=4)]
    checks = 0
    for eps in (F(1,50), F(1,5), F(2,5)):
        joint = [[prior[z]*haar*(1+eps*rows[z][w]) for w in range(3)] for z in range(4)]
        for groups in ([[0,1,2,3]], [[0,2],[1,3]], [[0],[1,2,3]]):
            for f in tests:
                full = F(0)
                gain = F(0)
                for block in groups:
                    prob = sum(prior[z] for z in block)
                    mean = sum(prior[z]*f[z] for z in block)/prob
                    full += sum(prior[z]*(f[z]-mean)**2 for z in block)
                    for w in range(3):
                        p = sum(joint[z][w] for z in block)
                        signed = sum(joint[z][w]*(f[z]-mean) for z in block)
                        gain += signed**2/p
                assert (1-eps)*gain <= eps**2*full
                checks += 1
    print("rational exterior projection checks", checks)


def plane_checks():
    # Four translated planes, permutations generating an exact translation
    # and two commuting, self-adjoint rational time filters.
    from itertools import permutations
    from numpy import array, eye, roll, kron, diag
    from numpy.testing import assert_array_equal
    grid = 4
    unit = eye(grid, dtype=object)
    shift = roll(unit, 1, axis=0)
    spatial = (2*unit + (shift + shift.T)/F(2))/F(3)
    time = kron(spatial, diag([F(1,2), F(1,3)]))
    basis = [kron(unit[:,j], array([1, 2])) for j in range(grid)]
    source = sum(basis)/F(2)
    filters = [time, (time-44*(time@time)+256*(time@time@time))/F(256)]
    f = array([p@source for p in filters]).T
    gram = f.T@f
    assert gram[0,0]*gram[1,1] > gram[0,1]**2
    count = 0
    for n in (1, 2, 3, 4):
        for places in permutations(range(grid), n):
            b = array([p@sum(basis[j] for j in places) for p in filters]).T
            # b is a layer sum, prior to division by sqrt(n).
            assert_array_equal(f.T@b, F(n,2)*(f.T@f))
            count += 1
    print("exact two-time plane matrices", count)


def heatbath_checks():
    # Independent scalar integrations under Haar for a non-unit staple;
    # the rigorous all-order scalar bound is proved in WILSON.md.
    import math
    from scipy.integrate import quad
    from scipy.special import ive
    checks = 0
    for beta in (0.125, 2.299188, 2.510363, 12):
        maximum = 6*beta
        m = ive(2,maximum)/ive(1,maximum)
        assert m < 4*beta/(4*beta+1)
        for r in (maximum/5, maximum):
            def weight(t):
                return math.exp(r*(math.cos(t)-1))
            z = quad(lambda t: weight(t)*math.sin(t)**2, 0, math.pi, epsabs=4e-14)[0]
            for n in range(1,10):
                val = quad(lambda t: weight(t)*math.sin(t)*math.sin((n+1)*t),
                           0, math.pi, epsabs=4e-14)[0]/((n+1)*z)
                expected = ive(n+1,r)/ive(1,r)
                assert abs(val-expected) < 8e-12
                assert expected <= m**n*(1+1e-12)
                checks += 1
    print("independent Haar character integrals", checks)


if __name__ == "__main__":
    colour_check()
    cutoff_checks()
    conditional_projections()
    heatbath_checks()
    plane_checks()
    from face import check as face_check
    face_check()

