"""Run from this directory with python3 -IB checks_windows.py."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import fsum, log, sqrt


def segment(x, width, n):
    return frozenset((x + i) % n for i in range(width))


def check_windows(b):
    n, m = 8*b, 3*b+1
    s = max(0, n-2*m-1)
    p = 2 / (n * (1+sqrt(1-2*s/n)))
    windows = [segment(i, m, n) for i in range(n)]
    all_indices = frozenset(range(n))
    masses = {frozenset((i,)): p-s*p*p for i in range(n)}
    for i, j in combinations(range(n), 2):
        if min(j-i, n-j+i) > m:
            masses[frozenset((i,j))] = p*p
    assert min(masses.values()) > 0 and abs(fsum(masses.values())-1) < 1e-12
    assert len(masses) == n+n*s//2

    def full(support):
        return frozenset(i for i, w in enumerate(windows) if w <= support)

    def marginal(starts):
        q = defaultdict(float)
        for h, v in masses.items():
            q[h & starts] += v
        return q

    a, c = segment(0, 3*b, n), segment(3*b, b, n) | segment(7*b, b, n)
    bside = all_indices-(a|c)
    left, right = full(a|c), full(bside|c)
    d = left | right
    assert not (left & right) and not full(a)
    assert segment(7*b, 2*b, n) == left and segment(3*b, 2*b, n) == right
    assert {(i+2*b) % n for i in d} == all_indices-d
    alpha = fsum(v for h, v in masses.items() if h <= d)
    assert abs(alpha-(.5-max(0,b-2)*(b-1)*p*p)) < 1e-12
    ql, qr = marginal(left), marginal(right)
    # Project only observable window sums, evaluating the density relative
    # to the uniform law by summing over every compatible latent set.
    N, M = 7, 49
    la = log(M / (M-N))

    def log_projected(h, starts):
        compatible = fsum(v for g, v in masses.items() if (g ^ h).isdisjoint(starts))
        return len(h & starts)*log(M)+len(starts-h)*la+log(compatible)

    for h, v in masses.items():
        direct = (log_projected(h, all_indices)+log_projected(h, full(c))
                  -log_projected(h, left)-log_projected(h, right))
        formula = (len(h-d)*log(M)+(n-len(d)-len(h-d))*la
                   +log(v/(ql[h & left]*qr[h & right])))
        assert abs(direct-formula) < 1e-11

    separated = 0
    # Rotation fixes the start of U. If a window fits in just one side
    # the other side has no complete sums. Enumerate every nontrivial case.
    for u in range(m, n-m-1):
        for v in range(m, n-u-1):
            for g in range(1, n-u-v):
                U, V = segment(0, u, n), segment(u+g, v, n)
                eu, ev = full(U), full(V)
                assert full(U|V) == eu|ev
                qu, qv, quv = marginal(eu), marginal(ev), marginal(eu|ev)
                for i, pi in qu.items():
                    for j, pj in qv.items():
                        assert abs(quv[i | j]-pi*pj) < 1e-12
                        separated += 1
    return len(masses), separated, alpha*alpha


def check_local():
    n, b, m, d = 16, 2, 7, 3
    def mask(points):
        return sum(1 << i for i in points)
    windows = [mask(segment(i-d, m, n)) for i in range(n)]
    left, right = segment(7*b, 5*b, n), segment(3*b, 5*b, n)
    good = mask(i for i, w in enumerate(windows) if not (w & ~mask(left))
                or not (w & ~mask(right)))
    assert good == mask(segment(1,4,n) | segment(9,4,n))
    required = mask((1,4,9,12))
    event, miss = 0, 0
    for marks in range(1 << n):
        active = sum(1 << j for j, w in enumerate(windows)
                     if marks & (1 << j) or not marks & w)
        assert active
        miss += int(not active & ~good)
        if marks & required == required and not marks & ~good:
            assert not active & ~good
            event += 1
    assert event == 16 and miss >= event

    patterns = 0
    for j in (0,1):
        outputs = Counter()
        for interior in product(range(2), repeat=m-1):
            s = (0,)+interior+(0,)
            z = tuple(s[i] ^ s[i+1] ^ (j if i == d else 0) for i in range(m))
            assert sum(z)%2 == j
            outputs[z] += 1
            patterns += 1
        assert len(outputs) == 2**(m-1)
        for gap in range(m):
            noisy = Counter(z[:gap]+(z[gap]^bit,)+z[gap+1:]
                            for z in outputs for bit in range(2))
            assert len(noisy) == 2**m and set(noisy.values()) == {1}
    return 2**n, event, miss, patterns


def check_time():
    # A rational member of the same spectral family, with slow and fast
    # factors 1/2 and 1/8 per step. Each class has two positive components.
    n = 6
    def matrix(f):
        return tuple(tuple(f(i,j) for j in range(n)) for i in range(n))
    f = (Q(3,5), Q(4,5))*3
    V = matrix(lambda i,j: f[i]*f[j]/3)
    P = matrix(lambda i,j: f[i]*f[j]*(i//2 == j//2))
    def transfer(t):
        x, y = Q(1,2)**t, Q(1,8)**t
        return matrix(lambda i,j: (1-x)*V[i][j]+(x-y)*P[i][j]+y*(i == j))
    def dot(A,B):
        return matrix(lambda i,j: sum(A[i][k]*B[k][j] for k in range(n)))
    for t in range(1,6):
        T = transfer(t)
        assert min(min(row) for row in T) > 0
        assert sum(T[i][i] for i in range(n)) == 1+2*Q(1,2)**t+3*Q(1,8)**t
        for v in range(1,6):
            assert dot(T, transfer(v)) == transfer(t+v)
    return 25


if __name__ == "__main__":
    checks = [check_windows(b) for b in range(1,9)]
    print("SC1 support sets, separated entries, two misses", checks)
    print("Limiting two-miss probability", ((1+2*sqrt(2))/8)**2)
    print("Local marks, witness, misses, difference maps", check_local())
    print("SC2 rational semigroup products", check_time())
