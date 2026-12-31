"""Finite exact checks of F3–7 and P2–7. Standard library, no file writes."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import ceil


MASKS = (1, 2, 4, 8, 3, 5, 9)


def count_cases():
    samples = 0
    for size in range(13):
        for indices in combinations_with_replacement(range(7), size):
            counts = [indices.count(i) for i in range(7)]
            s = sum(counts[:4])
            b = sorted(counts[4:], reverse=True)
            D = size - b[0]
            rows = [tuple((m >> j) & 1 for m in MASKS) for j in range(4)]
            R = max(min(sum(n * (x != y) for n, x, y in zip(counts, u, v))
                        for v in rows if u != v) for u in rows)
            assert R <= D <= 8*R
            assert 2*s >= D or 4*b[1] >= D
            samples += 1

    def score(w):
        return len(w) - max(w.count(4), w.count(5), w.count(6))

    def greedy(w, threshold):
        start = total = 0
        for j in range(1, len(w)+1):
            if score(w[start:j]) >= threshold:
                total += 1
                start = j
        return total

    @lru_cache(None)
    def best(w, threshold):
        if not w:
            return 0
        return max([best(w[1:], threshold)] +
                   [1 + best(w[j:], threshold) for j in range(1, len(w)+1)
                    if score(w[:j]) >= threshold])

    orders = 0
    for w in product((0, 4, 5, 6), repeat=7):
        for threshold in (1, 2, 3):
            assert greedy(w, threshold) == best(w, threshold) == greedy(w[::-1], threshold)
            orders += 1
    for a0 in (16, 17, 64, 101):
        for k in range(1, 9):
            p = (4,)*a0
            q = (5,)*a0
            assert greedy((p+q)*k, a0) == k
            assert greedy(p*k+q*k, a0) == 1
            assert greedy((0,)*a0*k, a0) == k
    print(f"F1, F5, P1  {samples} count vectors, {orders} ordered cutoff checks")


def energy():
    samples = 0
    for j in range(1, 17):
        a = Q(j, 64)
        a0 = ceil(a**-2)
        assert a0 >= 16 and a*a*a0 >= 1
        for L in (*range(1, 32), *(2**k for k in range(5, 21))):
            lam = (1+a*a*L/32)**-1
            weak = (1+a*a*L/128)**-1
            assert lam**-2 - 1 >= a*a*L/16
            assert weak**-2 - 1 >= a*a*L/64
            assert a0*(lam**-2 - 1)/4 >= Q(L, 64)
            assert a0*(weak**-2 - 1)/2 >= Q(L, 128)
            assert (1+a*a*L/128)**a0 >= (1+Q(L, 128*13))**13
            samples += 1
    for p in range(2, 33):
        eta = Q(1, 3*p*2**p)
        for r in range(2, p):
            assert 3*r*eta-Q(1, 2**r) <= -Q(1, 2**p)
    assert 1-Q(1, 2048) <= (1-Q(1, 4096))**2
    assert Q(61, 5) > 12
    print(f"F3, F5–7    {samples} exact pin/threshold cases including a²L > 1")


# Gaussian integers as pairs. All matrix contractions below are exact.
UNIT = ((1, 0), (0, 1), (-1, 0), (0, -1))
ZERO = (0, 0)


def mul(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def star(a):
    return a[0], -a[1]


def total(terms):
    a = b = 0
    for x, y in terms:
        a += x
        b += y
    return a, b


def norm2(x):
    return sum(u*u+v*v for row in x for u, v in row)


def partial_trace():
    cases = 0
    for d in (2, 4):
        row = range(d)
        # Each vector has squared norm d. First basis is maximally entangled,
        # second basis is a product basis. Both allow non-real local frames.
        bell = [[[(UNIT[(4//d*s*u+u+2*v) % 4] if v == (u+t) % d else ZERO)
                  for v in row] for u in row] for s, t in product(row, repeat=2)]
        split = [[[(UNIT[(4//d*s*u+u*u+v) % 4] if v == t else ZERO)
                   for v in row] for u in row] for s, t in product(row, repeat=2)]
        for basis in (bell, split):
            for i, a in enumerate(basis):
                for j, b in enumerate(basis):
                    assert total(mul(star(a[u][v]), b[u][v]) for u, v in product(row, repeat=2)) == (d*(i == j), 0)
        for ra, rb in product((1, 2, d*d-1, d*d), (1, d, d*d)):
            A = bell[:ra]
            B = (bell if rb == 1 else split)[:rb]
            for basis in (A, B):
                for v, w in product(row, repeat=2):
                    trace = total(mul(m[u][v], star(m[u][w])) for m in basis for u in row)
                    assert trace == (len(basis)*(v == w), 0)
            # y_s = sum_j B_j^T conjugate(A_s) x_j. Compare with
            # explicitly building the three-slot input and contracting 12.
            for seed in range(3):
                x = [[((j+3*v+seed) % 5-2, (v+seed*j) % 7-3) for v in row] for j in range(rb)]
                z = [[[total(mul(b[u][w], x[j][v]) for j, b in enumerate(B))
                       for w in row] for v in row] for u in row]
                y = [[total(mul(star(a[u][v]), z[u][v][w]) for u, v in product(row, repeat=2))
                      for w in row] for a in A]
                predicted = [[total(mul(b[u][w], total(mul(star(a[u][v]), x[j][v]) for v in row))
                                   for j, b in enumerate(B) for u in row) for w in row] for a in A]
                assert predicted == y and norm2(y) <= ra*rb*norm2(x)
                if ra == rb == 1:
                    assert norm2(y) == norm2(x)
                cases += 1
    print(f"F4           {cases} Gaussian-integer contractions and partial traces")


def inverse(w):
    return tuple(-k for k in reversed(w))


def reduce_word(w):
    out = []
    for k in w:
        if out and out[-1] == -k:
            out.pop()
        else:
            out.append(k)
    return tuple(out)


def eliminate():
    cases = 0
    for r in range(1, 11):
        w = tuple(range(1, r+1))
        for j in range(1, r+1):
            renamed = tuple((j+r if k > 0 else -j-r) if abs(k) == j else k for k in w)
            w = reduce_word(inverse(renamed)+w)
            y = ((-j-r, j) if j == 1 else
                 (-j-r,)+inverse(y)+(j+r, -j)+y+(j,))
            t = tuple(range(j+1, r+1))
            assert w == inverse(t)+y+t
            cases += 1
    for n in range(51):
        weights = range(-n, n+1, 2)
        assert Counter(u-v for u, v in product(weights, repeat=2)) == Counter(
            k for ell in range(n+1) for k in range(-2*ell, 2*ell+1, 2))
    print(f"P2–3         {cases} elimination words, 51 character products")


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    z = (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
    assert not any(i % 2 for i in z)
    return tuple(i//2 for i in z)


def qinv(x):
    return (x[0],)+tuple(-k for k in x[1:])


def chi(n, x):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, x[0]*b-a
    return b


@lru_cache(None)
def coeff(s, n):
    if s == 1:
        return Q(n == 0)
    return sum((2*j+1)*coeff(s-1, 2*j) for j in range(n+1))/(n+1)**2


def haar():
    units = [tuple(t*int(i == j) for i in range(4)) for j in range(4) for t in (-2, 2)]
    units += list(product((-1, 1), repeat=4))
    transition = {}
    for y in units:
        conj = [qmul(qinv(x), qmul(y, x)) for x in units]
        transition[y] = Counter(qmul(qinv(u), v) for u, v in product(conj, repeat=2))
        assert set(transition[y]).issubset(units)
    law = Counter(units)
    cases = 0
    # The 24 units give Haar through degree 5. For Y_s each doubling
    # in the recursion doubles the maximum degree in early variables.
    for s, limit in enumerate((5, 2, 1), start=1):
        for n in range(limit+1):
            mean = Q(sum(count*chi(n, x) for x, count in law.items()), (n+1)*sum(law.values()))
            assert mean == coeff(s, n) <= Q(1, n+1)
            cases += 1
        law = Counter({z: sum(count*transition[x][z] for x, count in law.items()) for z in units})
    print(f"P3           {cases} exact character means on 24 Hurwitz units")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    count_cases()
    energy()
    partial_trace()
    eliminate()
    haar()
