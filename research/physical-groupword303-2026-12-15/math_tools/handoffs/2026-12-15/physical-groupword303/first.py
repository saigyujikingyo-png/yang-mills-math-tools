"""Finite exact tests for the same-field word estimates. No output files."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import isqrt, prod


def qmul(x, y):
    """Doubled quaternions, on the 24 Hurwitz units."""
    a, b, c, d = x
    e, f, g, h = y
    z = (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
         a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
    assert all(v % 2 == 0 for v in z)
    return tuple(v // 2 for v in z)


AXES = [tuple(2 * int(i == j) for i in range(4)) for j in range(4)]
UNITS = AXES + [tuple(-x for x in v) for v in AXES] + list(product((-1, 1), repeat=4))


def check_local():
    trials = 0
    for a in (F(k, 64) for k in range(1, 17)):
        q, r = 1 - 12*a*a, 1 - 3*a/2
        # Re(AB(BA)^-1) is quadratic in each input, so only diagonal
        # second moments are needed when both pin centres are the identity.
        weights = (1 - 3*a, a, a, a)
        value = F(0)
        for (u, p), (v, t) in product(zip(AXES, weights), repeat=2):
            value += p*t*sum(x*y for x, y in zip(qmul(u, v), qmul(v, u))) / 4
        assert value == q
        for n in range(1, 33):
            for m in range(n + 1):
                rank, dim = n-m+1, (n+1)*(m+1)
                twirl = 1 - 4*a*(1 - F(rank, dim))
                if not m:
                    upper = 1 - 3*a
                elif m == n:
                    upper = 1 - 4*a + 4*a*twirl
                elif m == n-1:
                    upper = 1 - 4*a + 5*a*twirl/2
                else:
                    upper = 1 - 4*a
                assert upper <= q
                if n == m == 1:
                    assert upper == q
                trials += 1
            loss = 4*a*F(3, 8)*(1-r**(2*n))
            assert loss >= a*min(a*n, 1)
        for h in [*range(1, 80), *(2**j for j in range(7, 20))]:
            H, x = h+1, a*a*(h+1)
            if a*H < 8:
                upper = 1 - a*min(a*h, 1)
            elif x >= 4:
                upper = 8/(x*x)
            else:
                L = int(a*H/8)
                assert 18*L*L/(a*H)**2 < F(1, 2)
                upper = (1 + r**L)/2
            assert upper <= 1/(1 + a*a*h/32)
            # In G10, round down M^(1/8) only in the lower bound on L.
            L = isqrt(isqrt(isqrt(H)))
            assert L**8 <= H < (L+1)**8
            assert F(L**4, H) <= F(6, 7)**2
            assert (L+1)**8 > h
            x = a*a*L/32
            bound = 1/(1 + a*a*(L+1)/512)
            zmax = (bound*(1+x)-1)/x
            assert zmax > 0 and F(L**4, H) <= zmax*zmax
    print(f"G3–6 and G10   {trials} local label/pin cases, 16 exact commutator moments")


@lru_cache(maxsize=None)
def coupled(labels):
    if not labels:
        return (0,)
    n = labels[-1]
    return tuple(sorted({k for j in coupled(labels[:-1])
                         for k in range(abs(j-n), j+n+1, 2)}))


def check_masks():
    trials = 0
    for p in range(2, 8):
        # Complements are equivalent, so fix the largest label's sign.
        masks = [(1,) + x for x in product((0, 1), repeat=p-1)]
        for labels in combinations_with_replacement(range(8), p):
            ns = labels[::-1]
            if ns[0] == 0:
                continue
            gap, k = max([(ns[0] - sum(ns[2:]), 2)] +
                         [(ns[j-1] - sum(ns[j:]), j) for j in range(3, p+1)])
            assert 2**(p-2) * gap >= ns[0]
            for mask in masks:
                if sum(mask[:k]) not in {1, k-1}:
                    continue
                low = [coupled(tuple(n for n, v in zip(ns, mask) if v == b))[0]
                       for b in (0, 1)]
                assert max(low) >= gap
                trials += 1
    print(f"G8             {trials} separating masks using full Clebsch–Gordan recursion")


def word_length(masks):
    # Substitute actual A_b B_b X_b and B_b A_b X_b, with distinct
    # noncommutative formal letters for every step. Cancel adjacent inverses.
    stack = []
    for row, sign in [(0, 1), (2, -1), (3, 1), (1, -1)]:
        word = []
        for b, mask in enumerate(masks):
            a = 3*b+1
            word.extend((a, a+1, a+2) if mask[row] else (a+1, a, a+2))
        for letter in (word if sign == 1 else [-v for v in reversed(word)]):
            if stack and stack[-1] == -letter:
                stack.pop()
            else:
                stack.append(letter)
    return len(stack)


def distances(masks):
    return tuple(sum(m[i] != m[j] for m in masks) for i, j in combinations(range(4), 2))


def check_order():
    P, Q = (1, 1, 0, 0), (1, 0, 1, 0)
    for m in range(1, 13):
        block, alt = [P]*m + [Q]*m, [P, Q]*m
        assert distances(block) == distances(alt)
        assert min(distances(block)) == m
        assert word_length(block) == 0
        assert (word_length(alt) == 0) == (m == 1)
    tested = 0
    for letters in product(range(4), repeat=8):  # three balanced masks and a singleton
        runs, s = 0, letters.count(3)
        best = [0]
        for i, v in enumerate(letters):
            changed = i > 0 and v != letters[i-1]
            if v != 3 and (not i or changed):
                runs += 1
            if v != 3 and changed and letters[i-1] != 3:
                best.append(max(best[-1], best[-2]+1))
            else:
                best.append(best[-1])
        assert runs <= s+1+2*best[-1]
        tested += 1
    print(f"G2 and G9–11   12 grouped/interleaved pairs, {tested} run counts")


def pair_coefficients():
    def eps(a, b):
        return b-a

    pairings = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
    vectors = [[prod(eps(bits[i], bits[j]) for i, j in links)
                for bits in product(range(2), repeat=4)] for links in pairings]
    # The vectors have norm 2. Return twice the Gram of unit vectors.
    gram = [[sum(a*b for a, b in zip(x, y)) for x in vectors] for y in vectors]
    assert all(v == 4 if i == j else abs(v) == 2
               for i, row in enumerate(gram) for j, v in enumerate(row))
    return [[v//2 for v in row] for row in gram]


def check_singlets():
    g = pair_coefficients()
    tested = 0
    for source in range(3):
        for word in product(range(9), repeat=4):
            c = [int(j == source) for j in range(3)]
            for letter in word:
                j, m0 = divmod(letter, 3)
                c[j] += ((9**(1+m0)-1)//2)*sum(v*w for v, w in zip(g[j], c))
            for target in range(3):
                v = sum(x*y for x, y in zip(g[target], c))
                assert v != 0 and (v-g[target][source]) % 4 == 0
                tested += 1
    print(f"G10–11         2 Gram = {g}, {tested} exact finite contractions")


def moment(exps):
    if any(e % 2 for e in exps):
        return F(0)
    return F(prod(prod(range(1, e, 2)) for e in exps), prod(range(4, 4+sum(exps), 2)))


def reps(u):
    # Nonzero entries (row, column, real, imaginary) of 2*pi_n(u).
    a, b, c, d = u
    fundamental = [(0, 0, a, b), (0, 1, c, d), (1, 0, -c, d), (1, 1, a, -b)]
    adjoint = []
    for j, v in enumerate(AXES[1:]):
        col = qmul(qmul(u, v), (a, -b, -c, -d))
        for i, x in enumerate(col[1:]):
            if x:
                adjoint.append((i, j, x, 0))
    return [[(0, 0, 2, 0)], fundamental, adjoint]


def check_haar():
    # S^3 monomials of degree <= 5 integrate exactly on these 24 points.
    count = 0
    for exps in product(range(6), repeat=4):
        if sum(exps) > 5:
            continue
        raw = sum(prod(x**k for x, k in zip(u, exps)) for u in UNITS)
        assert F(raw, 24*2**sum(exps)) == moment(exps)
        count += 1
    # The integrands have degree <= n+m <= 4 in each of A and B.
    rep = {u: reps(u) for u in UNITS}
    cases = [(rep[qmul(u, v)], rep[qmul(v, u)]) for u, v in product(UNITS, repeat=2)]
    for n, m in product(range(3), repeat=2):
        D = (n+1)*(m+1)
        re = [[0]*D for _ in range(D)]
        im = [[0]*D for _ in range(D)]
        for U, V in cases:
            for (i, j, a, b), (k, l, c, d) in product(U[n], V[m]):
                x, y = i*(m+1)+k, j*(m+1)+l
                re[x][y] += a*c - b*d
                im[x][y] += a*d + b*c
        for i, j in product(range(D), repeat=2):
            assert im[i][j] == 0
            assert re[i][j]*(n+1)**2 == 4*24**2*int(i == j and n == m)
    print(f"G12            {count} sphere monomials, 9 exact Haar matrices on 24 x 24 points")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_local()
    check_masks()
    check_order()
    check_singlets()
    check_haar()
