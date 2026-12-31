"""Exact finite analogue of the coordinate and conditioning argument in Split.md."""
from collections import defaultdict
from itertools import product
from math import prod


# Eight quaternion axes. A point is 4 * sign_bit + axis.
G = range(8)
def mul(x, y):
    s, a = divmod(x, 4)
    t, b = divmod(y, 4)
    negative = (a == b != 0) or (a, b) in ((2, 1), (3, 2), (1, 3))
    return 4*(s ^ t ^ int(negative)) + (a ^ b)


M = tuple(tuple(mul(x, y) for y in G) for x in G)
I = tuple(a ^ (4 if a % 4 else 0) for a in G)
C = tuple(tuple(M[M[x][g]][I[x]] for g in G) for x in G)


def check(central):
    # Joint pair probabilities are integer weights / (64 * base).
    base = 64
    levels = (2, 1, 3)
    pairs = tuple(product(G, repeat=2))
    laws = []
    for j, level in enumerate(levels):
        def score(u, b):
            if central:
                # Simultaneous conjugation invariance, with nontrivial dependence.
                return ((u == b)-(u == b ^ 4)) + ((b == 0)-(b == 4))
            return ((3*u+5*b+3*j) % 8)-((u+b+2*j) % 8)
        weights = {(u,b): base+level*score(u,b) for u,b in pairs}
        assert sum(weights.values()) == 64*base
        laws.append(weights)
    all_trials = 0
    for k in (1, 2):
        counts, totals = defaultdict(int), defaultdict(int)
        marginals = []
        for j, law in enumerate(laws):
            marg = defaultdict(int)
            for (u,b), weight in law.items():
                marg[M[u][I[b]] if j < k else M[I[b]][u]] += weight
            marginals.append(marg)
        for first, second, last in product(pairs, repeat=3):
            (u,a), (v,b), (w,c) = first, second, last
            p, z = M[a][b], M[M[a][b]][c]
            one = M[u][I[a]]
            two = C[a][M[v][I[b]]]
            three = C[p][M[w][I[c]]]
            out = (one, two if k == 2 else C[I[z]][two], C[I[z]][three])
            assert out[2] == M[I[c]][w]
            if k == 1:
                assert out[1] == C[I[c]][M[I[b]][v]]
            weight = laws[0][first]*laws[1][second]*laws[2][last]
            totals[out] += weight
            counts[out,z] += weight
            all_trials += 1
        assert len(counts) == 8**4
        scale = 2 if central else 7
        # With a joint density bounded by 1 +/- e, conditioning costs at most
        # 2e/(1-e). The bound after convolution is the product of both costs.
        l = scale*levels[k-1]
        r = scale*levels[k]
        for out, n in totals.items():
            if central:
                assert n == prod(marginals[j][out[j]] for j in range(3))
            for z in G:
                assert abs(8*counts[out,z]-n)*(base-l)*(base-r) <= 4*l*r*n
        # A Markov kernel preserving the null law cannot increase TV.
        assert sum(abs(n-(8*base)**3) for n in totals.values()) <= sum(
            abs(prod(marginals[j][out[j]] for j in range(3))-(8*base)**3)
            for out in totals)
    return all_trials


if __name__ == "__main__":
    print("Q8 split, endpoint convolution and data processing:", check(False),
          "oriented cases,", check(True), "conjugation-invariant cases")
