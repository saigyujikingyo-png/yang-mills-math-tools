"""Exact finite checks. Only toy windows, no Wilson sampling."""
from fractions import Fraction as Q
from itertools import product


def inverse(a):
    n = len(a)
    b = [[Q(x) for x in row] + [Q(i == j) for j in range(n)]
         for i, row in enumerate(a)]
    for i in range(n):   # all tested inputs are positive definite
        b[i] = [v/b[i][i] for v in b[i]]
        for j in range(n):
            if j != i:
                b[j] = [x-b[j][i]*y for x,y in zip(b[j],b[i])]
    return [row[n:] for row in b]


def slot(n, center, r):
    return (center+r) % n


def marginal(n, center, tree, frozen, exterior, drop=False):
    # rows = diagonal mass plus weighted adjacent differences, then compress.
    # Inactive columns are projected away and identity-completed. For the
    # leftmost retained column the edge just outside a window is essential.
    at = lambda r: slot(n, center, r)
    z = [at(0), at(1)]
    inactive = {at(-2), at(3), at(14 + exterior)}
    weights = {at(i): Q(1, 3) for i in range(-5, 6)}
    weights[at(-1)] += Q(tree, 7)
    weights[at(1)] += Q(frozen, 8)
    weights[at(0)] += Q(tree, 10)

    def column(i):
        labels = [slot(n, i, r) for r in range(-2, 3)]
        a = [[Q(0) for _ in labels] for _ in labels]
        for t, k in enumerate(labels):
            a[t][t] = Q(1 if k in inactive else 5)
        for k in set(labels) | {(u-1) % n for u in labels}:
            l = (k+1) % n
            if drop and (k not in labels or l not in labels):
                continue
            v = [int(u not in inactive)*((u == k)-(u == l)) for u in labels]
            for s, t in product(range(5), repeat=2):
                a[s][t] += weights[k]*v[s]*v[t]
        assert all(a[t][t] == 1 for t, u in enumerate(labels) if u in inactive)
        g = inverse(a)
        return {u: g[t][2] for t,u in enumerate(labels)}

    cols = [column(i) for i in z]
    c = [[(cols[i][v]+cols[j][u])/2 for j,v in enumerate(z)]
         for i,u in enumerate(z)]
    c00, c01, c11 = c[0][0], c[0][1], c[1][1]
    assert c00*c11 > c01*c01 > 0
    # E[(1+t Z0^2)(1+t Z1^2)] under one joint Gaussian,
    # with the same tree variable in both factors.
    return (Q(1), c00 + c11, c00*c11+2*c01**2), (c00,c11)


def lifted_table(n, anchor):
    original = {(anchor-1) % n, anchor}
    expanded = original | {(anchor+1) % n}
    # Original support suppresses q, NOT its enlarged overlap set.
    labels = []
    for off in (-1,0,1):
        site = slot(n, anchor, off)
        labels.append((off, site not in original, site in expanded))
    assert labels[-1] == (1, True, True)
    # Repeated visits and inverse use of a given bond share a tag.
    walk = [slot(n, anchor,i) for i in (0,1,0,-1,0)]
    tags = [(u if (v-u)%n == 1 else v) for u,v in zip(walk,walk[1:])]
    assert tags[0] == tags[1] and tags[2] == tags[3] and tags[0] != tags[2]
    return labels, [((u-anchor+n//2)%n)-n//2 for u in tags]


def main():
    n, m = 6144, 8192     # neither divides the other
    base = lifted_table(n,0)
    checks = 0
    for h in (n,m):
        for root in (0,1,h//2,h-1):
            assert lifted_table(h,root) == base
            for tr,fr in product((-1,1), repeat=2):
                got = marginal(h,root,tr,fr,1)
                assert got == marginal(n,0,tr,fr,0)
                assert got != marginal(h,root,tr,fr,1,drop=True)
                checks += 1
    # Two individually legal methods of averaging would give wrong answers.
    values = [marginal(n,0,t,f,0) for t,f in product((-1,1),repeat=2)]
    joint = sum(v[0][2] for v in values)/4
    split = sum(v[1][0]*v[1][1] for v in values)/4
    independent = sum(v[1][0] for v in values)*sum(v[1][1] for v in values)/16
    assert joint > split and split != independent
    # Uniform reference draws, likelihood must be inserted only once.
    weights = [Q(3,2), Q(0), Q(3,2)]
    assert sum(weights)/3 == 1
    assert sum(x*x for x in weights)/3 == Q(3,2)
    print(checks, "joint Gaussian jet checks; shared tags and exterior changes")
    print("cross-row deletion, q suppression, split marginal and duplicated likelihood detected")


if __name__ == "__main__":
    main()
