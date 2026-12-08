"""Exact F2 core replay for ETD31; standard library only."""
from itertools import product


def rank(cols):
    piv = {}
    for x in cols:
        while x:
            i = x.bit_length() - 1
            if i in piv:
                x ^= piv[i]
            else:
                piv[i] = x
                break
    return len(piv)


def check(nx, ny):
    vv = list(product(range(nx), range(ny)))
    vi = {v: i for i, v in enumerate(vv)}
    ee = [(v, d) for v in vv for d in range(2)]
    ei = {e: i for i, e in enumerate(ee)}
    n = len(vv)
    dims = (nx, ny)

    def sh(v, d):
        a = list(v)
        a[d] = (a[d] + 1) % dims[d]
        return tuple(a)

    dual = [[] for _ in ee]
    for v in vv:
        for edge in [(v, 0), (sh(v, 0), 1), (sh(v, 1), 0), (v, 1)]:
            dual[ei[edge]].append(vi[v])
    cols = [(1 << vi[v]) ^ (1 << vi[sh(v, d)]) for v, d in ee]
    aug = [c | ((1 << (n+d)) if v[d] == dims[d]-1 else 0)
           for c, (v, d) in zip(cols, ee)]
    count = forests = 0
    for mask in range(1 << len(ee)):
        active = [i for i in range(len(ee)) if mask >> i & 1]
        r1 = rank([cols[i] for i in active])
        r = len(active) - r1
        h = rank([aug[i] for i in active]) - r1
        p = list(range(n))

        def root(i):
            while p[i] != i:
                i = p[i]
            return i

        for i, (x, y) in enumerate(dual):
            if not (mask >> i & 1):
                p[root(x)] = root(y)
        labs = [root(i) for i in range(n)]
        sizes = [labs.count(i) for i in set(labs)]
        assert len(sizes) == 1+r-h
        assert 0 <= h <= 2
        for k in range(1, n+1):
            assert sum(s for s in sizes if s < k) <= min(n, 2*(k-1)*(r-h))
        if r == 0:
            assert sizes == [n]
            forests += 1
        count += 1
    return count, forests


if __name__ == '__main__':
    print('PASS', [(s, check(*s)) for s in [(2, 2), (2, 3)]])
