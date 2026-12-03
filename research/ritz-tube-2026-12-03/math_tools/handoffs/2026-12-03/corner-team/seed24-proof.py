"""Finite-circle checks for seed24-proof.md. Standard library, no output files."""
from fractions import Fraction as F
from itertools import product
from math import prod


N = 6
paths = list(product((-1, 1), repeat=2 * N))
weights = [prod(3 if x[t] == x[t-1] else 1 for t in range(2*N)) for x in paths]
total = sum(weights)
assert total == 4**(2*N) + 2**(2*N)


def proj(v, times):
    ids = tuple(t % (2*N) for t in times)
    keys = [tuple(x[t] for t in ids) for x in paths]
    num, den = {}, {}
    for key, val, w in zip(keys, v, weights):
        num[key] = num.get(key, 0) + val*w
        den[key] = den.get(key, 0) + w
    mean = {key: F(val, den[key]) for key, val in num.items()}
    return [mean[key] for key in keys]


def sub(a, b):
    return [x-y for x, y in zip(a, b)]


def dot(a, b):
    return sum(w*x*y for w, x, y in zip(weights, a, b)) / F(total)


def sq(a):
    return dot(a, a)


def reflect(v):
    index = dict(zip(paths, v))
    return [index[(x[0],)+x[:0:-1]] for x in paths]


def raw(s):
    lam = F(1, 2)
    return (lam**s + lam**(2*N-s))/(1 + lam**(2*N))


def shifted(t, u, j):
    z = t+u+2*j
    return raw(z)-2*raw(z+1)+raw(z+2)


def psd2(a, b, c):
    assert a >= 0 and c >= 0 and a*c >= b*b


def angular(h, old, d, w, new):
    # If new/d < 1-old/h, the alignment inequality is monotone here.
    assert 0 <= new <= d and 0 <= old <= h and w*w <= h*d
    if h*new >= (h-old)*d:
        return
    x, y = (h-old)*new, old*(d-new)
    rem = w*w-x-y
    assert rem <= 0 or rem*rem <= 4*x*y


def circle():
    src = [[x[t]-x[t+1] for x in paths] for t in (1, 2)]
    f = [proj(o, (0, N)) for o in src]
    assert all(proj(reflect(o), (0, N)) == z for o, z in zip(src, f))
    assert all(dot(f[t], f[u]) == shifted(t+1, u+1, 0)
               for t in range(2) for u in range(2))
    assert sq(f[0])*sq(f[1]) > dot(*f)**2
    moved = {}
    for j, l in ((1, 0), (2, 0), (1, 1), (2, 2)):
        a = tuple(range(j, N-l+1))
        g = [proj(o, (-j, N+l)) for o in src]
        moved[j, l] = g
        for o, base, end in zip(src, f, g):
            assert proj(base, a) == reflect(end) == proj(reflect(o), a)
            assert proj(base, (-j, N+l)) == end
            assert proj(base, (j, N-l)) == reflect(end)
            assert sq(sub(base, end)) == sq(base)-sq(end)
        for i in range(2):
            for k in range(2):
                assert dot(f[i], g[k]) == dot(g[i], g[k])
        err = [shifted(i+1, k+1, j)-dot(g[i], g[k])
               for i, k in ((0, 0), (0, 1), (1, 1))]
        psd2(*err)
    old = tuple(range(2, N+1))
    aug = (0,)+old
    rows = 0
    for i, base in enumerate(f):
        p = proj(base, old)
        test = sub(base, p)
        assert proj(base, aug) == base
        assert sq(p) <= shifted(i+1, i+1, 2)
        assert proj(base, (N,)) == proj(p, (N,))
        assert test == sub(base, reflect(moved[2, 0][i]))
        assert all(t == 0 for t in proj(test, old))
        z1, z2 = [sub(base, moved[j, j][i]) for j in (1, 2)]
        assert dot(z1, z2) == sq(z1)
        for z in (z1, z2, [(x+y)/2 for x, y in zip(z1, z2)]):
            u = sub(proj(z, aug), proj(z, old))
            assert dot(base, z) >= sq(z) > 0
            assert dot(u, z) == sq(u)
            assert proj(z, aug) == proj(z, (0, N))
            assert proj(z, old) == proj(z, (2, N))
            angular(sq(base), sq(p), sq(z), dot(base, z), sq(u))
            trial = dot(test, z)**2/sq(test)
            assert 0 <= trial <= sq(u)
            angular(sq(base), sq(p), sq(z), dot(base, z), trial)
            rows += 1
    # A short finite circle need not have a positive reflection difference.
    assert shifted(2, 2, 2) > shifted(2, 2, 0)
    assert sq(moved[2, 2][1]) < sq(f[1])
    return rows


def tails():
    # lambda=exp(-omega) on the positive branch. Bound constants use 2.7 < e.
    cases = 0
    for p, h, j, gap in product((1, 2, 3), (1, 2), (2, 5, 9), (3, 7, 12)):
        b = gap+j+p*h
        for lam in (F(1, 7), F(2, 3), F(8, 9), F(47, 48)):
            d = (1-lam**h)**(2*p)
            pos = lam**(2*j)*d
            neg = lam**(2*(b-j))*(lam**(-h)-1)**(2*p)
            assert pos <= (F(10*p*h, 27*j))**(2*p)
            assert neg <= (F(10*p*h, 27*gap))**(2*p)
            assert neg*(1-lam**(2*j)) <= (
                2*j*h**(2*p)*F(10*(2*p+1), 54*gap)**(2*p+1))
            cases += 1
    return cases


def two_windows():
    for nodes in ((F(1, 3),), (F(1, 3), F(2, 3)), (F(1, 9), F(3, 4), F(7, 8))):
        def moment(s, start):
            return sum(x**s*(1-(x**(2*start)+x**(2*start+2))/2) for x in nodes)
        det = moment(0, 1)*moment(1, 3)-moment(1, 1)*moment(0, 3)
        assert det > 0 if len(nodes) > 1 else det == 0


if __name__ == "__main__":
    two_windows()
    print(f"paths={len(paths)} endpoints=4 angular={circle()} tails={tails()} OK")
