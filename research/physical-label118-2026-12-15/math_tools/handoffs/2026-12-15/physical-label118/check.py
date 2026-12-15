"""Small finite, deterministic checks. No source traffic or recorded Wilson runs."""
from collections import defaultdict
from decimal import Decimal as Dec, localcontext
from itertools import product
from math import fsum, log
from random import Random


def near(a, b, tol=3e-11):
    assert abs(a - b) <= tol * max(1, abs(a), abs(b)), (a, b)


def mul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def entropy(d):
    return fsum(-v * log(v) for v in d.values() if v > 0)


def table(p, fn):
    d = defaultdict(int)
    for x, v in p.items():
        d[fn(x)] += v
    return d


def circle():
    rng = Random(118)
    count = 0
    for n in [2, 3, 4, 5]:
        for model in range(5):
            # Nonconstant Perron vector. The first check uses exact integers.
            rows = [[rng.randrange(1, 7) + (13 + model if i == j else 0)
                     for j in range(n)] for i in range(n)]
            t = mul(rows, list(zip(*rows)))
            w = {1: t}
            for s in range(2, 15):
                w[s] = mul(w[s-1], t)
            kappa = {s: sum(a[i][i] for i in range(n)) for s, a in w.items()}
            for gaps in [(1, 1), (2, 4), (1, 3, 2), (4, 4, 4),
                         (3, 1, 2, 2), (1, 2, 2, 3, 1)]:
                k, total = len(gaps), sum(gaps)
                prob = {}
                loss = []
                for x in product(range(n), repeat=k):
                    weight, q = 1, 0.
                    for i, s in enumerate(gaps):
                        a = w[s]
                        l, r = x[i], x[(i+1) % k]
                        num, den = a[l][r]**2, a[l][l] * a[r][r]
                        assert 0 < num <= den
                        weight *= a[l][r]
                        q += log(den/num)/2
                    prob[x] = weight
                    loss.append(q * weight / kappa[total])
                assert sum(prob.values()) == kappa[total]
                for j in range(k):
                    assert list(table(prob, lambda x: x[j]).values()) == [
                        w[total][i][i] for i in range(n)]
                prob = {x: y/kappa[total] for x, y in prob.items()}
                marg = table(prob, lambda x: x[0])
                corr = k * entropy(marg) - entropy(prob)
                d = sum(p * log(p*kappa[s]/w[s][i][i])
                        for s in gaps for i, p in marg.items())
                lhs = sum(log(kappa[s]) for s in gaps) - log(kappa[total])
                near(lhs, d + corr + fsum(loss))
                assert min(d, corr, fsum(loss)) > -3e-12
                for m in range(1, n + 1):
                    labels = table(prob, lambda x: x[0] % m)
                    joints = [table(prob, lambda x: (x[0] % m, x[j]))
                              for j in range(k)]
                    lower = sum(entropy(labels) + entropy(marg) - entropy(q)
                                for q in joints[1:])
                    conditional = fsum(p * log(p * labels[x[0] % m]**(k-1) /
                                          product_num(q[x[0] % m, x[j]]
                                                      for j, q in enumerate(joints)))
                                       for x, p in prob.items())
                    near(corr, conditional + lower)
                    assert conditional > -3e-12
                    count += 1
    print('C1 C8 unequal gaps and exact marginals:', count)


def product_num(values):
    out = 1
    for v in values:
        out *= v
    return out


def envelope():
    rng = Random(119)
    cases = 0
    for n in range(4, 29, 2):
        for r in range(1, n // 2 + 1):
            a = [[rng.randrange(-7, 8) for _ in range(r)] for i in range(n)]
            b = [[rng.randrange(-9, 10) for _ in range(n)] for i in range(r)]
            h = mul(a, b)
            energy = sum(t*t for row in h for t in row)
            assert sum(abs(t) for row in h for t in row)**2 <= n*n*r*energy
            lhs = [0] * (n // 2)
            for i, row in enumerate(h):
                for j, v in enumerate(row):
                    if i % len(lhs) == j // 2:
                        lhs[j // 2] += v*v
            lhs.sort(reverse=True)
            for k in range(n // 2):
                assert (k+1)*sum(lhs[k:]) <= r*energy
                cases += 1
    # P2, with a nonconstant positive rank-one probe of known norm.
    for _ in range(200):
        n, r = rng.randint(3, 10), rng.randint(1, 3)
        x = [rng.randint(2, 8) for i in range(n)]
        y = [rng.randint(1, 9) for i in range(n)]
        h = mul([[rng.randint(-8, 7) for j in range(r)] for i in range(n)],
                [[rng.randint(-9, 9) for j in range(n)] for i in range(r)])
        # B=xy^T+ diagonal if x=y. The diagonal part keeps an exact op norm.
        extra = 0
        if rng.randrange(2):
            y = x
            extra = rng.randrange(10, 180)
        pairing = sum((x[i]*y[j] + extra*(i == j)) * abs(v)
                      for i, row in enumerate(h) for j, v in enumerate(row))
        norm_sq = sum(i*i for i in x)*sum(i*i for i in y)
        if extra:
            norm_sq = (sum(i*i for i in x) + extra)**2
        assert pairing**2 <= r*norm_sq*sum(t*t for row in h for t in row)
    print('P2 P4 signed kernels and integer trims:', cases + 200)


def paired():
    with localcontext() as ctx:
        ctx.prec = 60
        one, two = Dec(1), Dec(2)
        b = Dec('1.25')
        crit = (two + Dec(3).sqrt()).ln()
        for delta in map(Dec, ['0', '.4', '1', crit, '1.7', '3']):
            ch = (delta.exp() + (-delta).exp())/2
            for bits in [32, 128, 1024, 65536]:
                n = two**bits
                t0 = n.ln()/b
                theta = delta/t0
                def heat(t):
                    return (one, (n/2-one)*(-b*t).exp(),
                            n/2*(-(b+2*theta)*t).exp())

                def cap(t):
                    a, c1, c2 = heat(t)
                    return t*t*(a*c1*b*b + a*c2*(b+2*theta)**2 +
                                c1*c2*(2*theta)**2) / (a+c1+c2)**2

                k1, k2 = [sum(heat(i)) for i in [1, 2]]
                x = k1**2/k2
                c = (k1/k2).ln()
                l = x.ln()
                v = sum(m * u * (u-one)**2 for m,u in [(one, c.exp()),
                    (n/2-one, (c-b).exp()), (n/2, (c-b-2*theta).exp())])
                def cross(fn):
                    lo, hi = two, 2*t0
                    assert not fn(lo) and fn(hi)
                    for _ in range(130):
                        mid = (lo+hi)/2
                        if fn(mid):
                            hi = mid
                        else:
                            lo = mid
                    return hi

                def diag(t):
                    p = (-b*t/2).exp()
                    q = p*(-theta*t).exp()
                    v0 = (one-p)/n
                    d = v0+(p+q)/2
                    off = v0+(p-q)/2
                    z = sum(heat(t))
                    near(n*(d*d+off*off+(n-2)*v0*v0)/z, one, Dec('1e-49'))
                    assert d >= off >= v0 >= 0
                    return n*d*d/z

                tb = cross(lambda t: sum(heat(t)) <= two)
                tf = cross(lambda t: (c*t).exp()*sum(heat(t)) >= 2*x)
                near((c*tf).exp()*sum(heat(tf))/x, two, Dec('1e-29'))
                near(sum(heat(tb)), two, Dec('1e-29'))
                assert diag(one) > Dec('.81')
                assert diag(tf) <= 1 and cap(tb) > 0 and v > 0
                if bits == 65536:
                    near(tf/t0, min(one, crit/delta) if delta else one, Dec('.0005'))
                    near(cap(tb)/(l*l), Dec('.25'), Dec('.00008'))
                    near(diag(tb), (one + 1/ch)/4, Dec('.00008'))
                    near(diag(tf), (one+min(ch, two))/4, Dec('.0005'))
                    if delta:
                        near(v/(n*theta*theta), one, Dec('.001'))
                    for z in [-2, 0, 1]:
                        t = tb*(1+z/l)
                        near(diag(t), (one+1/ch)/(two*(one+Dec(z).exp())),
                             Dec('.00011'))
                    print('delta %.6f     K=2 %.7f     F=2X %.7f     t*/t0 %.7f'
                          % (delta, diag(tb), diag(tf), tf/t0))


if __name__ == '__main__':
    circle()
    envelope()
    paired()
