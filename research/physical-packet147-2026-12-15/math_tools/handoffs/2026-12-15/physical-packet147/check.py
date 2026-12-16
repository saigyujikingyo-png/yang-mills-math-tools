"""Finite algebra and adversarial checks for PK1–20. Uses only the standard library."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import exp, fsum, log, prod
from pathlib import Path
from random import Random
import re

rng = Random(819147)


def near(x, y, err=2e-11):
    assert abs(x - y) <= err * max(1., abs(x), abs(y)), (x, y)


def table(d, alphabet=2):
    states = list(product(range(alphabet), repeat=d))
    a = [rng.randrange(1, 256) for _ in states]
    return {s: F(x, sum(a)) for s, x in zip(states, a)}


def marginals(p):
    @lru_cache(None)
    def marg(subset):
        counts = {}
        for x, wt in p.items():
            idx = tuple(x[i] for i in subset)
            counts[idx] = counts.get(idx, 0) + wt
        return counts

    def val(x, subset):
        key = tuple(sorted(set(subset)))
        return marg(key)[tuple(x[i] for i in key)]

    def ratio(x, i, j, c):
        assert not (set(i) & set(j) or set(i + j) & set(c))
        return val(x, i+j+c)*val(x, c)/(val(x, i+c)*val(x, j+c))

    return val, ratio


def logmarg(p):
    val, ratio = marginals(p)

    def info(x, i, j, c):
        return log(ratio(x, i, j, c))

    return val, info


def orders():
    rows = 0
    for q in range(2, 7):
        for _ in range(3):
            p = table(q+3)
            val, r = marginals(p)
            a, b = [q], [q+1]
            for h, l in combinations(range(q), 2):
                c = [j for j in range(q) if j != h and j != l]+[q+2]
                x, y = [h], [l]
                for s in p:
                    lhs = r(s, a+x, b+y, c)
                    assert lhs == r(s, a, b+y, c)*r(s, x, b, c+a)*r(s, x, y, c+a+b)
                    assert lhs == r(s, x, y, c)*r(s, a, y, c+x)*r(s, x, b, c+y)*r(s, a, b, c+x+y)
                    rows += 1
            for s in p:
                j = [q, q+1, q+2]
                direct = val(s, j)/p[s]
                chain = 1
                for i in range(q):
                    direct *= p[s]/val(s, [k for k in range(q+3) if k != i])
                    chain *= r(s, [i], list(range(i+1, q)), j+list(range(i)))
                assert direct == chain
    return rows


def signed():
    pts = (-100, -41, -40, -39, -17, -10, -1, 0, 1, 10, 16, 17, 39, 40, 41, 100)
    count = 0
    for d, e, f in product(pts, repeat=3):
        for y in combinations(pts, 3):
            real = d+sum(y)-e-f
            lower = (min(10, d)+sum(min(1, x) for x in y)-min(40, abs(e))
                     - min(40, abs(f))-max(0, -1-real))
            assert min(16, real) >= lower
            count += 1
    for k in range(1, 11):
        for _ in range(1000):
            vals = rng.choices(pts, k=k)
            assert sum(min(k, x) for x in vals) >= min(sum(vals), 1)-sum(max(0, -1-x) for x in vals)
    return count


def ker(table, positions):
    val, _ = marginals(table)
    return lambda s: table[s]/val(s, positions)


def stopping():
    # Two leaves plus revealed history. Either both, neither or one of them is protected.
    # Under nu, conditional independence fails. Under Qd, each released one has its own law.
    rows = 0
    broken = False
    wrong = False
    for _ in range(11):
        nu = table(7)
        val, r = marginals(nu)
        z, y, x = [0, 3, 6], [1, 4], [2, 5]
        f = table(5)
        phi_cond = ker(f, [0, 1, 2])
        for active in ((), (0,), (1,), (0, 1)):
            protected = sorted(set(range(2))-set(active))
            pay = [0, 0, 0]
            fv, _ = marginals(f)
            for s, mass in nu.items():
                t = tuple(s[j] for j in z+x)
                ph = phi_cond(t)
                ph_i = fv(t, [0, 1, 2]+[3+i for i in active])/fv(t, [0, 1, 2])
                truth = mass/val(s, z+y)
                slope = F(1)
                base = F(1)
                for i in active:
                    a, b, c = x[i], y[i], z[i]
                    slope *= val(s, [a, b, c])/val(s, [b, c])
                    base *= val(s, [a, c])/val(s, [c])
                U = slope*ph/ph_i/truth
                V = ph_i/base
                want = prod(r(s, [x[i]], [y[i]], [z[i]]) for i in active)
                assert U*V == want*ph/truth
                # Each single is reweighted by its own report Z only. Z1 and Z2 may be dependent.
                ref = val(s, z+[x[i] for i in protected]+[y[i] for i in protected])
                for i in active:
                    ref *= val(s, [x[i], y[i], z[i]])/val(s, [z[i]])
                pay[0] += mass*U
                pay[1] += ref*V
                pay[2] += ref*U*V
                if active == (0, 1):
                    broken |= (truth != slope)
                rows += 1
            assert pay[:2] == [1, 1]
            wrong |= pay[2] > 1
    assert broken and wrong
    return rows

def mixture():
    # Mixed, arbitrarily correlated two-valued wall, many nonuniform mixtures.
    checks = 0
    for q in range(2, 9):
        a = 1-1/q
        for step in range(12):
            r = 1+step % 4
            p = {x: float(u) for x, u in table(q+1).items()}
            m, info = logmarg(p)
            scores = {}
            for x, wt in p.items():
                direct = log(m(x, [q])/wt)
                for j in range(q):
                    direct += log(wt/m(x, [i for i in range(q+1) if i != j]))
                chain = fsum(info(x, [j], list(range(j+1, q)), [q]+list(range(j))) for j in range(q-1))
                near(direct, chain)
                split = fsum(info(x, [j], [q-1], [i for i in range(q+1) if i not in (j, q-1)])
                             + info(x, [j], list(range(j+1, q-1)), [q]+list(range(j)))
                             for j in range(q-1))
                near(chain, split)
                scores[x] = direct
            b = {}
            y = {}
            rate = []
            for w in range(2):
                v = [rng.random() for _ in range(r)]
                v = [z/sum(v) for z in v]
                rate.append(q*log(fsum(z**a for z in v)))
                mtx = [[rng.random() for _ in range(q)] for _ in range(r)]
                for x in p:
                    if x[-1] != w:
                        continue
                    pieces = [u*prod((prob if x[j] else 1-prob) for j, prob in enumerate(row))
                              for u, row in zip(v, mtx)]
                    b[x] = (1+w)/3*fsum(pieces)
                    y[x] = (1+w)/3*fsum((-1)**j*u for j, u in enumerate(pieces))
            near(fsum(b.values()), 1.)
            c = fsum(min(wt, b[x]) for x, wt in p.items())
            mean = fsum(min(wt, b[x])*scores[x] for x, wt in p.items())/c
            assert mean <= log(r)-q*log(c)+2e-12
            pk17 = fsum(wt**(1/q)*b[x]**a*exp((scores[x]-rate[x[-1]])/q) for x, wt in p.items())
            pk19 = fsum(wt**(1/q)*abs(y[x])**a*exp(scores[x]/q) for x, wt in p.items())
            assert pk17 <= 1+2e-12 and pk19 <= r**(1/q)+2e-12
            checks += len(p)
    return checks


def parity():
    checks = 0
    for m in (2, 4, 8):
        for q in range(2, 8):
            if m**q > 100000:
                break
            for z in product(range(m), repeat=q):
                target = 1
                for v in z:
                    target ^= v
                pieces = sum(prod((-1)**((i & v).bit_count()) for v in z+(1,)) for i in range(m))
                assert pieces == m*(target == 0)
                checks += 1
            for ep in (0, .0001, .07, .9, 1):
                probs = [ep/m+int(i == 0)*(1-ep) for i in range(m)]
                single = log(m)+fsum(x*log(x) for x in probs if x)
                joint_ent = (q-1)*log(m)-fsum(x*log(x) for x in probs if x)
                d = joint_ent+q*fsum(x*log(x) for x in probs if x)
                near(d, (q-1)*single)
                # Uniform proposal b, all terms combine to exactly one, even at zero noise.
                lhs = sum((m*x)**(1/q)/m*(m*x)**((q-1)/q) for x in probs)
                near(lhs, 1.)
    return checks


def coverage():
    source = Path(__file__).with_name("README.md").read_text()
    assert set(map(int, re.findall(r"\\tag\{PK(\d+)\}", source))) >= set(range(1, 21))
    for rel in re.findall(r"\]\((\.\.[^)#]+)", source):
        assert (Path(__file__).parent/rel).is_file(), rel
    assert 'prod_{j=1}^q p_\\nu(\\mathbf Z_j\\mid\\mathbf Z_{-j},W)}' in source
    assert 'r(W)+q\\log(1/c)' in source


if __name__ == "__main__":
    coverage()
    for test in (orders, signed, stopping, mixture, parity):
        print(test.__name__, test())
