#!/usr/bin/env python3
"""Independent finite checks for NF. Standard library, no chain sampling."""
from fractions import Fraction as F
from itertools import product
from math import log, sqrt, tanh, exp, sin, cos, pi, asinh, prod
from pathlib import Path
from random import Random
import argparse
import os
import re
import subprocess

HERE = Path(__file__).resolve().parent
rng = Random(1912203)


def norm(v):
    t = sum(v)
    return tuple(x/t for x in v)


def law(n):
    v = [rng.randrange(1, 40) for _ in range(n)]
    return tuple(F(x, sum(v)) for x in v)


def tv(p, q):
    return sum(abs(x-y) for x, y in zip(p, q))/2


def mixture(weights, rows):
    return tuple(sum(x*y for x, y in zip(weights, col)) for col in zip(*rows))


def kl(p, q):
    return sum(float(x)*log(float(x/y)) for x, y in zip(p, q) if x)


def marginal(row, words, l, n):
    return tuple(sum(p for w, p in zip(words, row) if w[l] == a) for a in range(n))


def js(p):
    return kl(p, [(x+y)/2 for x, y in zip(p, p[::-1])])


def prediction():
    # A row has correlated cells and a nontrivial orbit. No iid substitution
    # inside a row. The predictor changes after observing a partial row.
    n, m = 3, 2
    words = tuple(product(range(n), repeat=m))
    pri = [.16, .16, .34, .34]
    R = 0
    worst = 0.
    for _ in range(8):
        init = [norm([rng.random() for _ in words]) for _ in range(2)]
        rows = [x for r in init for x in (r, r[::-1])]
        mar = [[marginal(r, words, l, n) for r in rows] for l in range(m)]
        E = sum(pri[i]*tv(r, [prod(mar[0][i][a] for a in w) for w in words])
                for i, r in enumerate(rows))
        I = 0.
        for j in range(3):
            for l in range(m):
                loss, info, good, pred, change, probe = [0.]*6
                for path in product(range(len(words)), repeat=j):
                    for prefix in product(range(n), repeat=l):
                        raw = [[sum(p for w, p in zip(words, r)
                                    if w[:l] == prefix and w[l] == a) for a in range(n)]
                               for r in rows]
                        post0 = [p*prod(r[z] for z in path)*sum(v)
                                 for p, r, v in zip(pri, rows, raw)]
                        mass, post = sum(post0), norm(post0)
                        cond = [norm(v) for v in raw]
                        mix = mixture(post, cond)
                        alt = mixture(post, mar[l])
                        orbit = lambda v: ((v[0]+v[2]), v[1])
                        for w, q in zip(post0, cond):
                            info += w*kl(q, mix)
                            loss += w*(kl(q, mix)-kl(orbit(q), orbit(mix)))
                            good += w*js(q)
                        pred += mass*js(mix)
                        change += mass*tv(mix, alt)
                        event = [x > y for x, y in zip(alt, alt[::-1])]
                        alt_r = tv(alt, alt[::-1])
                        f = [sum((x-y)*z for x, y, z in zip(v, v[::-1], event))
                             for v in mar[l]]
                        probe += mass*alt_r**2
                        assert mass*alt_r**2 <= sum(a*x*x for a, x in zip(post0, f))+1.e-14
                        R += 1
                worst = max(worst, abs(loss-(good-pred)))
                assert good+1.e-13 >= sum(p*js(r) for p, r in zip(pri, mar[l]))
                assert change <= 3*E+1.e-13
                assert pred <= log(2)*(sqrt(probe)+2*change)+1.e-13
                I += info
        assert I <= -sum(x*log(x) for x in pri)+1.e-12
    assert worst < 5.e-13
    print("NF8–10    ", R, "posterior prefixes, JS error", worst)


def event_kernels():
    # Positive exact rational tables. Wall D=(c,v), simultaneous center flip.
    # The auxiliary prefix comes from i even in the negative experiment.
    count = masks = 0
    nonprod = cross = False
    for m in (2, 3):
        words = tuple(product(range(2), repeat=m))
        d = range(4)
        for run in range(6):
            init = [law(4), law(4)]
            Q = tuple(x for r in init for x in (r, r[::-1]))
            k0, k1 = law(len(words)), law(len(words))
            K = [k0, k1, k1[::-1], k0[::-1]]
            piw = (F(1, 6), F(1, 6), F(1, 3), F(1, 3))
            nu = [mixture(q, K) for q in Q]
            sig = [marginal(r, words, 0, 2) for r in nu]
            km = [[marginal(r, words, l, 2) for r in K] for l in range(m)]
            # All subset likelihood identities with the true joint denominator.
            for i in range(4):
                for z in d:
                    for mask in product(range(2), repeat=m):
                        u = [prod((km[l][z] if use else sig[i])[w[l]]
                                  for l, use in enumerate(mask)) for w in words]
                        assert sum(u) == 1
                        assert sum(p*(x/p) for x, p in zip(u, K[z])) == 1
                        if all(mask) and tv(u, K[z]) > F(1, 30):
                            nonprod = True
                        masks += 1
            for h in range(len(words)):
                prior = [p*v[h] for p, v in zip(piw, nu)]
                post = norm(prior)
                q = []
                for c in range(2):
                    masses = [sum(p*r[z] for p, r in zip(post, Q)) if z//2 == c else 0
                              for z in d]
                    q.append(mixture(norm(masses), K))
                A = [[k <= F(1+run%3, 2)*b for k, b in zip(K[z], q[z//2])] for z in d]
                sub = [[p*a for p, a in zip(row, ev)] for row, ev in zip(K, A)]
                gram = [[sum(prior[i]*(Q[i][z]-Q[i^1][z])*(Q[i][y]-Q[i^1][y])
                             for i in range(4)) for y in d] for z in d]
                for l in range(m):
                    b = [marginal(r, words, l, 2) for r in sub]
                    hit = sum(gram[z][y]*sum(min(x, t) for x, t in zip(b[z], b[y]))
                              for z, y in product(d, repeat=2))
                    direct = 0
                    for i in range(4):
                        diff = [x-y for x, y in zip(Q[i], Q[i^1])]
                        layer = 0
                        for a in range(2):
                            ts = sorted(set([0]+[r[a] for r in b]))
                            layer += sum((v-u)*sum(w for r, w in zip(b, diff)
                                                   if r[a] > u)**2 for u, v in zip(ts, ts[1:]))
                        direct += prior[i]*layer
                        sign = tuple((x > y)-(x < y) for x, y in zip(sig[i], sig[i^1]))
                        bias = sum(w*sum(f*x for f, x in zip(sign, s)) for w, s in zip(diff, b))
                        if prior[i] != prior[i^1] and bias != 0:
                            cross = True
                        for L in (F(1, 3), F(2, 3), F(1), F(5, 3)):
                            tail = sum(Q[j][z]*b[z][a] for j in (i, i^1) for z in d
                                       for a in range(2) if km[l][z][a] > L*sig[j][a])
                            assert max(abs(bias)-tail, 0)**2 <= 2*L*layer
                            count += 1
                    assert direct == hit and 0 <= hit <= sum(abs(t) for r in gram for t in r)
    assert nonprod and cross
    print("NF13–19   ", count, "asymmetric subkernel bounds,", masks, "subset identities")


def collision():
    # Exact L1 conditional on revealed indices, summing out all independent
    # pads. The signs at a repeated index must be kept identical.
    total = 0
    for n, m, j in ((2, 1, 4), (3, 1, 3), (2, 2, 1), (3, 2, 1), (2, 2, 2)):
        labels = list(product((-1, 1), repeat=n))
        cost = F(0)
        for idx in product(range(n), repeat=m*(j+2)):
            d = {}
            for label in labels:
                record = tuple(label[x] for x in idx)
                for b, c in product((-1, 1), repeat=2):
                    obs = record[:-2*m]+tuple(b*t for t in record[-2*m:-m])+tuple(c*t for t in record[-m:])
                    d[obs] = d.get(obs, 0)+b*c
            value = F(sum(abs(x) for x in d.values()), len(labels))
            clash = set(idx[-2*m:-m]) & set(idx[:-2*m]+idx[-m:])
            assert value <= (4 if clash else 0)
            cost += value
            total += 1
        assert F(n, m*m)*cost/n**(m*(j+2)) <= 4*(j+1)
    for n in (4, 11, 29):
        for delta in (F(1, 4), F(2, 3), F(4, 5)):
            p = [1-delta]+[delta/n]*n+[F(0)]*n
            q = [1-delta]+[F(0)]*n+[delta/n]*n
            assert tv(p, q) == delta
            D = len(p)
            for c in range(D):
                assert sum(p[(c+j)%D]/D for j in range(D)) == F(1, D)
    print("NF27–28   ", total, "conditional index tables and exact erasure checks")


def bounds():
    count = 0
    for n in range(2, 90):
        d = F(1, 256)
        assert 2*d/(4*n) < d/n-d/(4*n)
        for p in range(1, n+1):
            t = F(p, n)
            e = t/12
            assert (1-e)*(t-2*e)-(t-7*e/2) >= e/2
            assert (1-e)*t-(t-2*e)-e/2 >= e/2
            assert t*e <= e
            if 2*p <= n:
                assert F(n, 6*p) <= F(n//p, 3)
            count += 1
    v = [1/tanh(pi*j/32) for j in (1, 3)]
    for r in (1, 3):
        assert (4*v[0]*v[1]/sum(v)**2)**r < 1
    def mode(n, M):
        d = 4*sin(pi/M)**2
        R = 2/d/sum((1+cos(pi*j/2))/(d+4*sin(pi*j/n)**2) for j in range(n))
        return 2*n*asinh(sin(pi/M)), R
    for n in (32, 128, 512, 2048):
        y, r = mode(n, n)
        assert y < 2*pi and r <= 2/3+1.e-14
    assert 2*pi-y < 1.e-5 and 4*pi < 32
    y, r = mode(32, 2**20)
    assert y < 2.e-4 and r > .999999
    assert (F(4, 3))**3 == F(64, 27) and 2-40*F(1, 20) == 0
    assert tanh(1)**120 < 1.e-12 and 4*sin(pi/8192)**2*log(8192) < .00001
    for s in (1, 2, 4):
        u, w = .2, .8
        a, b = 2*exp(-s*u), 3*exp(-s*w)
        assert abs((a+b)*(a*u*u+b*w*w)-(a*u+b*w)**2-a*b*(u-w)**2) < 1.e-13
    shells = 0
    for qt, qx in product((0, 1/128, 1/512), (1/128, 1/32)):
        for scale in (64, 1024, 4096, 16384):
            length = lambda u: u**3*(qt+1/u)*(qx+1/u)
            old = length(scale)
            charge = 0
            u = scale
            while u >= 1:
                charge += length(u)
                assert abs(length(u) - (u+u**2*(qt+qx)+u**3*qt*qx)) <= 1.e-11*length(u)
                assert length(u/4**(1/3)) <= length(u)/4**(1/3)+1.e-12*length(u)
                u /= 4**(1/3)
                shells += 1
            assert charge <= old/(1-4**(-1/3))+1.e-10*old
    print("NF5–26    ", count, "exact margins, floor and controls,", shells, "shell checks")


def audit():
    text = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NF(\d+)\}", text)
    assert [int(t) for t in tags] == list(range(1, 30))
    links = re.findall(r"\]\(([^)]+)\)", text)
    assert all((HERE/p).is_file() for p in links)
    assert text.count(r"\[") == text.count(r"\]") == len(tags)+3
    assert text.count(r"\(") == text.count(r"\)")
    src = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names == re.findall(r"^#print axioms (\w+)", src, re.M)
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|opaque)\b", src)
    print("Audit     ", len(tags), "numbered displays,", len(links), "links,", len(names), "statements")
    return names


def lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in libs)
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    result = subprocess.run(["elan", "run", tc, "lean", "-j1", "-DwarningAsError=true", "Audit.lean"],
                            cwd=HERE, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
    result.check_returncode()
    deps = re.findall(r"'Facade191\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((n, "") for n in re.findall(r"'Facade191\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(n for n, _ in deps) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in deps) and "warning:" not in result.stdout
    print("Lean       4.32.0, standard axioms only, zero warnings")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = audit()
    prediction()
    event_kernels()
    collision()
    bounds()
    if args.lean:
        lean(names)

