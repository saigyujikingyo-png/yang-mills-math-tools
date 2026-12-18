"""Deterministic FF checks. Uses installed NumPy and, with --lean, compiled Mathlib."""
import argparse
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(18712018)


def close(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def docs():
    md = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{FF(\d+)\}", md)
    assert tags == [str(i) for i in range(1, 41)], tags
    for l, r in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        assert md.count(l) == md.count(r), (l, md.count(l), md.count(r))
    for expr in re.findall(r"\\\[(.*?)\\\]", md, re.S):
        assert expr.count("{") == expr.count("}")
        stack = []
        for op, env in re.findall(r"\\(begin|end)\{([^}]+)\}", expr):
            if op == "begin":
                stack.append(env)
            else:
                assert stack.pop() == env
        assert not stack
    local = set(re.findall(r"\]\(([^)]+)\)", md))
    for p in local:
        assert (HERE / p).is_file(), p
    count = len(re.findall(r"^theorem (\w+)", (HERE / "Audit.lean").read_text(), re.M))
    assert f"核验 {count} 条" in md
    print(f"README       {len(tags)} displays, {len(local)} local links OK")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert any(p.parts[-5] == "mathlib" for p in libs), libs
    path = HERE / "Audit.lean"
    body = path.read_text()
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide)\b", body)
    names = re.findall(r"^theorem (\w+)", body, re.M)
    assert len(set(names)) == len(names)
    assert names == re.findall(r"^#print axioms (\w+)", body, re.M)
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    axs = re.findall(r"'Facet187\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axs += [(name, "") for name in re.findall(
        r"'Facet187\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in axs) == sorted(names), proc.stdout
    for name, dep in axs:
        assert not dep or set(dep.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, name
    print(f"Lean         {len(names)} theorems, standard axioms only, {release} OK")



def prob(values):
    mass = sum(values)
    return [x/mass for x in values]


def rational_row(n):
    return prob([F(int(u)) for u in RNG.integers(1, 30, size=n)])


def risk(p, q, b):
    return sum(min(x, b*y) for x, y in zip(p, q))


def tv(p, q):
    return sum(abs(x-y) for x, y in zip(p, q))/2


def binary():
    count = 0
    for _ in range(48):
        n = int(RNG.integers(2, 9))
        p, q = rational_row(n), rational_row(n)
        assert risk(p, q, 1) == 1-tv(p, q)
        for b in [F(1, 3), F(1), F(7, 2)]:
            opt = min(sum((p[i] if bit else b*q[i]) for i, bit in enumerate(bits))
                      for bits in product([False, True], repeat=n))
            assert opt == risk(p, q, b)
            soft = sum(x*b*y/(x+b*y) for x, y in zip(p, q))
            assert opt/2 <= soft <= opt and b*risk(q, p, 1/b) == opt
            assert sum(y*b*x/(b*x+y) for x, y in zip(p, q)) == b*sum(
                x*y/(b*x+y) for x, y in zip(p, q))
            for c in [F(1, 10), F(1), F(2), F(32)]:
                assert risk(p, q, c) <= max(1, c/b)*opt
            k, X = F(int(RNG.integers(1, 81))), F(81)
            D = [i for i in range(n) if q[i]*X >= k*p[i]]
            err0, err1 = sum((p[i] for i in D), F()), sum(
                (q[i] for i in range(n) if i not in D), F())
            assert k*err0+X*err1 == k*risk(p, q, X/k)
            for s in (0., .1, .5, .95, 1.):
                aff = sum(float(x)**(1-s)*float(y)**s for x, y in zip(p, q))
                assert aff <= float(err0)**(1-s)+float(err1)**s+1.e-13
            count += 1
    for n in range(2, 34):
        a = F(1, n)
        for err in [a, a*a]:
            # A positive joint table whose row marginal is truly uniform.
            rows = [[1-err if i == j else err/(n-1) for i in range(n)]
                    for j in range(n)]
            assert all(sum(row) == 1 for row in rows)
            assert all(sum(row[i] for row in rows) == 1 for i in range(n))
            assert risk([a]*n, rows[0], 1) == a+err
            assert risk([a]*n, rows[0], n) == (2*a if err == a*a else 1)
    print(f"FF1–4/17/32  {count} optimal risks by enumeration, 64 positive tables OK")


def windows():
    triples = 0
    charged = 0
    # Five retained names on a line, two sparse names, one null output.
    n, good = 7, 5
    bot = n
    rows = [F(1, 8), F(7, 50), F(4, 25), F(3, 10), F(8, 25),
            F(9, 20), F(18, 25)]
    vals = [[x, 1-x] for x in rows]
    dist = [[tv(u, v) for u in vals] for v in vals]
    for delta, cut in product([F(1, 60), F(1, 30), F(1, 20)], [F(1, 4), F(1, 2)]):
        p = rational_row(n)
        nu = [sum(p[i]*vals[i][j] for i in range(n)) for j in range(2)]
        mass = lambda i, d: sum(p[j] for j in range(n) if dist[i][j] <= d)
        near = lambda i, j, d: j != bot and dist[i][j] <= d
        for i in range(n):
            w = mass(i, 6*delta)
            err = sum(vals[i][j] for j in range(2) if w*vals[i][j] > 2*nu[j])
            assert err <= 12*delta
            assert sum(p[j]/mass(j, 6*delta) for j in range(n)
                       if dist[j][i] <= 3*delta) <= 1
        support = (*range(good), bot)
        xi = {j: [dict(zip(support, rational_row(len(support)))) for _ in range(3)]
              for j in range(good, n)}
        def c(j, a, v, d):
            return sum(xi[j][a][z] for z in support if near(v, z, d))
        cost = [sum(p[j]*(c(j, 1, i, 3*delta)+c(j, 2, i, 3*delta))/cut
                    for j in xi) for i in range(n)]
        assert sum(p[i]*cost[i]/mass(i, 6*delta) for i in range(n)) <= 2*sum(p[good:])/cut
        errors = {j: F() for j in xi}
        for x, y, z in product(support, repeat=3):
            agree = (x != bot and near(x, y, 2*delta) and near(x, z, 2*delta))
            acc = sum(p[i] for i in range(good) if all(near(i, v, delta)
                                                         for v in (x, y, z)))
            for j in xi:
                if agree and c(j, 1, x, 2*delta) <= cut and c(j, 2, x, 2*delta) <= cut:
                    errors[j] += xi[j][0][x]*xi[j][1][y]*xi[j][2][z]
                else:
                    acc += p[j]
            for i in range(good):
                if all(near(i, v, delta) for v in (x, y, z)):
                    assert agree and acc <= mass(i, delta)+cost[i]
            triples += 1
        assert sum(p[j]*errors[j] for j in xi) <= sum(p[good:])*cut**2
        charged += int(any(errors.values()))
    assert charged >= 1
    print(f"FF7–13       {triples} vote triples, small-ball costs and three-window rule OK")


def normalize(a, axis=None):
    return a/a.sum(axis=axis, keepdims=True)


def private_kernels():
    # Q = Q(m,z,y) K(z'|m,z) H(y'|m,y). P need not share those kernels.
    # Keep the actual private z' from the root and regenerate y' only under H.
    for _ in range(64):
        joint = normalize(RNG.random((2, 4, 3)))
        left = normalize(RNG.random((2, 4, 2)), -1)
        right = normalize(RNG.random((2, 3, 3)), -1)
        Q = joint[:, :, :, None, None]*left[:, :, None, :, None]*right[:, None, :, None, :]
        P = normalize(Q*(.05+RNG.random(Q.shape)))
        P = .49*P+.51*Q if (P/Q).max() <= 3 else normalize(Q*(1+RNG.random(Q.shape)))
        assert np.max(P/Q) <= 2
        reject = RNG.random(Q.shape) < .47
        mP, mQ = P.sum((1, 2, 3, 4)), Q.sum((1, 2, 3, 4))
        zP, zQ = P.sum((2, 3, 4)), Q.sum((2, 3, 4))
        aP = P.sum((1, 3, 4))/mP[:, None]
        aQ = Q.sum((1, 3, 4))/mQ[:, None]
        rP = P.sum((3, 4))/zP[:, :, None]
        rQ = Q.sum((3, 4))/zQ[:, :, None]
        fake0 = aP[:, None, :, None, None]*right[:, None, :, None, :]
        base0 = aQ[:, None, :, None, None]*right[:, None, :, None, :]
        fake1 = rP[:, :, :, None, None]*right[:, None, :, None, :]
        base1 = rQ[:, :, :, None, None]*right[:, None, :, None, :]
        hm, hz = mP/mQ, zP/zQ
        assert np.all(fake0*hm[:, None, None, None, None] <= 2*base0+1.e-15)
        assert np.all(fake1*hz[:, :, None, None, None] <= 2*base1+1.e-15)
        e = (base1*reject).sum((2, 4))
        b = (base0*(~reject)).sum((2, 4))
        close(np.sum(e*Q.sum((2, 4))), Q[reject].sum())
        assert np.sum(e*P.sum((2, 4))) <= 2*Q[reject].sum()+1.e-13
        for weight in (.03, 1., 7., 100.):
            A = np.minimum(aP[:, None, :], weight*rP).sum(-1)
            assert np.all(A[:, :, None] <= 2*b/hm[:, None, None]+2*weight*e/hz[:, :, None]+1.e-13)
        # One-candidate posterior division in the second chamber.
        law = normalize(RNG.random((3, 5, 4)))
        py = normalize(law, -1)
        guesses = RNG.integers(4, size=(3, 5, 6))
        s = normalize(RNG.random((3, 6)), -1)
        hit = np.einsum('mvry,mr->mvy', guesses[..., None] == np.arange(4), s)
        close((law*hit/py).sum(), 1.)
    for _ in range(120):
        p = normalize(RNG.random(9)**4)
        m = normalize(RNG.random(9))*RNG.random()
        h = p*(1+m.sum())/(p+m)
        for eta in (.25, .1, .03):
            assert p[h < eta].sum() <= 2*eta*np.maximum(m-p, 0.).sum()+1.e-14
    print("FF14–20      64 two-sided private extensions, 360 seam cuts OK")


def normal_cdf(x):
    return math.erfc(-x/math.sqrt(2))/2


def gauss(T, a):
    if T == 0.:
        return math.exp(min(0., a))
    return normal_cdf((a-T)/math.sqrt(2*T))+math.exp(a)*normal_cdf(-(a+T)/math.sqrt(2*T))


def bridge():
    # Compare the Gaussian formula to integration under the negative drift.
    nodes, wts = np.polynomial.legendre.leggauss(150)
    def integral(f, l, r):
        x = (r-l)*nodes/2+(l+r)/2
        return np.dot(wts, f(x))*(r-l)/2
    def density(x, t):
        return np.exp(-(x+t)**2/(4*t))/math.sqrt(4*math.pi*t)
    for T, a in product((.125, .5, 1., 4., 10., 20.), (-2., -.25, .5, 1.5, 4.)):
        f = lambda x: density(x, T)*np.exp(np.minimum(0, a+x))
        h = 16*math.sqrt(2*T)+T+abs(a)
        value = integral(f, -h, -a)+integral(f, -a, h)
        close(value, gauss(T, a))
        step = 1.e-5
        drift = (math.log(gauss(T, a+step))-math.log(gauss(T, a-step)))/(2*step)
        tangent = math.exp(a)*normal_cdf(-(a+T)/math.sqrt(2*T))/value
        assert 0 < tangent < 1
        close(drift, tangent, 5.e-9)

    # C stops at t if |L_t|>h, otherwise at t+2u. The cap T=t+u
    # lies between them. Average the remaining increments analytically.
    for t, u, h, a in product((.15, .8), (.3, 1.7), (.5, 1., 2.5), (-.4, .2, 1.)):
        def future(x, dt):
            return density(x, t)*np.array([gauss(dt, a+z) for z in x])
        def part(dt):
            return integral(lambda x: future(x, dt), -h, h)
        # On an early stop, the actual terminal risk is evaluated at t.
        early = gauss(t, a)-integral(lambda x: future(x, 0.), -h, min(h, max(-h, -a)))-integral(
            lambda x: future(x, 0.), min(h, max(-h, -a)), h)
        B = gauss(t+u, a)
        A, stopped = early+part(2*u), early+part(u)
        tilted_early = (B-part(u))/B
        # Independent evaluation via the two exterior integrals.
        n = 18*math.sqrt(2*t)+t+h
        tail = integral(lambda x: future(x, u), -n, -h)+integral(lambda x: future(x, u), h, n)
        close(tail, B*tilted_early)
        close(A+B-stopped-part(2*u), tail)
        assert max(A, B) <= stopped+2.e-12 and stopped <= A+B+2.e-12
        assert 0 <= tilted_early <= 1 and tilted_early <= A/B+1.e-12

    c, d = 1.5+math.sqrt(2), 3*math.sqrt(2)-4
    close((c-.5)**2/(4*c), .5)
    close((1-.25/(c*c))/4, d)
    close(.5/d, 1+.75*math.sqrt(2))
    const = math.sqrt(c/math.pi)*(1/(c-.5)+1/(c+.5))
    for shift in (-1., 0., 1.):
        ratios = []
        for ell in (64., 128., 256., 512.):
            T = c*ell-.5/d*math.log(ell)+shift
            scaled = math.exp(ell/2)*gauss(T, ell/2)
            ratios.append(scaled/(const*math.exp(-d*shift)))
        assert abs(ratios[-1]-1) < .006 and abs(ratios[-1]-1) < abs(ratios[0]-1)
    print(f"FF21–30      30 Gaussian integrals, 36 stopped risks, 12 critical horizons, K={const:.12f} OK")


def approximation():
    for _ in range(60):
        a, b = normalize(RNG.random((2, 2, 3, 6)), (1, 2, 3))
        b[b < .012] = 0.
        b = normalize(b)
        eps = abs(a-b).sum()/2
        def norm_or_uniform(x):
            den = x.sum(-1, keepdims=True)
            return np.divide(x, den, out=np.full_like(x, 1/x.shape[-1]), where=den > 0)
        def A(j, v):
            p0 = norm_or_uniform(j.sum(1))
            p1 = norm_or_uniform(j)
            return np.minimum(p0[:, None, :], v*p1).sum(-1)
        for weight in (.25, 1., 4., 16.):
            assert (abs(A(a, weight)-A(b, weight))*a.sum(-1)).sum() <= 2*(1+weight)*eps
    print("FF31         240 joint-table error inequalities with empty cells OK")

def check_controls():
    v1, v3 = (1/math.tanh(math.pi*j/32) for j in (1, 3))
    for j in (1, 3):
        assert 0 < (4*v1*v3/(v1+v3)**2)**j < 1.
    assert F(2**6, 3**3) == F(64, 27)
    for x in (1., 10., 100., 1000.):
        a = x/100000.
        E = 2*math.asinh(math.sin(math.pi*a/x))/a
        close(x*E, 2*math.pi, 1.e-9)
        assert 2*x*E < 32.
        if x > 100.:
            assert E < .01
    for i, j in product(range(1, 6), repeat=2):
        p, q, r, s = i, j, F(1), F(i+j, i+j+1)
        K = lambda t: p*r**t+q*s**t
        assert K(1)*K(3)-K(2)**2 == p*q*r*s*(r-s)**2 > 0
    assert 2-40*F(1, 20) == 0
    for n in range(4, 29):
        L = 2**n
        assert 4*math.sin(math.pi/L)**2*math.log(L) < 1 and 16/L <= 1
    close(8*math.sin(math.pi/4)**2, 4.)
    print("Controls     U(1), Maxwell both orders, BZ, N=4, Ising, bare UV arithmetic OK")


def observable_split():
    def balance(q, p, l):
        return max(1., p@np.minimum(q, X*l))
    for _ in range(96):
        X = float(RNG.integers(12, 300))
        p, h, v, f = normalize(RNG.random((4, 13))**5, -1)
        l, r = h/p, f/v
        left = lambda q: balance(q, p, l)
        right = lambda q: balance(X/q, v, r)
        lo, hi = 0., math.log(X)
        for _ in range(64):
            mid = (lo+hi)/2
            if left(math.exp(mid)) >= right(math.exp(mid)):
                hi = mid
            else:
                lo = mid
        q = math.exp(hi)
        val = left(q)
        close(val, right(q))
        for mass0, mass1, ratio, alloc in [(p, h, l, q), (v, f, r, X/q)]:
            for scale in (.001, .006, .07, .3, .8, 1.):
                assert mass0[ratio > 1/(X*scale)].sum() <= val*(1/alloc+scale)+1.e-12
                assert mass1[ratio < alloc*scale].sum() <= val*(1/X+scale)+1.e-12
        for test in np.geomspace(1., X, 32):
            assert min(left(test), right(test)) <= val+1.e-11
            assert max(left(test), right(test)) >= val-1.e-11
            assert max(left(test), right(test)) <= max(test/q, q/test)*val+1.e-11
        assert X*(p@np.minimum(1., l))*(v@np.minimum(1., r)) <= val*val+1.e-11
    for ell in (64., 128., 256., 512.):
        for shift in (-2., 0., 2.):
            T = 4*ell-2*math.log(ell)+shift
            val = math.exp(ell)*gauss(T, 0.)
            assert abs(val*math.sqrt(math.pi)*math.exp(shift/4)-1.) < .02
            for z in (.2, .7, .9, 1.):
                assert math.exp(z*ell)*gauss(T, (1-z)*ell) <= val+1.e-12
    print("FF33–38      96 balancing points, 3072 comparisons, 12 horizons, 2304 tails OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true", help="check Lean and the full list of axioms")
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions must be enabled")
    docs()
    binary()
    windows()
    private_kernels()
    bridge()
    approximation()
    observable_split()
    check_controls()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
