"""Deterministic DT checks. No data reads except this document and the existing Lean cache."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, permutations
from math import prod, isqrt, cos, exp, sin, asinh, pi, sqrt, log
from pathlib import Path
import os
import re
import subprocess
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
BIT = (0, 1)


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs
    src = HERE / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(src)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(result.stdout, end="")
    result.check_returncode()
    deps = re.findall(r"'Ribbon207\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((n, "") for n in re.findall(
        r"'Ribbon207\.(\w+)' does not depend on any axioms", result.stdout))
    text = src.read_text()
    expected = re.findall(r"^theorem (\w+)", text, re.M)
    printed = re.findall(r"^#print axioms (\w+)", text, re.M)
    assert len(deps) == len(set(expected)) == 39
    assert sorted(n for n, _ in deps) == sorted(expected) == sorted(printed)
    assert not re.search(r"\b(?:sorry|admit|axiom)\b", text)
    assert all(not d or set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in deps)
    print("Lean declarations and axiom lists", len(deps))


def document():
    doc = (HERE / "README.md").read_text()
    eqs = re.findall(r"\\tag\{DT(\d+[a-z]?)\}", doc)
    assert eqs == list(map(str, range(1, 18)))+["17a"]+list(map(str, range(18, 34))), eqs
    for a, b in ((r'\[', r'\]'), (r'\(', r'\)'), (r'\begin{split}', r'\end{split}'),
                 (r'\begin{gathered}', r'\end{gathered}')):
        assert doc.count(a) == doc.count(b), (a, b)
    links = set(re.findall(r'\]\(([^)]+)\)', doc))
    assert all((HERE / path).is_file() for path in links)
    return len(eqs), len(links)


def close(a, b, tol=3.e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def le(a, b):
    assert np.all(a <= b+3.e-10*(1+abs(b))), (a, b)


def matrix(f):
    return np.array([[f(a, c) for c in BIT] for a in BIT], dtype=object)


def cyc(seq):
    return zip(seq, seq[1:]+seq[:1])


def trpow(a, n):
    return np.trace(np.linalg.matrix_power(a, n))


@lru_cache(None)
def vertical(u, v):
    # Two vertical steps on a circle of any circumference. Sum the intermediate
    # row by a two-state transfer along x, independently of the strip contraction.
    i, j, k, l = 1, 0, 0, 1
    for a, b in zip(u, v):
        x = 9**((a == 0)+(b == 0))
        y = 9**((a == 1)+(b == 1))
        i, j, k, l = (4*i+j)*x, (i+4*j)*y, (4*k+l)*x, (k+4*l)*y
    return (i+l)*2**sum(a == b for z in (u, v) for a, b in cyc(z))


def arm(u, v, a, c):
    # End columns carry half vertical bonds, bottom and top half horizontal.
    wall = 2**sum(z[i] == z[i+1] for z in (u, v) for i in BIT)
    wall *= 3**sum((z[0] == a)+(z[2] == c) for z in (u, v))
    return wall*sum(9**((u[1] == b)+(v[1] == b))*4**((a == b)+(c == b)) for b in BIT)


def strip_splice():
    # Ordinary anisotropic two-dimensional ferromagnet for the geometry only.
    words = tuple(product(BIT, repeat=3))
    transfer = tuple(product(BIT, repeat=2))
    x = np.array([[9**((a == b)+(c == d))*4**((a == c)+(b == d))
                   for c, d in transfer] for a, b in transfer], dtype=object)
    gap = x@x
    floor = {}
    for u in words:
        fixed = [2*u[1]+s for s in BIT]
        kernel = x[:, fixed]@x[fixed, :]
        index = [(2*u[0]+a, 2*u[2]+c) for a, c in product(BIT, repeat=2)]
        # Roots rounded upwards on a fixed dyadic grid, preserving the direction.
        scale = 2**40
        j = sum(kernel[a, c]*F(isqrt(gap[a, a]*gap[c, c]*scale**2)+1, scale)
                for a, c in index)
        l = sum(vertical(u+(s,), u+(s,)) for s in BIT)
        assert l == sum(kernel[a, c]*gap[c, a] for a, c in index) <= j
        floor[u] = j, l
    assert sum(j for j, _ in floor.values()) <= np.trace(gap)**2
    assert sum(l for _, l in floor.values()) == trpow(x, 4)
    count = checks = total = altered = 0
    for u, v in product(words, repeat=2):
        m = matrix(lambda a, c: arm(u, v, a, c))
        outside = matrix(lambda a, c: 0)
        for g, h in product(BIT, repeat=2):
            other = matrix(lambda a, c: arm((u[2], g, u[0]), (v[2], h, v[0]), c, a))
            up = vertical(u+(g,), v+(h,))
            assert up == (m*other).sum()
            outside += up*other
        j, l = floor[u]
        k, s = floor[v]
        z = int((outside*m).sum())
        total += z
        assert z == sum(vertical(u+(a,), v+(c,))**2 for a, c in product(BIT, repeat=2))
        for n in (2, 3, 4):
            sewn = 0
            for g in product(BIT, repeat=n):
                left = sum((u+(a,) for a in g), ())
                for h in product(BIT, repeat=n):
                    right = sum((v+(c,) for c in h), ())
                    sewn += vertical(left, right)*prod(vertical(u+(a,), v+(c,))
                                                       for a, c in zip(g, h))
                    count += 1
            direct = trpow(outside.T@m, n)
            assert direct == sewn and direct**2 <= (j*k*l*s)**n
            # A disconnected return would give exactly one after division.
            altered += int(direct != z**n)
            checks += 1
    states = tuple(product(BIT, repeat=4))
    row = np.array([[2**sum(a == b for w in (u, v) for a, b in cyc(w))
                     *9**sum(a == b for a, b in zip(u, v)) for v in states]
                    for u in states], dtype=object)
    assert np.min(np.linalg.eigvalsh(row.astype(float))) > 0
    assert total == trpow(row, 4)
    assert altered == checks
    return count, checks, altered, total


def matched_bases(rng):
    count = positive = 0
    for k, n in product((2, 3, 4, 5), (2, 3, 4)):
        for rep in range(9):
            x = [tuple(rng.integers(1, 13, size=3).tolist()) for _ in range(n)]
            p = [[F(a, sum(t)) for a in t] for t in x]
            alpha = sum(min(t) for t in zip(*p))
            retained = full = mixture = 0
            for a, b in product(range(3), repeat=2):
                weights = [t[a]*t[b] for t in p]
                mu = sum(weights)/n
                test = F((5*a+b+rep) % 7, 7)
                retained += test*min(weights)
                mixture += test*prod(weights)/(n**n*mu**(n-1))
                for rem in product(range(3), repeat=k-2):
                    full += test*min(d*prod(row[i] for i in rem) for d, row in zip(weights, p))
                    count += 1
            assert mixture*n <= retained <= alpha
            assert retained**(k-1) <= retained*alpha**(k-2) <= full
            positive += int(mixture > 0)
    return count, positive


def retained(rng):
    comparisons = assignments = 0
    for _ in range(12):
        a, b = (rng.integers(1, 17, size=(3, 3)).tolist() for _ in range(2))
        x, y = sum(map(sum, a)), sum(map(sum, b))
        loss = F(0)
        tv = F(0)
        for row, other in zip(a, b):
            u, v = F(sum(row), x), F(sum(other), y)
            p, q = [F(d, x) for d in row], [F(d, y) for d in other]
            joint = [min(t, z) for t, z in zip(p, q)]
            loss += u-sum(joint)
            tv += sum(abs(c-d) for c, d in zip(p, q))/2
            for n in (2, 3, 4):
                for ids in product(range(3), repeat=n):
                    kept = u*prod(joint[i]/u for i in ids)
                    ref = v*prod(q[i]/v for i in ids)
                    assert kept <= (v/u)**(n-1)*ref
                    comparisons += 1
        assert loss == tv
    for n in range(2, 8):
        r = rng.integers(1, 9, size=n).tolist()
        c = rng.integers(1, 12, size=n).tolist()
        m = [[r[i]*c[j]*(10 if i == j else 1) for j in range(n)] for i in range(n)]
        real = prod(m[i][i] for i in range(n))
        for perm in permutations(range(n)):
            wrong = sum(i != j for i, j in enumerate(perm))
            assert real == prod(m[i][j] for i, j in enumerate(perm))*10**wrong
            assignments += 1
    return comparisons, assignments


def cross_matrix(p, m, t):
    nu = p.sum(axis=0)
    h = m**t
    return (((p/h).T@h)/nu[:, None])*nu[None, :]


def scale_rows(b):
    # Independently compare positive iteration with the matrix eigenpair.
    values, basis = np.linalg.eig(b)
    j = np.argmax(abs(values))
    root = values[j].real
    v = (basis[:, j]/basis[0, j]).real
    assert np.min(v) > 0 and root > 0
    close(b@v, root*v)
    w = np.ones(len(b))
    for _ in range(70):
        w = b@w
        w /= w[0]
    close(w, v)
    return root, v


def cycles_and_predictors(rng):
    exact = moments = predictors = nonnormal = 0
    for n in (2, 3, 4, 5):
        for _ in range(18):
            main = rng.integers(1, 16, (n, n))
            outer = rng.integers(1, 24, (n, n))
            q = (main*outer).astype(float)
            q /= q.sum()
            m = main.astype(float)
            r = q*rng.uniform(.02, 2., size=(n, n))
            r /= r.sum()
            # True marginal change. A second-moment Cauchy, not iid on the two ends.
            l2 = np.sum(r**2/q)
            A = cross_matrix(q, m, 1.)
            B = cross_matrix(r, m, .5)
            C = cross_matrix(r, m, .25)
            if n <= 3:
                for length in (2, 3, 4):
                    s = 0
                    for pairs in product(tuple(product(range(n), repeat=2)), repeat=length):
                        s += prod(int(outer[a, b])*int(main[a, c])
                                  for (a, b), (_, c) in cyc(pairs))
                    assert s == trpow(outer.T.astype(object)@main.astype(object), length)
                    close(s/(int((outer*main).sum())**length), trpow(A, length))
                    exact += n**(2*length)
            _, w = scale_rows(B)
            rho, v = scale_rows(C)
            scaled = C*np.sqrt(w[None, :]/w[:, None])
            nu = r.sum(0)
            le((scaled**2/nu[None, :]).sum(1), B@w/w)
            nonnormal += int(np.linalg.norm(C.T@C-C@C.T) > 1.e-7)
            tilt = m**.25*v[None, :]
            odds = tilt/(tilt@nu)[:, None]
            close(odds@nu, np.ones(n))
            close((r/odds).sum(0)/nu, C@v/v)
            close(C@v/v, rho)
            shifted = m*rng.uniform(.1, 4., size=(1, n))*rng.uniform(.2, 3., size=(n, 1))
            e = cross_matrix(r, shifted, .25)
            _, updated = scale_rows(e)
            new_tilt = shifted**.25*updated[None, :]
            close(odds, new_tilt/(new_tilt@nu)[:, None])
            for length in range(2, 14):
                le(trpow(B, length)**2, l2**length*trpow(A, length))
                le(trpow(C, length)**2, trpow(B, length))
                close(trpow(C, length), trpow(e, length))
                close(trpow(C, length), trpow(scaled, length))
                moments += 1
            predictors += 1
    assert nonnormal == predictors
    return exact, moments, predictors, nonnormal


def cut_replicas(rng):
    identities = anchored = leak = altered = 0
    for n in (2, 3, 4):
        for _ in range(8):
            m = rng.integers(1, 11, size=(n, n)).astype(object)
            left = rng.integers(1, 17, size=(n, n)).astype(object)
            right = rng.integers(1, 20, size=(n, n)).astype(object)
            raw = m[None, :, :]*left[:, :, None]*right[:, None, :]
            z = int(raw.sum())
            allpairs = raw.sum(0)
            for b in range(n):
                p = raw[b]
                for a, c in product(range(n), repeat=2):
                    s = F(0)
                    for x, y in product(range(n), repeat=2):
                        ratio = F(m[a, y]*m[x, c], m[a, c]*m[x, y])
                        assert ratio*p[a, c]*p[x, y] == p[a, y]*p[x, c]
                        s += ratio*F(p[x, y], p.sum())
                        altered += int(ratio*allpairs[a, c]*allpairs[x, y]
                                       != allpairs[a, y]*allpairs[x, c])
                        identities += 1
                    assert s == F(p[a, :].sum()*p[:, c].sum(), p[a, c]*p.sum())
                    anchored += 1
                    logratio = F(allpairs[a, c]*z, allpairs[a, :].sum()*allpairs[:, c].sum())
                    ag = F(p[a, :].sum()*z, allpairs[a, :].sum()*p.sum())
                    cg = F(p[:, c].sum()*z, allpairs[:, c].sum()*p.sum())
                    agc = F(p[a, c]*allpairs[:, c].sum(), allpairs[a, c]*p[:, c].sum())
                    cga = F(p[a, c]*allpairs[a, :].sum(), allpairs[a, c]*p[a, :].sum())
                    assert logratio*agc == ag/s and logratio*cga == cg/s
                    leak += 2
    assert altered > 0
    return identities, anchored, leak, altered


def counterexample():
    spectra = weights = directed = 0
    for m in (2, 3, 4, 8, 16, 32, 256, 1024):
        n, r = m**4, m**8
        d = F(n+r*r-1, n+2*r-2)
        for b in (F(1), F(m)):
            q = m*d/b
            den = n*(m*d+n-1)
            top, side = (b+n-1)*(q+n-1)/den, (b-1)*(q-1)/den
            assert top+(n-1)*side == 1
            for k in range(2, 14):
                assert 0 < top**k+(n-1)*side**k <= 1
                spectra += 1
        b = m**.25
        top = ((m*float(d)/b+n-1)*(b+n-1))/(n*(m*float(d)+n-1))
        le(top, 3/b)
        diag = F(m*d, m*d+n-1)
        hit = F(m*r*r, m*(r*r+n-1)+(n-1)*(n+2*r-2))
        assert 1-hit <= F(4, m**4)
        assert diag >= hit
        if m <= 3:
            z = (r+n-1)**2 + (m-1)*(r*r+n-1)
            for a, c in product(range(n), repeat=2):
                v = sum((m if a == (c+w) % n else 1)
                        *(n+2*r-2+(r-1)**2*(a == (c+w) % n)) for w in range(n))
                assert v == z
                weights += 1
        # Directed edges in three groups. The two-cycle loss can miss a three-cycle.
        t = m*m
        D = np.full((3*t, 3*t), 1.e-10) if m <= 16 else None
        if D is not None:
            for i in range(3):
                D[i*t:(i+1)*t, ((i+1)%3)*t:((i+1)%3+1)*t] = 1.
            np.fill_diagonal(D, 1.)
            D /= 3*t
            le(trpow(D, 2), 1/(3*t)+1.e-9)
            le(1/9, trpow(D, 3))
            directed += 1
    return spectra, weights, directed


def physical():
    winding = maxwell = shapes = 0
    for t, x in product((.009, .05, .2, 1., 4.), (.0, .18, .37, .5)):
        g = sum(exp(-(x+i)**2/(4*t)) for i in range(-80, 81))/sqrt(4*pi*t)
        f = sum(cos(2*pi*i*x)*exp(-4*pi*pi*t*i*i) for i in range(-80, 81))
        close(g, f, 1.e-12)
        winding += 1
    for n, length in product((12, 16, 28, 48), (.8, 1., 3., 16., 40.)):
        nu = 2*asinh(sin(pi/(n*length)))
        r = np.arange(n)
        delta = 2*sin(pi/(n*length))
        a = (2+delta**2)*np.eye(n)-np.roll(np.eye(n), 1, 0)-np.roll(np.eye(n), -1, 0)
        cov = np.linalg.inv(a)
        exact = np.cosh((n/2-r)*nu)/(2*np.sinh(nu)*np.sinh(n*nu/2))
        close(cov[0], exact)
        j = n//3
        precision = np.linalg.inv(cov[np.ix_([0, j], [0, j])])
        left = np.sinh(nu)/np.sinh(j*nu)
        right = np.sinh(nu)/np.sinh((n-j)*nu)
        close(-precision[0, 1], left+right)
        cut = n-2
        reduced = cov-np.outer(cov[:, cut], cov[:, cut])/cov[cut, cut]
        close(-np.linalg.inv(reduced[np.ix_([0, j], [0, j])])[0, 1], left)
        close(np.trace(np.kron(np.eye(6), cov)), 6*n*exact[0])
        maxwell += 1
    for ratio in (1., 4., 16., 100., 1.e4):
        n = 2**20
        close(2*n*asinh(sin(pi/(ratio*n))), 2*pi/ratio)
        shapes += 1
    for m in range(1, 32):
        assert F(4*2**m, 2**m) == 4
        assert F(1, 2**m) == F(1, 2)*F(1, 2**(m-1))
        shapes += 1
    return winding, maxwell, shapes


if __name__ == "__main__":
    assert sys.flags.optimize == 0 and sys.argv[1:] in ([], ["--lean"])
    if "--lean" in sys.argv:
        lean()
    rng = np.random.default_rng(20261226207)
    print("Sewn ordinary circles, exact cycles, altered by exterior, partition", strip_splice())
    print("Matched bases, positive mixed terms", matched_bases(rng))
    print("Retained joint ratios and complete assignments", retained(np.random.default_rng(207)))
    print("Explicit cyclic entries, moments, predictors, nonnormal", cycles_and_predictors(rng))
    print("Cut swaps, anchored averages, leakage identities, altered marginal", cut_replicas(rng))
    print("Model moments, transfer entries, directed traps", counterexample())
    print("Winding, transverse oscillators, shape checks", physical())
    print("Equation sequence and links", document())
