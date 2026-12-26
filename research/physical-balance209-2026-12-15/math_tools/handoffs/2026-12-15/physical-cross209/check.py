"""Independent finite DR checks. No production sampling or writes to Lean libraries."""
from fractions import Fraction as F
from itertools import product
from math import asinh, exp, pi, sin, sqrt, prod
from pathlib import Path
import os
import re
import subprocess
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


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
    deps = re.findall(r"'Cross209\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((n, "") for n in re.findall(
        r"'Cross209\.(\w+)' does not depend on any axioms", result.stdout))
    text = src.read_text()
    expected = re.findall(r"^theorem (\w+)", text, re.M)
    printed = re.findall(r"^#print axioms (\w+)", text, re.M)
    assert len(deps) == len(set(expected)) == 46
    assert sorted(n for n, _ in deps) == sorted(expected) == sorted(printed)
    assert not re.search(r"\b(?:sorry|admit|axiom)\b", text)
    assert all(not d or set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in deps)
    print("Lean declarations and axiom lists", len(deps))


def document():
    doc = (HERE / "README.md").read_text()
    eqs = re.findall(r"\\tag\{DR(\d+[a-z]?)\}", doc)
    wanted = list(map(str, range(1, 10)))+["9a"]+list(map(str, range(10, 20)))
    wanted += ["19a"]+["20", "21", "22", "22a", "23", "24"]+["24a", "24b", "24c", "25"]
    assert eqs == wanted, eqs
    for a, b in ((r'\[', r'\]'), (r'\(', r'\)'), (r'\begin{split}', r'\end{split}'),
                 (r'\begin{cases}', r'\end{cases}')):
        assert doc.count(a) == doc.count(b), (a, b)
    links = set(re.findall(r'\]\(([^)]+)\)', doc))
    assert all((HERE / path).is_file() for path in links), links
    index = (HERE.parent / "physical-balance209" / "INPUT.md").read_text()
    assert "../physical-cross209/README.md" in index
    assert doc.count(r"\[") == len(eqs)
    return len(eqs), len(links)


def close(a, b, tol=3.e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def le(a, b):
    assert np.all(a <= b+3.e-10*(1+abs(b))), (a, b)


def normalized(a):
    return a / np.sum(a)


def kernel_certificate(d, p):
    # PR25--28 with the trial's SVD taken on the actual, generally different, law p.
    mu, nu = p.sum(1), p.sum(0)
    h = np.log(d)
    y = h-(h@nu)[:, None]-(mu@h)[None, :]+mu@h@nu
    f, s, g = np.linalg.svd(y*np.sqrt(np.outer(mu, nu)), full_matrices=False)
    f = f/np.sqrt(mu)[:, None]
    g = g.T/np.sqrt(nu)[:, None]
    v = ((f[:, None, :]+g[None, :, :])*np.sqrt(s)/2).reshape(p.size, -1)
    phi = np.log1p(2*s)-np.log1p(4*s)/2+2*s/(1+2*s)
    c = np.exp((np.log1p(4*s)/4-np.log1p(2*s)/2-v*v/(1+2*s)).sum(1))
    gram = np.exp(-np.sum((v[:, None, :]-v[None, :, :])**2, axis=-1))
    x, z = (t.ravel() for t in np.indices(d.shape))
    swapped = d[x[:, None], z[None, :]]
    le(gram, swapped*swapped.T/np.outer(d.ravel(), d.ravel()))
    le(0, np.linalg.eigvalsh(gram-np.outer(c, c))[0])
    le(-2*p.ravel()@np.log(c), phi.sum())
    close((f*s)@g.T, y)
    return c.reshape(d.shape)


def rectangles(rng):
    tested = general = products = cases = 0
    for n in range(54):
        def rand(*dims):
            return np.exp(rng.normal(0, .65, dims))

        m = [rand(2, 3), rand(3, 2)]
        d = [rand(2, 3), rand(3, 2)]
        if n % 3 == 1:
            d = [np.outer(rand(*[a]), rand(*[b])) for a, b in [j.shape for j in m]]
        if n % 3 == 2:
            d = [j+j[:, ::-1] for j in m]
        p = normalized(np.kron(*m)*np.outer(rand(6), rand(6)))
        # Each end has six states. The left and right weights couple both strips.
        law = p.reshape(2, 3, 3, 2)
        marg = [law.sum((1, 3)), law.sum((0, 2))]
        c = np.kron(*[kernel_certificate(u, q) for u, q in zip(d, marg)])
        ratio = np.kron(*d)/np.kron(*m)
        base = np.outer(p.sum(1), p.sum(0))
        k = p/base
        for i, j in product(range(1, 4), repeat=2):
            row, col = rng.integers(0, i, 6), rng.integers(0, j, 6)
            row[:i], col[:j] = np.arange(i), np.arange(j)
            lhs = rhs = 0.
            for a, b in product(range(i), range(j)):
                sel = np.outer(row == a, col == b)
                r = ratio*sel
                u, v = (p*r).sum(1)/p.sum(1), (p*r).sum(0)/p.sum(0)
                z = (p*r).sum()
                changed = p*r/z
                newbase = np.outer(changed.sum(1), changed.sum(0))
                close((changed/newbase.clip(1.e-40))[sel],
                      ((k*r*z)[sel]/np.outer(u, v)[sel]))
                price = (changed[sel]**2*c[sel]**2/newbase[sel]).sum()
                close(price, (p[sel]*k[sel]*(c*r)[sel]**2/np.outer(u, v)[sel]).sum())
                le(price, 1)
                cost = np.sum(p*(k*(c*r)**2)**(1/3))
                le(cost, z**(2/3))
                lhs += cost
                rhs += z**(2/3)
                tested += 1
            close(lhs, np.sum(p*(k*(c*ratio)**2)**(1/3)))
            le(rhs, (i*j)**(1/3)*np.sum(p*ratio)**(2/3))
            cases += 1
        if n % 3 == 2:
            le(np.sum(p*(k*c*c)**(1/3)), np.sum(p*ratio)**(2/3))
        general += int(ratio.min() < 1 < ratio.max())
        products += int(np.linalg.matrix_rank(np.kron(*d)) == 1)
    assert general and products
    return tested, cases, general, products


def return_boxes(rng):
    coverage = tail = compared = 0
    for n, length, extra in product((5, 8, 11), (1, 2, 3), (0, 1, 2)):
        # A strictly positive, nonconstant Perron column and genuine return kernel.
        a = rng.uniform(.02, .9, (n, n))
        s = (a@a.T+np.eye(n)*2.)/n
        ev, phi = np.linalg.eigh(s)
        s = s/ev[-1]
        ev, phi = ev[::-1]/ev[-1], phi[:, ::-1]
        if phi[0, 0] < 0:
            phi[:, 0] *= -1
        xi = phi[:, 0]
        sl = np.linalg.matrix_power(s, length)
        b = length+2*extra
        sb = np.linalg.matrix_power(s, b)
        z0 = np.trace(sl@sb)
        q, p = sl*sb/z0, sl*np.outer(xi, xi)
        z = phi*(ev**(b/2))/xi[:, None]
        B = z@z.T
        close(p/q, z0/B)
        close(p.sum(0), xi**2)
        close((xi**2)@np.sum(z*z, axis=1), np.trace(sb))
        le(np.sum(p*p/q), z0)
        half = np.linalg.matrix_power(s, length+extra)
        close(np.sum((half*np.outer(xi, xi))**2/(half*half/z0)), z0)
        for j in range(n):
            le((xi**2)@np.sum(z[:, j:]**2, axis=1), np.sum(ev**(b/2))**2/(j+1))
            tail += 1
        for t in (.02, .2, .8, 1.2):
            L = np.linalg.norm(z, axis=1).max()+1
            # Use exactly the stopping and diameter tests of DR8, with one finite grid.
            j = next(j for j in range(n+1)
                     if np.linalg.norm(z[:, j:], axis=1).max() <= t/(16*L))
            keys = np.round(z[:, :j]*(8*L*sqrt(max(1, j))/t)).astype(int)
            code = [tuple(row) for row in keys]
            kept = {(code[i], code[l]) for i, l in zip(*np.where(B >= t))}
            mask = np.array([[(u, v) in kept for v in code] for u in code])
            le(t/2, B[mask])
            le(p[mask], (2*z0/t)*q[mask])
            le(p[~mask].sum(), sqrt(t))
            r = np.exp(rng.normal(0, 4, p.shape))
            le((p*mask*r).sum(), (2*z0/t)*(q*r).sum())
            coverage += int(mask.sum())
            compared += 1
    return compared, coverage, tail


def toy_strips(seed):
    # Positive four-terminal tensor with a hidden shared interior letter. Each axis
    # transfer for the base table is a Gram matrix. The replacement needn't be.
    v = [[1+(seed+3*i+2*j+i*j*seed) % 5 for j in range(3)] for i in range(2)]
    w = list(product(range(2), repeat=2))
    m = [[sum(v[u][z]*v[d][z]*v[a][z]*v[c][z] for z in range(3))
          for a, c in w] for u, d in w]
    t = [[(1+((seed+u+a*3+u*a*seed) % 11))*(1+(2*d+c+seed*u+3*c*d) % 7)
          for a, c in w] for u, d in w]
    return m, t, v


def circles():
    # Fully enumerate shared horizontal half-walls, then close the four true blocks.
    four = orientations = total = thresholds = crossed = 0
    states = list(product(range(2), repeat=2))
    ids = range(4)
    for seed in range(1, 10):
        m, t, _ = toy_strips(seed)
        V, D = [[0]*4 for _ in ids], [[0]*4 for _ in ids]
        for i, j in product(ids, repeat=2):
            x, y = states[i]
            a, b = states[j]
            w, u = 2*x+a, 2*y+b
            V[i][j] = sum(m[w][e]*m[u][e] for e in ids)
            D[i][j] = sum(t[w][e]*m[u][e] for e in ids)
        assert V == list(map(list, zip(*V)))
        assert np.linalg.eigvalsh(np.asarray(V, float))[0] > -1.e-8
        zs, zt = sum(x*x for row in V for x in row), sum(x*x for row in D for x in row)
        s_tot = twin_tot = 0
        for w in ids:
            den = er = second = es = ert = 0
            true = [0]*4
            budgets = {}
            for b in (F(1, 50), F(1, 10), F(1, 4)):
                budgets[b] = [F(), F()]
            for u in ids:
                row = [m[w][e]*m[u][e] for e in ids]
                r = [F(t[w][e], m[w][e]) for e in ids]
                h, g = sum(row), sum(t[w][e]*m[u][e] for e in ids)
                pair = sum(row[i]*row[j] for i, j in product(ids, repeat=2))
                pair_r = sum(row[i]*row[j]*r[i]*r[j] for i, j in product(ids, repeat=2))
                assert pair == h*h and pair_r == g*g
                den += pair
                er += sum(row[i]*row[j]*r[i] for i, j in product(ids, repeat=2))
                second += sum(row[i]*row[j]*r[i]**2 for i, j in product(ids, repeat=2))
                es += h*g
                ert += pair_r
                for e in ids:
                    true[e] += row[e]*h
                for b, costs in budgets.items():
                    a = sum(row[i]*r[i] for i in ids if r[i] > b)
                    c = sum(row[i]*row[j]*r[i]*r[j] for i, j in product(ids, repeat=2)
                            if r[i] > b and r[j] > b)
                    assert c == a*a
                    costs[0] += c
                    costs[1] += (g-a)**2
                    thresholds += 1
                four += 16
            assert er == es and sum(true) == den and er**2 <= den*ert <= den*second
            for b, (tail, low) in budgets.items():
                assert low <= b*b*den
                le(sqrt(float(ert/den)), float(b)+sqrt(float(tail/den)))
            assert sum(true[e]*F(t[w][e], m[w][e]) for e in ids) == es
            s_tot += den
            twin_tot += ert
            orientations += int(D != list(map(list, zip(*D))))
        assert s_tot == zs and twin_tot == zt
        for k in (2, 4, 8):
            if k == 8 and seed > 2:
                continue
            zbase = ztrial = 0
            for word in product(ids, repeat=k):
                zbase += prod(V[word[i-1]][word[i]] for i in range(k))
                ztrial += prod(D[word[i-1]][word[i]] if i % 2 == 0
                               else D[word[i]][word[i-1]] for i in range(k))
                total += 1
            A, X = np.asarray(V, dtype=object), np.asarray(D, dtype=object)
            assert np.trace(np.linalg.matrix_power(A, k)) == zbase
            assert np.trace(np.linalg.matrix_power(X@X.T, k//2)) == ztrial
            assert ztrial <= zt**(k//2)
            # Change length 2 to k on one true bridge, with an exact rational moment.
            ret = np.linalg.matrix_power(A, k-1)
            moment = sum(F(V[i][j]**2, zs)*F(zs*ret[j, i], zbase*V[i][j])**2
                         for i, j in product(ids, repeat=2))
            assert moment == F(zs*np.trace(np.linalg.matrix_power(A, 2*k-2)), zbase**2)
            crossed += 1
    assert orientations
    return four, thresholds, total, crossed, orientations


def signed_projection(rng):
    grids = rows = loss = expanded_rank = singular = 0
    for n, degree, complex_data in product((4, 5, 6), (1, 2, 3), (False, True)):
        for repeat in range(10):
            def draw(*shape):
                real = rng.normal(size=shape)
                return real+1j*rng.normal(size=shape) if complex_data else real

            # DR9a uses a compatible row. The least squares experiment is arbitrary.
            m = np.exp(.43*rng.normal(size=(n, n+1)))
            p = normalized(m*np.exp(rng.normal(size=(n, 1))+rng.normal(size=(1, n+1))))
            q = normalized(np.exp(rng.normal(size=p.shape)))
            b = draw(n+1, degree)
            if degree > 1 and repeat % 3 == 0:
                b[:, -1] = 2*b[:, 0]
                singular += 1
            d = draw(n, degree)@b.T
            if repeat % 2:
                d[0] = 0
                d[:, -1] = 0
            k = p/np.outer(p.sum(1), p.sum(0))
            a = k*d/m
            rank = np.linalg.matrix_rank(a)
            assert rank <= degree
            expanded_rank += int(np.linalg.matrix_rank(abs(d)) > rank)
            le((p*np.sqrt(abs(a))).sum()**2, 2*rank*np.sum(p*abs(d)/m))
            lam = 0.
            trials = []
            for i in range(n):
                z = b/m[i, :, None]
                pr = normalized(q[i])
                mu = z.T@pr
                gram = (z.T*pr)@z.conj()
                coeff = np.linalg.pinv(gram, hermitian=True)@mu
                gain = np.vdot(mu, coeff).real
                pred = z@coeff.conj()
                close(np.dot(pr, abs(1-pred)**2), 1-gain)
                fit = np.linalg.lstsq(z*np.sqrt(pr[:, None]), np.sqrt(pr), rcond=None)[0]
                close(z@fit, pred)
                trials.append(pred)
                if degree == 1:
                    close(gain, abs(mu[0])**2/gram[0, 0])
                lam += gain*q[i].sum()
                rows += 1
            trials = np.array(trials)
            close(np.sum(q*abs(1-trials)**2), 1-lam)
            assert np.linalg.matrix_rank(trials*m, tol=2e-9) <= degree
            for z in [trials, abs(d)/m, d/m]:
                if not np.any(z):
                    continue
                b0 = np.sum(q*abs(z)**2)
                a0 = np.sum(q*z)
                close(np.sum(q*abs(1-z*a0.conj()/b0)**2), 1-abs(a0)**2/b0)
                loss += 1
            grids += 1
    assert expanded_rank and singular
    return grids, rows, loss, expanded_rank, singular


def signed_anchors(rng):
    tests = components = 0
    for n, count in product((4, 5, 6), (1, 2, 3)):
        for _ in range(9):
            M = rng.uniform(.3, 3., size=(n, n))
            q = normalized(rng.uniform(.01, 3., size=M.shape))
            Y = np.zeros_like(M, dtype=complex)
            right = []
            for j in range(count):
                J = M+M[:, ::-1] if j % 2 else M
                ax, ay = rng.integers(n, size=(2, j+1))
                left = J[:, ay[0]] * rng.uniform(.5, 1.5, n)
                right.append(J[ax[-1]] * np.exp(1j*rng.normal(size=n)))
                scalar = prod(J[x, y] for x, y in zip(ax, ay[1:])) / prod(J[ax, ay])
                scalar *= rng.normal()+1j*rng.normal()
                Y += scalar*np.outer(left, right[-1])/M
                components += 1
            assert np.linalg.matrix_rank(M*Y) <= count
            weighted = np.sqrt(q[:, :, None])*np.array(right).T[None, :, :]/M[:, :, None]
            optimum = 0.
            for i in range(n):
                row = weighted[i]
                proj = row@np.linalg.pinv(row)
                optimum += np.linalg.norm(proj@np.sqrt(q[i]))**2
            bound = abs(np.sum(q*Y))**2/np.sum(q*abs(Y)**2)
            le(bound, optimum)
            le(optimum, 1)
            tests += 1
    return tests, components


def stopped_ratios():
    towers = comparisons = variance = 0
    bits = range(2)
    for seed in range(2, 16):
        def tab(j):
            return np.array([[1+(i+j*s+seed*(2+s+i*s)+j*seed*i) % 7
                              for i in bits] for s in bits], dtype=object)
        left, center, right = [tab(j) for j in (1, 2, 3)]
        mid = left@center
        m = mid@right
        # The full exterior can change any entry of the conditional pair law.
        q = m*tab(4)
        q = np.array([[F(x, q.sum()) for x in row] for row in q], dtype=object)
        for sigma0 in (F(0), F(1, 3), F(1)):
            sigma = np.array([sigma0, 1-sigma0], dtype=object)
            root, t0, s0 = sigma@m, sigma@mid, sigma@left
            for a in bits:
                v = root/m[a]
                t = t0/mid[a]
                u = s0/left[a]
                pc = q[a]/q[a].sum()
                avg, end = pc@v, pc@(v**2)
                costs = [F() for _ in range(16)]
                means = [F() for _ in range(16)]
                for c in bits:
                    first = second = F()
                    for t1 in bits:
                        pt = F(mid[a, t1]*right[t1, c], m[a, c])
                        first += pt*t[t1]
                        second += pt*t[t1]**2
                        ps = [F(left[a, s]*center[s, t1], mid[a, t1]) for s in bits]
                        assert sum(ps[s]*u[s] for s in bits) == t[t1]
                        towers += 1
                        for j in range(16):
                            stop = (j >> (2*t1+c)) & 1
                            val = [t[t1] if stop else u[s] for s in bits]
                            costs[j] += pc[c]*pt*sum(ps[s]*val[s]**2 for s in bits)
                            means[j] += pc[c]*pt*sum(ps[s]*val[s] for s in bits)
                    assert first == v[c] and second >= first**2
                for j in range(16):
                    assert means[j] == avg
                    assert costs[0] >= costs[j] >= costs[-1] >= end
                    comparisons += 1
                for count in (1, 2, 3, 4, 5):
                    mse = sum(prod(pc[i] for i in word)*
                              (sum(v[i] for i in word)/(avg*count)-1)**2
                              for word in product(bits, repeat=count))
                    assert mse == (end/avg**2-1)/count
                    variance += 1
    return towers, comparisons, variance


def cycles():
    checked = mixtures = signs = cuts = flips = 0
    states = list(product(range(2), repeat=2))
    ids = range(4)
    for seed in range(1, 6):
        m, _, v = toy_strips(seed)
        for w in ids:
            den = [sum(m[w][e]*m[u][e] for e in ids) for u in ids]
            law = [m[w][e]*sum(m[u][e]*den[u] for u in ids) for e in ids]
            q = [F(v0, sum(law)) for v0 in law]
            # A second test uses the two-term sum as a trial. It keeps the *ordinary*
            # denominator on the last free root, even when the table isn't symmetric.
            for summed in (False, True):
                J = [m[w][i]+summed*m[w][i ^ 1] for i in ids]
                for n in range(2, 5):
                    avg = sq = high = F()
                    for a in product(ids, repeat=n-1):
                        anchors = prod(q[e] for e in a)
                        y = []
                        for e in ids:
                            p = (e,)+a
                            num = [2*states[p[j]][0]+states[p[(j+1) % n]][1] for j in range(n)]
                            raw = prod(F(J[u], J[b]) for u, b in zip(num, p))
                            score = F(J[e], m[w][e])*raw
                            rest = F(prod(J[x] for x in num[1:-1]), prod(J[x] for x in a))
                            factor = F(J[num[0]]*J[num[-1]], m[w][e])
                            assert score == factor*rest
                            flips += int(score != raw)
                            y.append(score)
                            checked += 1
                        assert ((m[w][0]*y[0])*(m[w][3]*y[3]) ==
                                (m[w][1]*y[1])*(m[w][2]*y[2]))
                        mu = sum(q[i]*y[i] for i in ids)
                        z = sum(q[i]*y[i]**2 for i in ids)
                        loss = sum(q[i]*(1-(mu/z)*y[i])**2 for i in ids)
                        assert loss == 1-mu**2/z and 0 <= loss <= 1
                        assert sum(q[i]*(1+y[i])**2 for i in ids) >= loss
                        high = max(high, mu**2/z)
                        avg += anchors*mu
                        sq += anchors*z
                        signs += 1
                    assert avg**2 <= high*sq
                    mixtures += 1
            # Disintegrate at the shared interior letter and check the posterior chi-square.
            u, d = states[w]
            trial = [[F(v[u][z]*v[d][z]*v[a][z]*v[c][z], m[w][i])
                      for z in range(3)] for i, (a, c) in enumerate(states)]
            assert all(sum(row) == 1 for row in trial)
            for z in range(3):
                k = [tr[z] for tr in trial]
                mu = sum(w0*f for w0, f in zip(q, k))
                post = [w0*f/mu for w0, f in zip(q, k)]
                delta = sum((r-w0)**2/w0 for w0, r in zip(q, post))
                assert 1+delta == sum(w0*f*f for w0, f in zip(q, k))/mu**2
                cuts += 1
    assert flips
    return checked, mixtures, signs, cuts, flips


def diagonal():
    moments = twin_checks = ext = modes = 0
    for n in range(2, 18):
        eps = F(1, 2**n)
        d = lambda t: 1 + (n-1)*eps**t
        D = np.asarray([[F(1) if i == j else eps for j in range(n)] for i in range(n)],
                       dtype=object)
        for b in (2, 3):
            q = D**b/(n*d(b))
            assert q.sum() == 1
            m = [(q/D**r).sum() for r in range(4)]
            assert m == [d(b-r)/d(b) for r in range(4)]
            moments += 4
            for theta in range(1, b):
                op = (D**(b-theta))@(D**theta)/(n*d(b))
                x = d(b-theta)*d(theta)/(n*d(b))
                y = (1-eps**(b-theta))*(1-eps**theta)/(n*d(b))
                assert x+(n-1)*y == np.trace(op) == 1
                assert all(op[i, j] == (x-y)/n+(y if i == j else 0)
                           for i, j in product(range(n), repeat=2))
                for j in (2, 3, 4):
                    assert np.trace(np.linalg.matrix_power(op, j)) == x**j+(n-1)*y**j <= 1
                    modes += 1
            for eta in map(F, (0, F(1, 7), F(2, 5), 1)):
                actual = sum(q[i, j]*((1-eta)/D[i, j]+eta*m[1])**2
                             for i, j in product(range(n), repeat=2))
                expected = (1-eta)**2*m[2]+(2*eta-eta**2)*m[1]**2
                assert actual == expected
                twin_checks += 1
            if b == 2:
                spec = np.linalg.svd(np.asarray(D, float), compute_uv=False)
                close(float(m[1]**2/m[2]), spec[0]**2/np.dot(spec, spec))
            logD = np.log(np.asarray(D, float))
            cost = (logD-logD.mean())/n
            close(np.linalg.svd(cost, compute_uv=False),
                  np.r_[np.full(n-1, np.log(2)), 0.])
        for theta in (.125, .25, .375):
            for b in (2, 3):
                af = np.asarray(D, float)
                op = (af**(b-theta))@(af**theta)/(n*float(d(b)))
                e = float(eps)
                a, c = 1+(n-1)*e**theta, 1+(n-1)*e**(b-theta)
                x = a*c/(n*float(d(b)))
                y = (1-e**theta)*(1-e**(b-theta))/(n*float(d(b)))
                close(np.linalg.eigvalsh(op), np.r_[np.full(n-1, y), x])
                ext += 1
    return moments, twin_checks, modes, ext


def physical():
    compact = precision = limits = 0
    points = np.arange(80)/80
    wrap = np.arange(-18, 19)
    frequencies = np.arange(-40, 40)
    diffs = points[:, None]-points[None, :]
    for s, u in product((.0125, .05, .13), (.001, .007, .025)):
        arc = np.sum(np.exp(-(diffs[:, :, None]+wrap)**2/(4*(s+u))), axis=2)
        arc /= sqrt(4*pi*(s+u))*len(points)
        data = np.exp(-4*pi*pi*(s+u)*frequencies**2)
        for k in (2, 4, 8, 16):
            t = np.trace(np.linalg.matrix_power(arc@arc.T, k//2))
            close(t, np.sum(data**k))
            le(t, np.sum(data**2)**(k/2))
            compact += 1
    y, w = np.polynomial.hermite.hermgauss(96)
    y, w = y*sqrt(2), w/sqrt(pi)
    for r in (-.87, -.5, -.43, -.25, -.03, 0, .15, .3, .43, .5, .71):
        prec = 2-1/np.array([1+r, 1-r])
        close(np.prod(prec), (1-4*r**2)/(1-r*r))
        if abs(r) < .5:
            inv = sqrt(1-r*r)*prod(w@np.exp(y*y*(1-p)/2) for p in prec)
            close(inv, (1-r*r)/sqrt(1-4*r*r))
            close(inv**6, ((1-r*r)/sqrt(1-4*r*r))**6)
        else:
            assert prec.min() <= 0
        precision += 1
    for Y in (1., 2., 4.):
        for factor in (1, 2, 8, 32, 128, 1024):
            x = factor*Y
            lat = Y/2**18
            energy = 2*Y/lat*asinh(sin(pi*lat/x))
            close(energy, 2*pi/factor)
            if factor > 1:
                assert energy < 2*pi
            limits += 1
        for j in range(9):
            assert (1.25/(2**(j+1)*Y)) == (1.25/(2**j*Y))/2
            limits += 1
    return compact, precision, limits


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    rng = np.random.default_rng(2091226)
    print("DR tags and local links", *document())
    print("DR1--4,9,15 weighted product tables and Gaussian certificates", *rectangles(rng))
    print("DR5--9 return rectangles, positive pairs, spectral tails", *return_boxes(rng))
    print("DR10--16 paired blocks, thresholds, paths, circle ratios, orientation", *circles())
    print("DR17--24 free roots, mixtures, anchors, interior letters, changed scores", *cycles())
    print("DR9a,19a signed tables, rows, losses, absolute ranks, singular", *signed_projection(rng))
    print("DR22a complex combinations and terms", *signed_anchors(rng))
    print("DR24a--c towers, adapted stops, exact variances", *stopped_ratios())
    print("DR25 moments, twins, integer roots and fractional exponents", *diagonal())
    print("U(1), Maxwell quadrature and physical lengths", *physical())
    if "--lean" in sys.argv:
        lean()

