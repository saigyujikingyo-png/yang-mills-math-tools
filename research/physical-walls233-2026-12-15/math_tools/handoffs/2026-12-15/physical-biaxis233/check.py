"""Finite audits for BIA233. No data files, downloads, or production sampling."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("Prebuilt Lean libraries required for --lean")
    source = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries))))
    print(result.stdout, end="")
    result.check_returncode()
    proofs = re.findall(r"'Biaxis233\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Biaxis233\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", source.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 50
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)


def parts(lengths):
    cursor = 0
    cuts = []
    owner = {}
    for i, width in enumerate(lengths):
        cuts.append(cursor)
        for x in range(cursor, cursor+width):
            owner[x] = i
        cursor += width
    return cuts, owner


def check_geometry(lt, ls, y, z):
    dims = (sum(lt), sum(ls), y, z)
    tc, ti = parts(lt)
    sc, si = parts(ls)

    def succ(x, d):
        return tuple((v + (i == d)) % dims[i] for i, v in enumerate(x))

    def own(x, d):
        if d != 0 and x[0] in tc:
            return ('B', tc.index(x[0]))
        if d != 1 and x[1] in sc:
            return ('S', ti[x[0]], sc.index(x[1]))
        return ('C', ti[x[0]], si[x[1]])

    def tile(e, i):
        (t, _, yy, zz), d = e
        return (((t-tc[i])%dims[0], 0, yy, zz), d)

    pin = {(i, j): set() for i in range(len(lt)) for j in range(len(ls))}
    cnt = {'B': 0, 'S': 0, 'C': 0}
    edges = 0
    for x in product(*map(range, dims)):
        for d in range(4):
            key = own(x, d)
            edges += 1
            if key[0] == 'S':
                i, j = key[1:]
                name = tile((x, d), i)
                assert name not in pin[i, j]
                assert name[0][0] < lt[i] and d != 1
                assert d == 0 or name[0][0] > 0
                pin[i, j].add(name)
        for a, b in combinations(range(4), 2):
            variables = ((x, a), (succ(x, a), b), (succ(x, b), a), (x, b))
            owners = {own(v, d) for v, d in variables}
            active = {key[1] for key in owners if key[0] != 'B'}
            if not active:
                assert a != 0 and len(owners) == 1
                cnt['B'] += 1
                continue
            assert len(active) == 1
            i = next(iter(active))
            assert all(k[1] in (i, (i+1)%len(lt)) for k in owners if k[0] == 'B')
            cells = {k[2] for k in owners if k[0] == 'C'}
            cut = {k[2] for k in owners if k[0] == 'S'}
            if not cells:
                assert len(cut) == 1
                cnt['S'] += 1
                continue
            assert len(cells) == 1
            j = next(iter(cells))
            assert cut <= {j, (j+1)%len(ls)}
            cnt['C'] += 1
    for (i, j), names in pin.items():
        assert len(names) == (3*lt[i]-2)*y*z
    assert sum(cnt.values()) == 6*prod(dims)
    assert cnt['B'] == 3*len(lt)*sum(ls)*y*z
    return edges, sum(cnt.values()), len(pin)


def geometry():
    counters = [0, 0, 0]
    shapes = [((3, 4), (2, 3, 2), 3, 4), ((4, 4, 5), (5, 5), 4, 3),
              ((5, 6, 7), (3, 4, 5, 3), 2, 3)]
    for lt0, ls, y, z in shapes:
        layouts = [lt0, (min(lt0),)] + [(l, l) for l in set(lt0)]
        for lt in layouts:
            x = check_geometry(lt, ls, y, z)
            counters = [a+b for a, b in zip(counters, x)]
    print('Plaquette split geometry', *counters, 'links / faces / projected private slices')


def subsets(items):
    items = tuple(items)
    for size in range(len(items) + 1):
        yield from combinations(items, size)


def restrict(tuple_value, coords):
    return tuple(tuple_value[i] for i in coords)


def project(table, coords):
    answer = {}
    for key, value in table.items():
        reduced = restrict(key, coords)
        answer[reduced] = answer.get(reduced, F(0)) + value
    return answer


def empirical_ring():
    count = 0
    r = 4
    choices = tuple(product(range(2), repeat=r))
    q = ((F(2, 3), F(1, 3)), (F(3, 7), F(4, 7)),
         (F(2, 5), F(3, 5)), (F(4, 9), F(5, 9)))
    base = {x: prod(q[i][x[i]] for i in range(r)) for x in choices}
    projected_base = {a: project(base, a) for a in subsets(range(r))}
    partial = 0
    for b in range(2):
        kernels = [((3+i*b, 1+i), (2+i*b, 7-i)) for i in range(r)]
        raw = {x: prod(kernels[i][x[i]][x[(i+1)%r]] for i in range(r)) for x in choices}
        norm = sum(raw.values())
        full = {x: F(v, norm) for x, v in raw.items()}
        proj = {a: project(full, a) for a in subsets(range(r))}
        max_ratios = {}
        for x in choices:
            ratios = []
            for i in range(r):
                for a in subsets(j for j in range(r) if j != i):
                    plus = tuple(sorted(a + (i,)))
                    c = proj[plus][restrict(x, plus)] / proj[a][restrict(x, a)] / q[i][x[i]]
                    ratios.append(c)
                    if a:
                        pl = min(a, key=lambda j: (i-j)%r)
                        pr = min(a, key=lambda j: (j-i)%r)
                        adj = tuple(sorted(set((pl, pr))))
                        pa = tuple(sorted(adj+(i,)))
                        assert c == proj[pa][restrict(x, pa)]/proj[adj][restrict(x, adj)] / q[i][x[i]]
            max_ratios[x] = max(ratios)
        for cap in (F(5, 4), F(3, 2), F(2), F(5, 2), F(3)):
            kept = {x: full[x] if max_ratios[x] <= cap else F(0) for x in choices}
            s = sum(kept.values())
            partial += 0 < s < 1
            coeff = {}
            for a in subsets(range(r)):
                p = project(kept, a)
                d = projected_base[a]
                assert max(p[y]/d[y] for y in p) <= cap ** len(a)
                coeff[a] = sum(p[y]**2/d[y] for y in p)
            for m in (1, 2, 3):
                mean = trunc = moment = loss = F(0)
                for successes in product(range(m+1), repeat=r):
                    pm = prod(comb(m, c)*q[i][1]**c*q[i][0]**(m-c)
                              for i, c in enumerate(successes))
                    w = {x: F(prod(c if x[i] else m-c for i, c in enumerate(successes)), m**r) / base[x]
                         for x in choices}
                    z = sum(w[x] * full[x] for x in choices)
                    zg = sum(w[x] * kept[x] for x in choices)
                    mean += pm*z
                    trunc += pm*zg
                    moment += pm*zg**2
                    loss += pm*abs(z-1)
                    count += 1
                assert mean == 1 and trunc == s
                assert moment == sum(coeff[a] * F((m-1)**(r-len(a)), m**r) for a in coeff)
                assert moment-s**2 <= (1+cap/m)**r-1
                assert max(0, loss-2*(1-s))**2 <= moment-s**2
    assert partial > 0
    print("BIA9–10 empirical product", count, "exact count tables,", partial, "partial truncations")


def circle_checks():
    tr = np.trace
    t = np.array([[5, 1, 1], [1, 4, 2], [1, 2, 4]], dtype=object)
    assert all(sum(row) == 7 and 2*row[i] > 7 for i, row in enumerate(t))
    powers = [np.linalg.matrix_power(t, i) for i in range(21)]
    nc = 0
    for g in (1, 2):
        for lengths in ((g, g+1, g), (g+1, g, g+1, g)):
            n = sum(lengths)
            z = F(tr(powers[g]), 7**g)
            for ell in lengths:
                pi = [[F(powers[ell][x, y]*powers[n-ell][x, y], tr(powers[n]))
                       for y in range(3)] for x in range(3)]
                q = [[F(powers[ell][x, y]**2, tr(powers[2*ell])) for y in range(3)] for x in range(3)]
                chi = sum(pi[x][y]**2/q[x][y] for x, y in product(range(3), repeat=2))
                assert chi == F(tr(powers[2*ell]) * tr(powers[2*(n-ell)]), tr(powers[n])**2)
                assert chi <= z**2
            values = product(range(3), repeat=len(lengths))
            tab = {x: F(prod(powers[ell][x[i], x[(i+1)%len(lengths)]]
                             for i, ell in enumerate(lengths)), tr(powers[n])) for x in values}
            assert sum(tab.values()) == 1
            for a in subsets(range(len(lengths))):
                for x, p in project(tab, a).items():
                    assert p <= z**len(a)*prod(F(powers[g][j, j], tr(powers[g])) for j in x)
                    nc += 1
    print("BIA12 first-pool marginals", nc, "exact bounds and BIA15")


def nested_law():
    """Exact two-level sample with dependent choices, every candidate tuple retained."""
    u = ((1, 2), (3, 1))
    bits = range(2)
    t = {(x, y): sum(u[x][a]*u[y][a] for a in bits) for x, y in product(bits, repeat=2)}
    d = [t[x, x] for x in bits]
    q = [F(a, sum(d)) for a in d]
    z = sum(a*a for a in t.values())
    norm = F(sum(d)**2, 4*z)
    keys = tuple(product(bits, repeat=4))
    truth = {(x, y, a, b): F(u[x][a]*u[y][a]*u[y][b]*u[x][b], z)
             for x, y, a, b in keys}
    raw = dict.fromkeys(keys, F(0))
    ideal, actual = raw.copy(), raw.copy()
    loss, path_loss, denom_loss = F(0), F(0), F(0)
    pairs = list(product(bits, repeat=2))
    total = 0
    for outer in keys:
        pool_prob = prod(q[x] for x in outer)
        endpoints = [(outer[i], outer[2+j]) for i, j in pairs]
        dens = [d[x]*d[y] for x, y in endpoints]
        # Two independent bits for the two directions of each outer pair.
        true_f = norm*sum(F(t[x, y]**2, den) for (x, y), den in zip(endpoints, dens))
        denominator_pools = []
        for c in keys:
            values = [2*u[x][i]**2 for x, i in zip(outer, c)]
            denominator_pools.append([values[i]*values[j+2] for i, j in pairs])
        for inner in product(bits, repeat=8):
            prob = pool_prob/256
            paths = [(x, y, inner[i], inner[i+4]) for i, (x, y) in enumerate(endpoints)]
            num = [4*u[x][a]*u[y][a]*u[x][b]*u[y][b] for x, y, a, b in paths]
            score = [F(a, b) for a, b in zip(num, dens)]
            den = sum(score)
            for path, s in zip(paths, score):
                raw[path] += prob*norm*s
                ideal[path] += prob*s/den
            loss += prob*abs(norm*den-1)
            path_loss += prob*abs(norm*den-true_f)
            for dhat in denominator_pools:
                changed = [F(a, b) for a, b in zip(num, dhat)]
                dnew = sum(changed)
                for path, s, f in zip(paths, score, changed):
                    actual[path] += prob*f/(16*dnew)
                    denom_loss += prob*abs(f/dnew-s/den)/32
                total += 1
    assert raw == truth
    assert sum(truth.values()) == sum(ideal.values()) == sum(actual.values()) == 1

    def tv(x, y):
        return sum(abs(x[k]-y[k]) for k in keys)/2

    assert 0 < tv(ideal, truth) <= loss/2
    assert 0 < tv(actual, ideal) <= denom_loss
    assert tv(actual, truth) <= loss/2+denom_loss
    risk = sum(F(t[x, y]**2, 2*z) * abs(F(2*u[x][a]*u[y][a], t[x, y])-1)
               for x, y, a in product(bits, repeat=3))
    assert path_loss <= 2*risk
    # Same selected bit succeeds under the weight tilt. A fresh independent bit fails.
    assert F(4, 5)-F(1, 2) == F(3, 10)
    assert (F(1, 2)+F(1, 8))/2-F(1, 5) == F(9, 80)
    print("BIA13–17", total, "two-level events, exact raw identity, TV with exact denominators",
          f"{float(tv(ideal, truth)):.9f}", "normalizer L1", loss, "TV with estimated denominators",
          f"{float(tv(actual, truth)):.9f}")


def bond(x, y):
    return 2 if x == y else 1


def spins(length):
    """Transfer of a two-dimensional, ferromagnetic spin torus in an external field."""
    words = list(product(range(2), repeat=length))
    roots = [prod((1+x)*bond(a[i-1], x) for i, x in enumerate(a)) for a in words]
    t = np.array([[roots[i]*roots[j]*prod(bond(x, y)**2 for x, y in zip(a, b))
                   for j, b in enumerate(words)] for i, a in enumerate(words)], dtype=object)
    return words, roots, t


def two_cuts():
    """Same local action via both transfers, including projected proposals and a hidden bridge."""
    k = 4
    rows, b, t = spins(k)
    slices = range(len(rows))
    t2 = t @ t
    counter = 0
    cuts = 0
    moment_tests = 0
    for h in (2, 4):
        columns, _, u = spins(h)
        dw = (u @ u).diagonal()
        u4 = np.linalg.matrix_power(u, k)
        zk = np.trace(u4)
        assert zk == np.trace(np.linalg.matrix_power(t, h))
        assert min(dw) > 0
        # The short proposal integrates the pinned coordinates and any unused half.
        atom = [sum(x for x, col in zip(dw, columns) if col[1] == bit) for bit in range(2)]
        prop = [F(mass, sum(atom)) for mass in atom]
        assert sum(prop) == 1 and prop[0] != prop[1]
        # Compare the full two-window weight and the product envelope for every pair.
        uw = u @ u
        for i, j in product(range(len(columns)), repeat=2):
            assert uw[i, j]**2 <= dw[i]*dw[j]
            for bit in range(2):
                left = sum(uw[i, a]*uw[a, j] for a, c in enumerate(columns) if c[1] == bit)
                assert 0 < left*left <= atom[bit]**2 * dw[i]*dw[j]
                assert (left*uw[j, i])**2 <= (atom[bit]*dw[i]*dw[j])**2
                moment_tests += 1
        # Pin a single wall in the denominator, two antipodal walls in the numerator.
        mass = 0
        for ix, iy in product(slices, repeat=2):
            if h == 2 and ix != iy:
                continue
            x, y = rows[ix], rows[iy]
            outer_raw = F(t2[ix, iy], b[ix]*b[iy])
            mass += t2[ix, iy] if h == 2 else t2[ix, iy]**2
            kernels = []
            for j in range(k):
                kernels.append(np.array([[
                    ((1+c)*bond(x[j], c)*bond(y[j], c)*bond(c, f))**2
                    for f in range(2)] for c in range(2)], dtype=object))
            g0 = kernels[0] @ kernels[1]
            g1 = kernels[2] @ kernels[3]
            # Test observing the bond at the hidden site between the first two cuts.
            selected = kernels[0] @ np.diag(np.array([0, 1], dtype=object)) @ kernels[1]
            exact = np.trace(g0 @ g1)
            observed = np.trace(selected @ g1)
            assert outer_raw == exact and 0 < observed < exact
            assert observed == sum((b[i] * prod(bond(x[j], row[j])*bond(row[j], y[j])
                                   for j in range(k)))**2
                                   for i, row in enumerate(rows) if row[1] == 1)
            avg = marked = F(0)
            # Two independent slots at each cut. Keep duplicates as different slots.
            for u0, u1, v0, v1 in product(range(2), repeat=4):
                probability = prop[u0]*prop[u1]*prop[v0]*prop[v1]
                a, c = (u0, u1), (v0, v1)
                m0 = [[F(g0[i, j], prop[i]) for j in c] for i in a]
                m1 = [[F(g1[j, i], prop[j]) for i in a] for j in c]
                path_weights = [m0[i][j]*m1[j][i] for i, j in product(range(2), repeat=2)]
                est = sum(path_weights)/4
                assert est == np.trace(np.array(m0, dtype=object) @ np.array(m1, dtype=object))/4
                ptest = sum(weight * F(selected[i, j], g0[i, j])
                            for weight, (i, j) in zip(path_weights, product(a, c)))/sum(path_weights)
                avg += probability*est
                marked += probability*est*ptest
                counter += 1
            assert avg == exact and marked == observed
            cuts += 1
        assert mass == zk
    print("BIA4–8 and BIA23", cuts, "pinned slabs,", counter, "inner pools,",
          moment_tests, "two-window envelopes, all exact")


def seam():
    """At fixed t seam only the transverse side and its incident corner change."""
    faces = affected = 0
    for h, a, k, y, z in ((3, 2, 4, 3, 2), (5, 3, 4, 2, 3), (2, 4, 5, 3, 3)):
        dims = (a*h, k, y, z)

        def nxt(x, d, short):
            v = list(x)
            v[d] = (v[d]+1) % dims[d]
            if short and d == 0 and (x[0]+1) % h == 0:
                v[0] = x[0]+1-h
            return tuple(v)

        start = affected
        for x in product(*map(range, dims)):
            for b, c in combinations(range(4), 2):
                faces += 1
                old = (nxt(x, b, True), nxt(x, c, True))
                new = (nxt(x, b, False), nxt(x, c, False))
                if old != new:
                    affected += 1
                    assert b == 0 and (x[0]+1)%h == 0
        assert affected-start == 3*a*k*y*z
    # The raw-action cost bound in a model whose largest one-bond ratio is four.
    tests = 0
    for k in (2, 3, 4, 5):
        _, _, t = spins(k)
        for a, h in product((2, 3), (2, 3, 4)):
            old = np.trace(np.linalg.matrix_power(t, h))**a
            new = np.trace(np.linalg.matrix_power(t, h*a))
            assert old <= new*4**(a*k) and new <= old*4**(a*k)
            tests += 1
    print("BIA22", faces, "faces,", affected, "reconnected,", tests, "exact raw comparisons")


def coarser_condition():
    """Bound the loss of a one-point tail after any of the other sites is hidden."""
    labels = tuple(product(range(2), repeat=5))
    raw = {x: (2+sum((i+3)*v for i, v in enumerate(x)))**3 *
              (11 if x[0] == (x[3] ^ x[4]) else 1) for x in labels}
    p = {x: F(w, sum(raw.values())) for x, w in raw.items()}
    tests = nonzero = 0
    for i in range(5):
        q = (F(i+1, 10), F(9-i, 10))
        rest = tuple(j for j in range(5) if j != i)
        marg = project(p, rest)
        for cap in (F(1), F(3, 2), F(2), F(3), F(5), F(7)):
            good = {x: p[x] if p[x] <= cap*q[x[i]]*marg[restrict(x, rest)]
                    else F(0) for x in labels}
            lost = 1-sum(good.values())
            for a in subsets(rest):
                columns = (i,)+a
                numerator = project(p, columns)
                old_good = project(good, columns)
                denominator = project(p, a)
                tail = F(0)
                for key, mass in numerator.items():
                    bound = cap*q[key[0]]*denominator[key[1:]]
                    assert old_good[key] <= bound
                    if mass > 2*bound:
                        assert mass > 2*old_good[key]
                        tail += mass
                assert tail <= 2*lost
                nonzero += tail > 0
                tests += 1
    assert nonzero
    print("BIA20", tests, "coarser conditions,", nonzero, "nonempty tails")


def prices():
    """Finite inequalities behind the collision budget, axis copies and absorption."""
    pool = widths = copies = 0
    for m, z, v in product((3, 4, 7, 18, 45), (1, 2, 7, 13), (1, 2, 3, 7)):
        eps = F(1, 2**(2*v+10))
        n = 64*m*z/eps**2
        eta = eps**2/(512*m**2*(n+z*z))
        assert (1+z/n)**m-1 <= eps**2/16
        assert 16*m*m*n*eta/eps <= eps/32
        assert m*m*z*z*(2*eta) <= (eps/16)**2
        delta = eps/(16*m)
        for k in range(m+1):
            ratio = 1/((1-delta)**k*(1+delta)**(m-k))
            assert abs(ratio-1) <= eps/4
            pool += 1
    for base in range(2, 92):
        k, g, w = base**13, base**4, base
        assert (k//g)**3 == k*k*g//w**3 == k*k*w == base**27
        assert k*g*w == base**18
        widths += 1
    for ref, normal, tau, d in product((4, 8, 64), (F(1, 16), F(1, 80)),
                                       (F(1, 400), F(1, 1250)), range(4)):
        short = tau/512
        p = ref/short
        p0 = ref/normal
        assert p.denominator == p0.denominator == 1 and p%2 == p0%2 == 0
        price = F(ref**4, p*p0**(3-d))
        assert price == ref**d*short*normal**(3-d)
        for j in range(1, 4-d):
            assert ref**(d+j)/(p*p0**(j-1)) == ref**d*short*normal**(j-1)
            copies += 1
    print("BIA17–18, BIA25–31", pool, "denominator products,", widths,
          "balances,", copies, "copy cancellations")


def oracle_matrix(w, aligned, den, beta):
    L = w + 2
    m0 = 2*(L+1)
    # public labels A,B, hidden 2L, two red and two white decoys
    dim = 6+2*L
    chain = [list(range(2, L+2)), list(range(L+2, 2*L+2))]
    red = {chain[0][0], chain[0][-1], 2+2*L, 3+2*L}
    if not aligned:
        chain[0][-1], chain[1][-1] = chain[1][-1], chain[0][-1]
    mat = np.ones((dim, dim), dtype=object)
    base = den**(12*m0)
    for i in range(dim):
        mat[i, i] += base if i < 2 else base//den
    for path in chain:
        route = [0]+path+[1]
        for x, y in zip(route, route[1:]):
            mat[x, y] += base//(den*4)
            mat[y, x] = mat[x, y]
    colors = [i if i <= 1 else (2 if i in red else 3) for i in range(dim)]
    f = np.array([[beta, 1, 4*beta, beta], [1, beta, 4*beta, beta],
                  [beta, beta, beta, beta]], dtype=object)
    return mat, f[:, colors], [0, 1, dim-4, dim-3, dim-2, dim-1]


def check_short():
    total = 0
    for w in (1, 2, 3, 4):
        t0, f, known = oracle_matrix(w, True, 16, 4)
        t1, _, _ = oracle_matrix(w, False, 16, 4)
        for h in range(1, w+1):
            for word in product(range(3), repeat=h+1):
                def word_matrix(t):
                    out = np.diag(f[word[0]])
                    for a in word[1:]:
                        out = (out @ t)*f[a]
                    return out

                diff = word_matrix(t0) - word_matrix(t1)
                assert (diff[np.ix_(known, known)] == 0).all()
                assert (diff[known, :].sum(axis=1) == 0).all()
                assert (diff[:, known].sum(axis=0) == 0).all()
                assert diff.sum() == 0 and np.trace(diff) == 0
                total += (len(known)+1)**2+1
    print('Section 9 short segment comparisons', total)


def check_crossing():
    # Small integer test with the same geometry and separated rare scales.
    # A less extreme eta for the finite comparisons keeps the integers smaller.
    for w in (1, 2):
        m0 = 2*(w+3)

        def long(aligned):
            d = 1 << 12
            raw, f, _ = oracle_matrix(w, aligned, d, 1 << 16)
            mat = (raw-1)//(d**(12*m0-2*m0))+1
            f0 = f[0, :, None]*mat
            f1 = f[1, :, None]*mat
            p = np.linalg.matrix_power(f0, 20) @ np.linalg.matrix_power(f1, 20)
            return np.trace(p), p[0, 0]

        ratios = tuple(F(a, b) for a, b in zip(long(True), long(False)))
        assert all(abs(x-F(289, 64)) < F(1, 100) for x in ratios)
        print('Long trace and pinned A ratios', w, *[float(x) for x in ratios])


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Use check.py [--lean]")
    for test in (geometry, two_cuts, empirical_ring, circle_checks, nested_law,
                 coarser_condition, seam, prices, check_short, check_crossing):
        test()
    if "--lean" in sys.argv:
        lean()
