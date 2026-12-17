"""XL. Deterministic finite calculations, no file output or production sampling."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 2e-10


def docs():
    doc = (HERE / "README.md").read_text()
    assert [int(n) for n in re.findall(r"\\tag\{XL(\d+)\}", doc)] == list(range(1, 104))
    for l, r in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}"), (r"\begin{", r"\end{")]:
        assert doc.count(l) == doc.count(r), (l, r)
    for b in re.findall(r"\\\[(.*?)\\\]", doc, re.S):
        assert b.count("{") == b.count("}"), b
        assert re.findall(r"\\begin\{(\w+)\}", b) == re.findall(r"\\end\{(\w+)\}", b), b
    links = set(re.findall(r"\]\(([^)]+)\)", doc))
    for link in links:
        assert (HERE / link).is_file(), link
    print(f"README    XL1–103 and {len(links)} links OK")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Missing read-only Mathlib cache in VerifiedCore")
    src = HERE / "Audit.lean"
    code = src.read_text()
    assert not re.search(r"\b(?:sorry|admit|unsafe|axiom|native_decide)\b", code)
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(src)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    claimed = set(re.findall(r"^theorem (\w+)", code, re.M))
    checked = dict(re.findall(r"'Slab180\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout))
    for item in re.findall(r"'Slab180\.(\w+)' does not depend on any axioms", result.stdout):
        checked[item] = ""
    assert len(claimed) == 87 and set(checked) == claimed, claimed - set(checked)
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    assert all(not s or set(s.split(", ")) <= allowed for s in checked.values())
    print(f"Lean      {release}, {len(checked)} theorems, warnings fatal, standard axioms only OK")


def near(x, y, tol=TOL):
    assert np.allclose(x, y, atol=tol, rtol=tol), (x, y)


def psd(x):
    near(x, x.T)
    assert np.linalg.eigvalsh(x).min() >= -TOL, x


def cond(a):
    w = a.sum(axis=1, keepdims=True)
    return np.divide(a, w, out=np.zeros(a.shape, float), where=(w != 0))


def tv(a, b):
    return np.abs(a-b).sum()/2


def channel(n, m, key):
    a, b = np.indices((n, m))
    z = (key + (a+1)*(b+2)*(key+3) + a*a + 3*b*b) % (key+5)
    return cond(1. + z**2)


def joint_rows(*args):
    v = args[0]
    for b in args[1:]:
        v = (v[:, :, None]*b[:, None, :]).reshape(len(b), -1)
    return v


def tensor_rows(x, t):
    return joint_rows(*([x]*t))


def statistics(rows, prior=None):
    m = len(rows)
    if prior is None:
        prior = np.ones(m)/m
    a = prior[:, None]*rows
    h = cond(a.T)
    c = np.sum(a*h.T)
    b = a.max(0).sum()
    mean = rows @ h
    D = np.sqrt(prior[:, None]/prior[None, :])*mean
    e = c-np.dot(prior, np.square(mean).sum(1))
    return D, c, b, e, h


def filters():
    tests = Counter()
    strict = 0
    for m in (2, 3, 5, 7):
        prior = np.arange(1., m+1)
        prior /= prior.sum()
        laws = [np.eye(m), np.ones((m, 1)), *(channel(m, i, 3*i+4) for i in (2, 3)),
                np.column_stack((.71*np.eye(m), np.full(m, .29)))]
        for Y, Z in product(laws, repeat=2):
            A = statistics(Y)[0]
            B = statistics(Z)[0]
            for f in (.1, .4, .8):
                mix = np.column_stack((f*Y, (1-f)*Z))
                D, c, b, e, h = statistics(mix)
                near(D, f*A+(1-f)*B)
                near(c, np.trace(D)/m)
                near(e, np.trace(D-D@D)/m)
                assert b-c <= 2*math.sqrt(max(e, 0))+TOL
                strict += int(np.linalg.norm(A@B-B@A) > 1e-6)
                X = statistics(joint_rows(Y, Z))[0]
                psd(X-A)
                psd(X-B)
                G = statistics(mix, prior)[0]
                u = np.sqrt(m*prior)
                q = cond((prior[:, None]*mix).T)
                near(G*u[:, None]*u[None, :], m*((q.T*(prior@mix))@q))
                tests["mixtures"] += 1
                for p in (None, prior):
                    D, c, b, e, h = statistics(mix, p)
                    x, R = np.linalg.eigh(D)
                    assert -TOL <= x.min() and x.max() <= 1+TOL
                    for t in (2, 3):
                        exp = tensor_rows(mix, t)
                        V, c2, b2, _, _ = statistics(exp, p)
                        gx = t*x/(1+(t-1)*x)
                        psd(V-(R*gx)@R.T)
                        assert e <= 2*(c2-c)+TOL and b <= b2+TOL
                        tests["copies"] += 1
                        for s in (1, 3, 9, 15):
                            lx = 1-(1-x)**s
                            assert np.all(lx-gx <= s/t+TOL)
                            assert lx.sum() <= np.trace(V)+m*s/t+TOL
                            tests["filters"] += 1
                # XL15 with independent choices and deterministic batch upper bound.
                V = statistics(tensor_rows(mix, 2))[0]
                W = sum((f if j == 0 else 1-f)*(f if k == 0 else 1-f)*
                        statistics(joint_rows((Y, Z)[j], (Y, Z)[k]))[0]
                        for j, k in product(range(2), repeat=2))
                near(V, W)
    assert strict > 0
    print(f"Pooling   {tests['mixtures']} mixtures ({strict} noncommuting), "
          f"{tests['copies']} copy matrices, {tests['filters']} spectral checks OK")


def exact_filter_checks():
    cnt = 0
    for den in range(1, 25):
        for num in range(den+1):
            x = F(num, den)
            for t, s in product((1, 2, 7, 11, 70), (1, 2, 3, 9, 23)):
                z = 1/(1+(t-1)*x)
                g = t*x*z
                assert 2*z*t*x-z*z*(t*x+t*(t-1)*x*x) == g
                assert 1-(1-x)**s-g <= F(s, t)
                assert x-x**s <= (s-1)*(1-x)
                cnt += 1
    for k in range(2, 7):
        y = np.array([[int(i == a)/2 for i in range(k)] +
                      [int(i == b)/2 for i in range(k)] for a, b in product(range(k), repeat=2)])
        assert np.linalg.matrix_rank(statistics(y)[0], tol=1e-10) == 2*k-1
        for t in (1, 2, 3):
            v = F(1)-(1-F(1, k))*F(2)**(1-t)
            p = statistics(tensor_rows(y, t))
            near(p[1], float(v))
            near(p[2], float(v))
    print(f"Exact     {cnt} rational filter and exponent comparisons, 15 coordinate tables OK")


def classes(D, tau):
    m = len(D)
    z = ((D[:, None, :]-D[None, :, :])**2).sum(2)
    costs = (D*z).sum(1)
    near(costs.mean(), 2*np.trace(D@D-D@D@D)/m)
    good = np.where((np.diag(D) >= tau) & (costs <= tau**5/2))[0]
    sets = set()
    for i in good:
        N = frozenset(np.where(D[i] >= tau/2)[0])
        assert i in N and len(N) <= 2/tau
        assert D[i, D[i] < tau/2].sum() <= 2*tau**3+TOL
        for k in N:
            assert np.linalg.norm(D[i]-D[k]) <= tau*tau+TOL
            assert D[i, k] >= tau-tau*tau-TOL
        for prev in sets:
            assert N == prev or not (N & prev)
        sets.add(N)
    blocks = [sorted(B) for B in sorted(sets, key=min)]
    dust = sorted(set(range(m)).difference(*blocks))
    if dust:
        blocks.append(dust)
    return blocks, bool(dust)


def rounding():
    total, nontrivial, diffuse, tv_cases = 0, 0, 0, 0
    for m in (3, 5, 8, 11, 31, 40):
        for k in (1, 2, 3, 9, 32):
            groups = np.arange(m)//k
            support = np.eye(groups.max()+1)[groups]
            for epsilon in (0, 2e-14, 1e-10, 1e-6, .17):
                raw = (1-epsilon)*support + epsilon*channel(m, support.shape[1], k)
                D, c, b, e, post = statistics(raw)
                e = max(0., e)
                for tau in (1/16, 1/32, 1/64):
                    blocks, dust = classes(D, tau)
                    codes = np.zeros((m, len(blocks)))
                    for j, block in enumerate(blocks):
                        codes[block, j] = 1
                    J = (codes/codes.sum(0))@codes.T
                    near(J@J, J)
                    delta = 1-np.dot(raw.mean(0), np.square(post@codes).sum(1))
                    cut = sum(D[np.ix_(block, sorted(set(range(m))-set(block)))].sum()
                              for block in blocks)/m
                    near(delta, cut)
                    T = np.trace((np.eye(m)-D)@J)/m
                    assert T <= delta+TOL and delta <= 12*tau+TOL
                    assert abs(c-len(blocks)/m) <= 7*tau+4*e/tau**5+1/m+TOL
                    assert (np.linalg.norm(D-J, ord="nuc")/m)**2 <= 31*tau+4*e/tau**5+1/m+TOL
                    if len(blocks) > 1:
                        nontrivial += 1
                    if dust:
                        diffuse += 1
                    for a in (2, 4):
                        Y = channel(m, 3, 2*a)
                        W, joint_coll, *_ = statistics(joint_rows(codes, Y))
                        V, coupled_coll, *_ = statistics(joint_rows(raw, Y))
                        psd(W-J)
                        psd(V-D)
                        psd(V-statistics(Y)[0])
                        assert joint_coll <= coupled_coll+2*delta+TOL
                        chi, lower = 0., 0.
                        for block in blocks:
                            r = Y[block]
                            mu = r.mean(0)
                            chi += np.sum((r-mu)**2/mu)/(m*len(block))
                            if len(block) <= a:
                                lower += np.sum(np.abs(r-mu).sum(1)**2)/(a*m)
                        near(joint_coll-len(blocks)/m, chi)
                        assert lower <= chi+TOL
                        comp = statistics(Y)[0]
                        assert np.trace((np.eye(m)-J)@comp) <= np.trace(V-J@D)+TOL
                        tv_cases += 1
                    total += 1
    assert nontrivial and diffuse
    print(f"Classes   {total} classifications ({nontrivial} nontrivial, {diffuse} with a remainder), "
          f"{tv_cases} chi-square budgets OK")


@lru_cache(None)
def classification_masks(d):
    """All partitions modulo relabelling by restricted growth strings."""
    def extend(s):
        if len(s) == d:
            yield s
        else:
            for t in range(max(s)+2):
                yield from extend(s+(t,))
    z = np.asarray(list(extend((0,))))
    return np.asarray(z[:, :, None] == z[:, None, :], dtype=float)


def best_retention(joint, n):
    p = joint.sum(1)
    K = cond(joint) @ cond(joint.T)
    centred = p[:, None]*np.linalg.matrix_power(K, n) - np.outer(p, p)
    psd(centred)
    if len(p) <= 6:
        return np.einsum("ijk,jk->i", classification_masks(len(p)), centred).max()
    return tv(p[:, None]*np.linalg.matrix_power(K, n), np.outer(p, p))


def given_variance(prob, vector):
    return np.dot(prob, np.square(vector).sum(1)) - np.sum((prob@vector)**2)


def shell_terms(joint, V, d, step):
    """S and T are inner and outer shell. V is E[U|S,h]."""
    mu = joint.sum(1)
    forward, back = cond(joint), cond(joint.T)
    y = back @ V
    a = d-given_variance(mu, V)
    b = d-given_variance(joint.sum(0), y)
    v0 = V-mu@V
    K = forward@back
    q = np.sum(mu[:, None]*v0*(np.linalg.matrix_power(K, step)@v0))
    assert 0 <= a+TOL and a <= b+TOL and q <= d+TOL
    assert d-q <= a+step*(b-a)+TOL
    c = best_retention(joint, step)
    assert q <= c+TOL
    return q, c, b


def prefix_tests():
    """Compute H_i and its iid copies, with an actual hidden chain in each new cell."""
    count, bills, histories = 0, 0, 0
    for seed in range(1, 19):
        m, N = 3, 3
        p = (np.array([3, 5, 7], float)+seed)/(15+3*seed)
        E = channel(m, 2, seed+9)
        AtoT, TtoS, StoX, Atoms = [], [], [], []
        for i in range(N):
            AtoT.append(channel(m, 2, 7*i+seed))
            TtoS.append(channel(2, 2, 13*i+seed+1))
            StoX.append(channel(2, 2, 5*i+seed+7))
            Atoms.append(AtoT[i] @ TtoS[i] @ StoX[i])
        for perm in ((0, 1, 2), (2, 1, 0), (1, 2, 0)):
            pref = [E]
            for i in perm:
                pref.append(joint_rows(pref[-1], Atoms[i]))
            c = np.array([[statistics(tensor_rows(Y, t), p)[1] for Y in pref] for t in (1, 2, 4)])
            assert np.diff(c, axis=0).min() >= -TOL and np.diff(c, axis=1).min() >= -TOL
            for n in (1, 3, 11):
                ledger = []
                for j, t in enumerate((1, 2)):
                    bill = []
                    for k, i in enumerate(perm):
                        past = p[:, None]*tensor_rows(pref[k], t)
                        pt = tensor_rows(AtoT[i], t)
                        ts = np.eye(1)
                        sx = np.eye(1)
                        for _ in range(t):
                            ts = np.kron(ts, TtoS[i])
                            sx = np.kron(sx, StoX[i])
                        xlaw = pt @ ts @ sx
                        test = joint_rows(tensor_rows(pref[k], t), xlaw)
                        mean = test @ statistics(test, p)[4]
                        charge = np.zeros(5)
                        for wh, prior in zip(past.sum(0), cond(past.T)):
                            xtable = prior[:, None]*xlaw
                            U = cond(xtable.T)
                            st = ts.T*(prior@pt)
                            V = sx@U
                            d = given_variance(xtable.sum(0), U)
                            q, cost, outer = shell_terms(st, V, d, n)
                            u = np.sum(xtable[:, :, None]*(U[None, :, :]-mean[:, None, :])**2)
                            assert d-q <= n*outer+TOL and outer <= u+TOL
                            charge += wh*np.array([d, q, cost, outer, u])
                            # XL46–47 starts at the outer shell.
                            tx = (prior@pt)[:, None]*(ts@sx)
                            rev = best_retention(tx, n)
                            start, end = 1-prior@prior, 1-prior@prior-d
                            assert start <= rev+n*end+TOL
                            histories += 1
                        near(charge[0], c[j, k+1]-c[j, k])
                        assert charge[4] <= 2*(c[j+1, k+1]-c[j, k+1])+TOL
                        bill.append(charge)
                        count += 1
                    ledger.append(np.array(bill).sum(0))
                sums = np.array(ledger).sum(0)
                near(sums[0], (c[:2, -1]-c[:2, 0]).sum())
                assert sums[0]-sums[1] <= 2*n*(c[2, 1:]-c[0, 1:]).sum()+TOL
                assert sums[0] <= sums[2]+n*sums[4]+TOL
                bills += 1
    print(f"Prefixes  {bills} summed ledgers, {count} cell charges, {histories} conditional histories OK")


def entropy(joint):
    vals = joint[joint > 0]
    return -np.dot(vals, np.log(vals))


def margin(table, keep):
    return np.sum(table, axis=tuple(i for i in range(table.ndim) if i not in keep))


def information(table, a, b, given=()):
    ab = entropy(margin(table, (*given, a, b)))
    ga = entropy(margin(table, (*given, a)))
    gb = entropy(margin(table, (*given, b)))
    g = entropy(margin(table, given)) if given else 0.
    return ga+gb-ab-g


def chain_martingale():
    """Generate complete finite nested histories in a fixed conditional law."""
    pair_count, bit_count, paths, stopping, strong = 0, 0, 0, 0, 0
    for seed in range(1, 19):
        for m in (2, 3):
            length = 6
            grid = np.indices((m,)*length)
            prior = channel(1, m, seed)[0]
            # X -> S1 -> ... -> S4 -> A', all probabilities positive.
            law = prior[grid[0]]
            for edge in range(1, length):
                mix = (1+(seed+2*edge) % 4)/(10 if seed % 2 == 0 else 180)
                t = mix*channel(m, m, seed+edge)+(1-mix)*np.eye(m)
                law = law*t[grid[edge-1], grid[edge]]
            paths += law.size
            near(law.sum(), 1)
            x, a = grid[0], grid[-1]
            decoder = np.argmax(cond(margin(law, (0, length-1))), axis=1)
            initial = decoder[x]
            wrong = initial != a
            p = law[wrong].sum()
            labels = np.eye(m)[decoder]
            errors = np.zeros(law.shape, bool)
            stop = np.zeros(law.shape, bool)
            prob = 0.
            vh = np.arange(m, dtype=float)
            vh /= np.linalg.norm(vh)
            mart_square = np.zeros_like(law)
            mean_square = np.sum(law*(vh[initial]-vh[a])**2)
            for s in range(length-2, 0, -1):
                q = cond(margin(law, (0, s)).T) @ labels
                at_s = np.argmax(q, axis=1)[grid[s]]
                errors |= at_s != initial
                shifted = vh[a]-(q@vh)[grid[s]]
                mart_square = np.maximum(mart_square, shifted**2)
                over = 1-q[grid[s], a] >= 0.5-1e-14
                first = over & ~stop
                assert law[first].sum() <= 2*law[first & wrong].sum()+TOL
                stop |= over
                prob += law[first & wrong].sum()
                stopping += 1
            assert prob <= p+TOL and law[errors].sum() <= 3*p+TOL
            assert (mart_square*law).sum() <= 4*mean_square+TOL
            strong += 1
            for s, t in combinations(range(1, length-1), 2):
                v = length-1
                left = information(law, s, t)
                right = (information(law, 0, v) + information(law, s, v, (0,)) +
                         information(law, s, t, (v,)))
                near(left, right)
                # Caps and the specified posterior projection.
                U = cond(margin(law, (0, v)))
                V = cond(margin(law, (0, s)).T)@U
                g = given_variance(prior, U)
                for n in (1, 2, 4):
                    shell_terms(margin(law, (s, t)), V, g, n)
                pair_count += 1
            mu = prior@labels
            for k in (2, 3):
                rate = 0.
                for colours in product(range(k), repeat=m):
                    z = mu@np.eye(k)[list(colours)]
                    rate += 1-z@z
                    bit_count += 1
                near(rate/k**m, (1-1/k)*(1-mu@mu))
    print(f"Shells    {paths} path entries, {stopping} first crossings, {strong} maximal L2 checks, "
          f"{pair_count} information splittings, {bit_count} colourings OK")


def conditioning_traps():
    matchings = [[(0, 1), (2, 3)], [(0, 2), (1, 3)], [(0, 3), (1, 2)]]
    table = np.zeros((3, 4, 6))
    for j, pairs in enumerate(matchings):
        for k, edge in enumerate(pairs):
            for x in edge:
                table[j, x, 2*j+k] = 1/12
    saved = table.sum(0)
    K = cond(saved)@cond(saved.T)
    near(K, np.eye(4)/3+np.ones((4, 4))/6)
    for n in (1, 2, 10):
        assert best_retention(saved, n) <= (1/3)**n+TOL
        for v in table:
            near(best_retention(v*3, n), .5)
    for m in (3, 7, 13):
        sets = list(combinations(range(m), 2))
        w = np.zeros((m, len(sets)))
        for j, subset in enumerate(sets):
            for a in subset:
                w[a, j] = 1/(2*len(sets))
        y = w@cond(w.T)
        near(information(w, 0, 1), math.log(m/2))
        near(information(y, 0, 1), math.log(m/2)-.5*math.log(m-1))
    print("Warnings  matching side information, and 3 hidden pair entropy losses OK")


def face_geometry(L, radius):
    """All positive edges and plaquettes of a periodic cubical complex."""
    coords = np.indices((L,)*4)
    delta = np.minimum(coords, L-coords)
    interior = np.all(delta < radius, axis=0)
    closed = np.all(delta <= radius, axis=0)
    types = []
    for axis in range(4):
        inside = interior | np.roll(interior, -1, axis=axis)
        outside = ~(closed & np.roll(closed, -1, axis=axis))
        assert not np.any(inside & outside)
        types.append(inside.astype(int)-outside.astype(int))
    split = 0
    for a, b in combinations(range(4), 2):
        faces = np.stack([types[a], np.roll(types[b], -1, axis=a),
                          np.roll(types[a], -1, axis=b), types[b]])
        assert not np.any((faces.max(0) > 0) & (faces.min(0) < 0))
        split += faces[0].size
    expected = 4*(2*radius)*((2*radius+1)**3-(2*radius-1)**3)
    assert sum(np.sum(x == 0) for x in types) == expected
    return split


def quaternion_table():
    """Exact Q8 multiplication in the unit quaternions, index 2*i+sign."""
    v = np.repeat(np.eye(4, dtype=int), 2, axis=0)
    v[1::2] *= -1
    table = np.zeros((8, 8), int)
    for i, j in product(range(8), repeat=2):
        a, b = v[i], v[j]
        prod = np.r_[a[0]*b[0]-a[1:]@b[1:],
                     a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]
        index = np.flatnonzero(np.all(v == prod, axis=1))
        assert len(index) == 1
        table[i, j] = index[0]
    assert table[2, 4] == 6 and table[4, 2] == 7
    return table, np.array([0, 1, 3, 2, 5, 4, 7, 6]), v[:, 0]


def local_wilson_form():
    """Six unfrozen Q8 edges inside an SU(2) plaquette formula. No Haar claim."""
    faces = sum(face_geometry(L, r) for L in (8, 10) for r in range(1, L//2))
    L = 10
    variable = [(x, 0, 0, 0, 1) for x in range(5)] + [(0, 0, 1, 0, 1)]
    # x=0 is the input, x=1 and 3 the shells, x=4 outside, last edge fixed as history.
    variables = {e: i for i, e in enumerate(variable)}
    table, inv, real = quaternion_table()

    def shift(x, d, k=1):
        return tuple((u+(k if d == j else 0)) % L for j, u in enumerate(x))

    def face(x, a, b):
        return ((x+(a,), False), (shift(x, a)+(b,), False),
                (shift(x, b)+(a,), True), (x+(b,), True))

    touched = set()
    for e in variable:
        for b in (0, 2, 3):
            a, d = sorted((1, b))
            for k in (0, -1):
                touched.add(face(shift(e[:4], b, k), a, d))
    assert len(touched) == 31
    signed = 0
    for seed in (1, 4, 7):
        def edge(e):
            if e in variables:
                shape = [1]*6
                shape[variables[e]] = 8
                return np.arange(8).reshape(shape)
            return (seed+sum((2*j+1)*u for j, u in enumerate(e))+e[1]*e[0]*seed) % 8

        # At beta=log(2) every relative weight is an exact power of 2.
        exponent = np.zeros((8,)*6, dtype=np.int16)
        annulus = np.zeros_like(exponent)
        for p in touched:
            z = 0
            for e, reverse in p:
                t = edge(e)
                z = table[z, inv[t] if reverse else t]
            exponent += real[z]
            if any(e == variable[2] for e, _ in p):
                annulus += real[z]
        kernel = annulus[0, :, :, :, 0, 0]
        kernel = np.asarray([1 << i for i in range(13)], dtype=object)[kernel+6]
        Z = kernel.sum(1)
        for i, j, k, l in product(range(0, 8, 2), range(1, 8, 2), range(4), range(4, 8)):
            # Exponential insertions on disjoint sets of faces factor pointwise.
            assert np.array_equal(kernel[i, :, j]*kernel[k, :, l],
                                  kernel[k, :, j]*kernel[i, :, l])
        exponent -= exponent.min()
        levels = np.asarray([1 << k for k in range(int(exponent.max())+1)], dtype=object)
        weights = levels[exponent]
        assert weights.max() > weights.min()
        # Sum over x=2. Verify both conditional Markov cuts without rounding.
        marginal = weights.sum(axis=2)
        for h in range(8):
            w = marginal[..., h]   # x, inner, outer, endpoint
            endpoint = w.sum(axis=(0, 3))
            ep = endpoint[:, :, None, None]*endpoint[None, None, :, :]
            zz = Z[:, :, None, None]*Z[None, None, :, :]
            assert np.array_equal(ep*zz.swapaxes(1, 3), zz*ep.swapaxes(1, 3))

            lhs = w*w.sum(axis=(0, 2, 3))[None, :, None, None]
            rhs = w.sum(axis=(2, 3))[:, :, None, None]*w.sum(axis=0)[None, :, :, :]
            assert np.array_equal(lhs, rhs)
            lhs = w*w.sum(axis=(0, 1, 3))[None, None, :, None]
            rhs = w.sum(3)[:, :, :, None]*w.sum((0, 1))[None, None, :, :]
            assert np.array_equal(lhs, rhs)
            exact = np.asarray(w, dtype=float)
            exact /= exact.sum()
            near(information(exact, 1, 2), information(exact, 0, 3)+
                 information(exact, 1, 3, (0,))+information(exact, 1, 2, (3,)))
            signed += 2*w.size
    print("Annular   98,304 exact Q8 cross-ratios and 768 disjoint insertion vectors OK")
    print(f"Geometry  {faces} shell-face cases, {len(touched)} unfrozen faces, "
          f"3 x 8^6 Q8 configurations, {signed} exact Markov equalities OK")


def bins():
    # Two Haar bins, each resolved by two unequal masses. The representative
    # density depends only on bin numbers; the perturbed density need not.
    x, s, t = np.indices((4, 4, 4))
    mass = np.array([2., 5., 3., 1.])
    count = 0
    for seed in range(1, 9):
        z = 1+((x//2+s//2*(t//2+2)+3*(t//2+1)+seed)**2 % (5+seed))
        raw = z*mass[x]*mass[s]*mass[t]
        raw /= raw.sum()
        coarse = raw.reshape(2, 2, 2, 2, 2, 2).sum(axis=(1, 3, 5))

        def gain(q, n):
            return sum(h.sum()*best_retention(h/h.sum(), n) for h in q)

        for eta in (1e-5, .001, .007):
            alpha = math.expm1(2*eta)
            pert = raw*np.exp(eta*np.cos(x+3*s*t+seed+s))
            pert /= pert.sum()
            for left, right in zip(pert, raw):
                assert tv(left/left.sum(), right/right.sum()) <= alpha
                for u, v in ((left, right), (left.T, right.T)):
                    assert np.all(np.abs(cond(u)-cond(v)).sum(1)/2 <= alpha)
            for n in (1, 2, 3, 7):
                target = gain(coarse, n)
                near(gain(raw, n), target)
                assert abs(gain(pert, n)-target) <= (2*n+4)*alpha+TOL
                count += 1
    print(f"Bins      {count} exhaustive comparisons of original and rounded classifications OK")


def physical_controls():
    c1, c3 = [1/math.tanh(math.pi*k/32) for k in (1, 3)]
    v = 4*c1*c3/(c1+c3)**2
    assert 0 < v**3 < v < 1
    vals = [2*n*math.asinh(math.sin(math.pi/n)) for n in (32, 128, 512, 2048, 8192)]
    assert all(x < y < 2*math.pi for x, y in zip(vals, vals[1:]))
    assert abs(2*math.pi-vals[-1]) < 1e-6
    assert F(2)**6/F(3)**3 == F(64, 27)
    assert 2-40*F(1, 20) == 0
    for n in (64, 128, 256, 512):
        assert F(1, n) > F(1, 2*n)
        assert 4*math.sin(math.pi/n)**2 < 1/math.log(n)
        near(8*math.sin(math.pi/4)**2, 4)
    for p, q, x, y in product(range(1, 5), repeat=4):
        assert ((p*x+q*y)*(p*x**3+q*y**3)-(p*x*x+q*y*y)**2 == p*q*x*y*(x-y)**2)
        a, b = F(p, p+q), F(q, p+q)
        assert a*x*x+b*y*y-(a*x+b*y)**2 == a*b*(x-y)**2
    print("Controls  magnetic affinities, box orders, flux, critical and UV scales, 256 spectra OK")


def refinement_dynamics():
    count = Counter()
    for m in (4, 5):
        # XL58. Compare *arbitrary* pairs of partitions, including crossing ones.
        for A, B in product(classification_masks(m), repeat=2):
            a = A.sum(1)
            b = B.sum(1)
            j, k = cond(A), cond(B)
            leakage = np.trace(j@(np.eye(m)-k))
            inter = (A*B).sum(1)
            near(leakage, np.sum((1-inter/b)/a))
            for cap in range(1, m):
                failures = np.sum((a <= cap) & (inter < b))
                assert failures <= cap*(cap+1)*leakage+TOL
                count["partitions"] += 1
    for m in (4, 5, 6, 7, 8):
        Z = np.asarray(list(product((-1., 1.), repeat=m)))
        ids = np.arange(m)
        projections = [np.ones((m, m))/m]
        for size in (4, 2, 1):
            groups = ids//size
            J = cond(1.*(groups[:, None] == groups[None, :]))
            if not np.allclose(J, projections[-1]):
                projections.append(J)
        jumps = np.diff(np.stack(projections), axis=0)
        near(jumps.sum(0), np.eye(m)-projections[0])
        for Q, R in combinations(jumps, 2):
            near(Q@R, 0)
            near(R@Q, 0)
        for seed in (3, 7, 11, 19):
            G = statistics(channel(m, 3, seed))[0]
            psd(G)
            near(G.sum(1), np.ones(m))
            p = 1-np.trace(G)/m
            masses, detected = [], []
            for past, Q in zip(projections, jumps):
                near(Q@Q, Q)
                near(past@Q, 0.)
                # Rows of Q are the Hilbert witnesses in XL72.
                assert np.square(Q).sum(1).max() <= 1+TOL
                gap = np.trace(Q@(np.eye(m)-G))/m
                near(.5*np.sum((G/m)*np.sum((Q[:, None, :]-Q[None, :, :])**2, axis=2)), gap)
                masses.append(gap)
                Fvals = Z@Q/2
                near(Fvals@past, 0.)
                assert abs(Fvals).max() <= 1+TOL
                movements = ((Fvals-Fvals@G)*Fvals).mean(1)
                near(movements.mean(), gap/4)
                best = 0.
                for f, move in zip(Fvals, movements):
                    pts = np.unique(np.r_[f, -1., 1.])
                    cuts = (pts[1:]+pts[:-1])/2
                    bits = f[None, :] > cuts[:, None]
                    changes = (bits[:, :, None] != bits[:, None, :])
                    hit = np.sum(changes*G[None, :, :], axis=(1, 2))/m
                    static = np.sum(changes*past[None, :, :], axis=(1, 2))/m
                    assert np.all(static+TOL >= np.abs(cuts)/(1+np.abs(cuts))*hit)
                    area = np.dot(np.diff(pts*np.abs(pts)/2), hit)
                    assert area+TOL >= move/2
                    both = np.minimum(hit, 2*static).max()
                    assert both+TOL >= move/4
                    best = max(best, both)
                    count["cuts"] += len(cuts)
                    count["signs"] += 1
                assert best+TOL >= gap/16
                detected.append(best)
                count["spaces"] += 1
            near(sum(masses), p)
            assert 16*sum(detected)+TOL >= p
    print(f"Motion    {count['partitions']} class leakage bounds, {count['spaces']} orthogonal spaces, "
          f"{count['signs']} sign tables, {count['cuts']} thresholds OK")


def topology():
    """Mod-2 d1 rank by row XOR. A cubical 3-cell contributes its six square faces."""
    def add(v, d, periods):
        return tuple((x+(k == d)) % periods[k] for k, x in enumerate(v))

    def b1(cells, periods):
        faces = set()
        for x, axes in cells:
            for d in axes:
                a, b = sorted(set(axes)-{d})
                faces.add((x, a, b))
                faces.add((add(x, d, periods), a, b))
        edges, basis, graph = {}, {}, {}
        for x, a, b in sorted(faces):
            bits = 0
            for y, c in ((x, a), (x, b), (add(x, a, periods), b), (add(x, b, periods), a)):
                z = add(y, c, periods)
                graph.setdefault(y, set()).add(z)
                graph.setdefault(z, set()).add(y)
                bits ^= 1 << edges.setdefault((y, c), len(edges))
            while bits:
                lead = bits.bit_length()-1
                if lead in basis:
                    bits ^= basis[lead]
                else:
                    basis[lead] = bits
                    break
        connected = {next(iter(graph))}
        pending = list(connected)
        while pending:
            new = graph[pending.pop()]-connected
            pending.extend(new)
            connected.update(new)
        assert len(connected) == len(graph)
        return len(edges)-len(graph)+1-len(basis)

    dims = 0
    for size in (1, 2, 3, 4):
        cells = set()
        for d, side in product(range(4), (0, size)):
            axes = tuple(a for a in range(4) if a != d)
            for u in product(range(size), repeat=3):
                x = list(u)
                x.insert(d, side)
                cells.add((tuple(x), axes))
        assert b1(cells, (size+2,)*4) == 0
        dims += 1
    for side in (2, 3):
        L = 2*side
        base = set()
        patches = [set() for _ in range(8)]
        for x in product(range(L), repeat=3):
            for d in range(3):
                if x[d] % side == 0:
                    for t in (0, 1):
                        base.add((x+(t,), tuple(a for a in range(4) if a != d)))
            patch = sum(2**a*(v//side) for a, v in enumerate(x))
            patches[patch].add((x+(1,), (0, 1, 2)))
        for k in range(9):
            assert b1(base, (L, L, L, 4)) == 3
            if k < 8:
                base.update(patches[(3*k) % 8])
            dims += 1
    # L=256, q=64, chamber centred midway between grid planes, spatial lift.
    vertices = 0
    for radius in (8, 9, 10, 12, 21, 30, 32):
        faces = set()
        for d, sign in product(range(3), (-1, 1)):
            for x in product(range(-radius, radius+1), repeat=2):
                y = list(x)
                y.insert(d, sign*radius)
                faces.add(tuple(y))
        skeleton = {v for v in faces if any((x+2) % 4 == 0 for x in v)}
        seen = {next(iter(skeleton))}
        stack = list(seen)
        while stack:
            v = stack.pop()
            for d, a in product(range(3), (-1, 1)):
                w = tuple(x+a*(i == d) for i, x in enumerate(v))
                if w in skeleton and w not in seen:
                    stack.append(w)
                    seen.add(w)
        assert seen == skeleton
        # Every possible extra contact can reach the skeleton without leaving
        # the original closed chamber or the spatial face.
        for v in faces-skeleton:
            fixed = next(i for i, x in enumerate(v) if abs(x) == radius)
            d = (fixed+1) % 3
            assert any(tuple(x+(i == d)*a for i, x in enumerate(v)) in skeleton
                       and all((v[d]+b+2) % 4 != 0 for b in range(min(a, 0)+1, max(a, 0)))
                       for a in (-3, -2, -1, 1, 2, 3))
        vertices += len(faces)
    print(f"Topology  {dims} mod-2 Betti counts, {vertices} contact vertices on 7 spatial shells OK")


def annular_tests():
    counts = Counter()

    def testdiff(p, q, k):
        return np.maximum(0., p-k*q).sum()

    def theta(j, k=1):
        pp = np.einsum("ij,ab->ijab", j, j)
        return testdiff(pp, pp.swapaxes(1, 3), k)

    def kl(p, q):
        return np.sum(p*np.log(p/q))

    def features(rows):
        # Integrate F_p F_q exactly on the finite set of break intervals.
        d = len(rows)
        result = np.zeros((d, d))
        for x, y in product(range(rows.shape[1]), repeat=2):
            cut = rows[:, x]/rows[:, y]
            points = np.unique(np.r_[0., cut])
            for lo, hi in zip(points, points[1:]):
                val = rows[:, y]*(cut > (lo+hi)/2)
                result += np.outer(val, val)*(hi-lo)
        return result

    for seed in range(1, 41):
        J = channel(3, 4, seed)*channel(1, 3, 2*seed).T
        row, col = J.sum(1), J.sum(0)
        indep = np.outer(row, col)
        U, V = channel(3, 2, 7+seed), channel(4, 2, 11+seed)
        base = np.einsum("su,st,tv->ustv", U, J, V)
        prod = np.einsum("su,st,tv->ustv", U, indep, V)
        diag = np.einsum("st,ij->stij", J, J)
        sw = diag.swapaxes(1, 3)
        near(kl(diag, sw), 2*(kl(J, indep)+kl(indep, J)))
        rev = (information(base, 1, 2, (0, 3)) + information(base, 0, 3) +
               information(base, 0, 2, (3,)) + information(base, 1, 3, (0,)))
        near(rev, information(J, 0, 1))
        K = features(cond(J))
        psd(K)
        near(np.diag(K), np.ones(len(row)))
        near(1-row@K@row, theta(J))
        shared = 0.
        for u, v in product(range(2), repeat=2):
            P = base[u, :, :, v]
            shared += P.sum()*theta(P/P.sum())
        assert shared <= theta(J)+TOL
        for cap in (1, 1.5, 2, 4, 10, 50):
            d = theta(J, cap)
            near(d, np.sum(diag*np.maximum(0., 1-cap*sw/diag)))
            near(d, testdiff(sw, diag, cap))
            for a, b in ((indep, J), (J, indep), (base, prod), (prod, base)):
                assert testdiff(a, b, cap) <= d+TOL
            counts["swap"] += 1
        for trial in range(7):
            u, s, t, v = np.indices(base.shape)
            f = (s + u + v*trial + u*s*seed + trial*s*s) % 3
            g = (t + u + v*trial + v*t*seed + trial*t*t) % 3
            z = (f+(2*u+s+t+trial == 3)) % 3
            eps = np.sum(base*((z != f) | (z != g)))
            delta = 0.
            miss = 0.
            for a, b in product(range(2), repeat=2):
                ind = (u == a) & (v == b)
                needed = base[ind]
                cy = np.bincount(z[ind], weights=needed, minlength=3)
                delta += needed.sum()-np.sum(cy**2)/needed.sum()
                arg = np.argmax(np.bincount(f[ind], weights=prod[ind], minlength=3))
                miss += np.sum(base[ind]*(f[ind] != arg))
            for k, l in product((1.1, 3, 7), (1.01, 2, 5)):
                cut = theta(J, k)+k*theta(J, l)
                assert miss <= cut+k*l*np.sum(base*(f != g))+TOL
                assert delta/2 <= cut+(1+k*l)*eps+TOL
                counts["comparisons"] += 1

        # XL92. Extend V by a remote binary target, and let the newly
        # revealed variable be a stochastic image of (U,S).
        target = channel(4, 3, seed+13)
        cell = channel(3, 2, seed+8)
        new = np.einsum("ustv,ta,sx->uvxa", base, target, cell)

        def loss(q):
            x = q.reshape(-1, q.shape[-1])
            return 1-np.sum(x*cond(x))

        z0, z1 = loss(new.sum(2)), loss(new)
        assert z0 >= z1-TOL
        for k, l in product((1, 2, 4), (1, 3, 8)):
            assert z0 <= 2*(theta(J, k)+k*theta(J, l))+2*(1+2*k*l)*z1+TOL
            counts["backward"] += 1

        # XL100. Perturb every row and both margins before crossing.
        x, y = np.indices(J.shape)
        tilted = J*np.exp(.003*np.sin(seed+x*y+2*y))
        tilted /= tilted.sum()
        for k in (1, 1.5, 5):
            assert abs(theta(tilted, k)-theta(J, k)) <= 2*(1+k)*tv(tilted, J)+TOL
            counts["tilt"] += 1

    print(f"Backwards {counts['backward']} remote-label bounds, {counts['tilt']} clipped perturbations OK")

    def fractional(W, cap):
        return sum(max(0, i*l-cap*j*k) for a in W for b in W
                   for i, k in zip(a, b) for j, l in zip(a, b))

    M = [[6, 2, 1], [3, 3, 6], [4, 1, 3], [5, 6, 6]]
    total = sum(map(sum, M))
    for cap in (1, 3):
        original = F(fractional(M, cap), total**2)
        after = sum(F(fractional(block, cap), total*sum(map(sum, block)))
                    for block in (M[:2], M[2:]))
        assert (after > original) == (cap == 3)
        if cap == 3:
            print(f"Clipping  exact counterexample {original} < {after} under conditioning OK")
    print(f"Annulus   {counts['swap']} symmetric truncated tests, 40 feature kernels and "
          f"{counts['comparisons']} two-cutoff comparisons OK")


def half_slab_test():
    """Use all x,t positions. The other two axes are complete periodic factors."""
    geometries, edges = 0, 0
    for L in (64, 72, 80, 96, 120, 128, 136):
        a, b = 9*L//32, 11*L//32
        assert L//4 < a < b < 3*L//8
        for off in (L//4, 3*L//4):
            # Distances to an axis-aligned rectangle are periodic.
            x, t = np.indices((L, L))
            dx, dt = (x-off) % L, t % L
            dist = np.maximum(np.minimum(dx, L-dx), np.minimum(dt, L-dt))
            xp = ((x >= 0) & (x <= L//2)) if off == L//4 else ((x == 0) | (x >= L//2))
            early = (t == L//8) | (t == 7*L//8)
            late = (t == 3*L//8) | (t == 5*L//8)
            assert np.all(dist[xp & early] < a) and np.all(dist[late] > b)
            for d in range(3):
                nxt = np.roll(dist, -1, axis=d) if d < 2 else dist
                # d=0 is x, d=1 is time, d=2 stands for y,z tangencies.
                strict = ((np.maximum(dist, nxt) > a) & (np.minimum(dist, nxt) < b))
                if off == 3*L//4 and d != 1:
                    old = (x < L//2) if d == 0 else (x <= L//2)
                    assert np.all(old[early & strict])
                    expected = 4*((b-a) if d == 0 else (b-a-1))
                    assert np.sum(early & strict) == expected
                    edges += expected*(1 if d == 0 else 2)
            geometries += 1

    # Explicit independent two-bit key, parity label: first observation
    # leaves a one-bit posterior, the second closes it exactly at zero noise.
    ktests = 0
    for noise in (0., .001, .03, .12):
        cond_bit = np.array([[1-noise, noise], [noise, 1-noise]])
        joint = cond_bit/2
        initial = 0.5
        after_one = 0.5
        after_two = 1-(joint@cond_bit*2)[0]@(joint@cond_bit*2)[0]
        for k, l in product((1., 2., 7.), repeat=2):
            P = np.einsum("st,ab->stab", joint, joint)
            crossed = P.swapaxes(1, 3)
            z = (np.maximum(0, P-k*crossed).sum()+k*np.maximum(0, P-l*crossed).sum())
            assert after_one <= 2*z+2*(1+2*k*l)*after_two+TOL
            assert initial <= 4*(1+2*k*l)*z+(2*(1+2*k*l))**2*after_two+TOL
            ktests += 1
    print(f"Half-box  {geometries} periodic slab placements, {edges} edge positions, "
          f"{ktests} two-step examples OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled")
    docs()
    filters()
    exact_filter_checks()
    rounding()
    prefix_tests()
    chain_martingale()
    conditioning_traps()
    refinement_dynamics()
    topology()
    local_wilson_form()
    annular_tests()
    half_slab_test()
    bins()
    physical_controls()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
