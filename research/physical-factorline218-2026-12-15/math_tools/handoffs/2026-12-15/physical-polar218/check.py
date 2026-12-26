"""Deterministic finite tests for NS218. No equilibrium data or project builds."""
import math
import os
import re
import subprocess
import sys
import warnings
from itertools import combinations, product
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
warnings.simplefilter("error")
import numpy as np


def audit():
    """Run only a preinstalled Lean binary with prebuilt dependencies."""
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    if version != "leanprover/lean4:v4.32.0":
        raise RuntimeError("Wrong toolchain pin")
    binary = (Path(os.environ.get("ELAN_HOME", str(Path.home() / ".elan"))) /
              "toolchains" / "leanprover--lean4---v4.32.0" / "bin" / "lean")
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not (binary.is_file() and libs):
        raise RuntimeError("Preinstalled Lean 4.32.0 and local Mathlib cache required")
    path = here / "Audit.lean"
    source = path.read_text()
    names = re.findall(r"^theorem (\w+)", source, re.M)
    requested = re.findall(r"^#print axioms Polar218\.(\w+)$", source, re.M)
    assert requested == names and len(set(names)) == len(names) == 112
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide|run_tac)\b", source)
    env = {"HOME": str(Path.home()), "LANG": "C.UTF-8",
           "LEAN_PATH": os.pathsep.join(map(str, libs))}
    def lean(*args):
        p = subprocess.run([str(binary), *args], env=env, cwd=here, text=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        print(p.stdout, end="")
        p.check_returncode()
        return p.stdout
    assert "version 4.32.0" in lean("--version")
    out = lean("-j2", "-DwarningAsError=true", str(path))
    assert not re.search(r"\b(warning|error):", out)
    results = re.findall(r"'Polar218\.(\w+)' depends on axioms: \[([^\]]+)\]", out)
    results += [(name, "") for name in re.findall(
        r"'Polar218\.(\w+)' does not depend on any axioms", out)]
    assert sorted(name for name, _ in results) == sorted(names)
    for name, desc in results:
        assert not desc or set(desc.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, desc)
    print("Lean declarations checked individually", len(results))


def close(x, y, tol=3.e-11):
    x, y = np.asarray(x), np.asarray(y)
    if not np.allclose(x, y, atol=tol, rtol=tol):
        raise AssertionError((np.max(abs(x-y)), x.shape, y.shape))


def mul(x, y):
    a, b = x[..., :1], y[..., :1]
    u, v = x[..., 1:], y[..., 1:]
    return np.concatenate((a*b-(u*v).sum(-1, keepdims=True), a*v+b*u+np.cross(u, v)), -1)


def inv(x):
    return x * [1., -1., -1., -1.]


def shift(x, i, n=-1):
    return np.roll(x, n, axis=i)


def unit(x):
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def faces(u):
    out = {}
    for i, j in combinations(range(4), 2):
        x, y = u[..., i, :], u[..., j, :]
        out[i, j] = (mul(x, shift(y, i))*mul(y, shift(x, j))).sum(-1)
    return out


def gauge(u, g):
    return np.stack([mul(mul(g, u[..., j, :]), inv(shift(g, j)))
                     for j in range(4)], -2)


def axial():
    rng = np.random.default_rng(218)
    num = tested = stars = 0
    err = 0.
    for shape in [(8, 5, 4, 3), (9, 4, 5, 4), (10, 6, 3, 5)]:
        for w in range(3, shape[0]-1):
            # x, t, y, z. A random input is used only as a group word check.
            u = unit(rng.normal(size=shape+(4, 4)))
            f = faces(u)
            g = np.zeros(shape+(4,))
            g[..., 0] = 1
            for i in range(w):
                g[i+1, 0] = mul(g[i, 0], u[i, 0, :, :, 0, :])
            v = gauge(u, g)
            close(v[:w, 0, :, :, 0, :], [1., 0., 0., 0.])
            for k, p in faces(v).items():
                close(p, f[k])
                err = max(err, np.max(abs(p-f[k])))
                tested += p.size
            # NS7 is a different table. Set every x-link to the identity.
            v[..., 0, :] = [1., 0., 0., 0.]
            fv = faces(v)
            for j in (1, 2, 3):
                q = v[..., j, :]
                val = (q*shift(q, 0)).sum(-1)
                close(val, fv[0, j])
                tested += val.size
            for j in (2, 3):
                tlink = v[..., 1, :]
                target = v[:, 0, :, :, j, :]
                out = mul(mul(tlink[:, 0], v[:, 1, :, :, j, :]),
                          inv(shift(tlink, j)[:, 0]))
                back = mul(mul(inv(tlink[:, -1]), v[:, -1, :, :, j, :]),
                           shift(tlink, j)[:, -1])
                expected = (target*(out+back)).sum(-1)
                actual = fv[1, j][:, 0]+fv[1, j][:, -1]
                close(expected, actual)
                err = max(err, np.max(abs(expected-actual)))
                tested += 2*actual.size
            for d in range(4):
                a = tuple(int(rng.integers(n)) for n in shape)
                copy = u.copy()
                copy[a+(d,)] *= -1
                fc = faces(copy)
                indices = []
                for h in range(4):
                    if h != d:
                        b = list(a)
                        b[h] = (b[h]-1) % shape[h]
                        indices += [(tuple(sorted((d, h))), i) for i in (a, tuple(b))]
                loss = sum(f[k][i] for k, i in indices)
                delta = sum((fc[k]-f[k]).sum() for k in f)
                close(delta, -2*loss)
                assert sum(np.sum(abs(fc[k]-f[k]) > 1e-11) for k in f) == 6
                stars += 1
            num += 1
    print("SU(2) axial tables, face checks, six-face flips, max error",
          num, tested, stars, "%.3g" % err)


# All binary linear maps below use exact integer bit sets.
def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length()-1
        mask ^= low


def basis(vals):
    cols = {}
    for v in vals:
        while v:
            i = v.bit_length()
            if i in cols:
                v ^= cols[i]
            else:
                cols[i] = v
                break
    return list(cols.values())


def rank(vals):
    return len(basis(vals))


def span(vals):
    out = [0]
    for v in basis(vals):
        out += [x ^ v for x in out]
    return out


def cubical(n, dim, periodic):
    n = tuple(n)
    return [(v, j) for j in combinations(range(4), dim)
            for v in product(*(range(m+int(not periodic and i not in j))
                               for i, m in enumerate(n)))]


def boundary(cell, n, periodic=True):
    v, j = cell
    for a in j:
        rest = tuple(i for i in j if i != a)
        yield v, rest
        q = list(v)
        q[a] += 1
        if periodic:
            q[a] %= n[a]
        yield tuple(q), rest


def matrix(n, lower, higher, periodic=True):
    index = {c: i for i, c in enumerate(lower)}
    return [sum(1 << index[c] for c in boundary(row, n, periodic)) for row in higher]


def transpose(rows, width):
    cols = [0]*width
    for i, row in enumerate(rows):
        for j in bits(row):
            cols[j] |= 1 << i
    return cols


def torus():
    total = full = masks = decoded = 0
    sizes = []
    rng = np.random.default_rng(21808)
    for n in [(6, 4, 4, 4), (7, 5, 3, 4), (8, 5, 4, 3)]:
        vertices, edges, faces_, cubes = [cubical(n, d, True) for d in range(4)]
        d1 = matrix(n, edges, faces_)
        d2 = matrix(n, faces_, cubes)
        incidences = transpose(d1, len(edges))
        stars = transpose(matrix(n, vertices, edges), len(vertices))
        assert len(faces_) - rank(d1) - rank(d2) == 6
        assert len(edges) - rank(d1) - rank(stars) == 4
        # Representative global flat edge flips and six dual sheets.
        def seam(i, end=None):
            return sum(1 << j for j, (v, d) in enumerate(edges)
                       if d == (i,) and v[i] == 0 and (end is None or v[0] == end))
        primal = stars+[seam(i) for i in range(4)]
        flux = []
        for i, j in combinations(range(4), 2):
            flux.append(sum(1 << h for h, (v, d) in enumerate(faces_)
                            if d == (i, j) and v[i] == v[j] == 0))
        assert all((w & v).bit_count() % 2 == 0 for v in flux for w in d2)
        assert rank(incidences+flux) == len(faces_) - rank(d2)
        assert all(s.bit_count() == 6 for s in incidences)
        assert all(s.bit_count() == 4 for s in transpose(d2, len(faces_)))
        full += len(faces_)
        for stop in range(3, n[0]-1):
            wall_x, wall_y, line = 0, 0, 0
            for h, ((x, t, y, z), (j,)) in enumerate(edges):
                if x == 0 and j:
                    wall_x |= 1 << h
                if x == stop and j:
                    wall_y |= 1 << h
                if t == 0 and ((j == 0 and x < stop) or
                               (j >= 2 and 0 < x < stop)):
                    line |= 1 << h
            graph = line | wall_x | wall_y
            y_twist = seam(1, stop)
            for e, target, extra in [(line, 2, []), (graph, 4, [y_twist])]:
                rows = [m for m in d1 if not m & ~e]
                active = sum(1 << i for i, m in enumerate(d1) if not m & ~e)
                # Exhaust all flat degrees by rank and by explicit extension.
                dim = e.bit_count() - rank(rows)
                assert dim - rank(s & e for s in stars) == target
                assert rank(s & e for s in primal) == dim-len(extra)
                assert rank(s & e for s in primal+extra) == dim
                assert all((m & y_twist).bit_count() % 2 == 0 for m in rows)
                supports = {i: inc & active for i, inc in enumerate(incidences)
                            if inc & active}
                assert min(s.bit_count() for s in supports.values()) >= (3 if not extra else 4)
                for r in rows:
                    assert r & ~line == 0 or r & ~(line | wall_x) == 0 or r & ~(line | wall_y) == 0
                    if r & line and r & ~line:
                        masks += 1
                # A larger set of isolated flips should still have a local inverse.
                nbr = {i: set() for i in supports}
                for r in d1:
                    ids = list(bits(r))
                    for i in ids:
                        if i in nbr:
                            nbr[i].update(j for j in ids if j in nbr)
                for _ in range(8):
                    flips, blocked = set(), set()
                    for i in rng.permutation(list(nbr)).tolist():
                        if i not in blocked:
                            flips.add(i)
                            blocked.update(h for j in nbr[i] for h in nbr[j])
                    syn = 0
                    for i in flips:
                        syn ^= supports[i]
                    assert {i for i, s in supports.items() if not s & ~syn} == flips
                    decoded += len(flips)
                total += len(rows)
            sizes.append(stop)
    print("torus sheets, widths, graph face checks, corners, decoded flips",
          full, len(sizes), total, masks, decoded)


def dual_box(n):
    edges, f, c = [cubical(n, d, False) for d in (1, 2, 3)]
    de = matrix(n, edges, f, False)
    stars = matrix(n, f, c, False)
    # The full closed surface space of this open, contractible dual box.
    all_c = span(stars)
    assert len(all_c) == 1 << (len(f)-rank(de))
    fr = transpose(de, len(edges))
    adj = [0]*len(f)
    for r in fr:
        for i in bits(r):
            adj[i] |= r
    return all_c, stars, adj


def neighborhood(mask, adj):
    out = mask
    for i in bits(mask):
        out |= adj[i]
    return out


def components(mask, adj):
    result = []
    while mask:
        part = mask & -mask
        while True:
            add = neighborhood(part, adj) & mask
            if part == add:
                break
            part = add
        result.append(part)
        mask ^= part
    return result


def tiny_surfaces():
    counts = []
    for g in [1, 2, 3]:
        all_c, stars, _ = dual_box((g, 1, 1, 1))
        assert {c for c in all_c if c and c.bit_count() < 10} == set(stars)
        counts.append((len(all_c), len(stars), sum(c.bit_count() == 10 for c in all_c)))
    print("closed surfaces, size 6, size 10", counts)


def exp_score(mask, energies):
    return math.exp(-sum(energies[i] for i in bits(mask)))


def exchange():
    all_c, stars, adj = dual_box((2, 1, 1, 1))
    starset = set(stars)
    e = [stars[i] for i in (0, 2, 5, 11)]
    fields = [0.04+0.03*(i % 7) for i in range(len(adj))]
    er = {s: exp_score(s, fields) for s in stars}
    p = {s: er[s]/(1+er[s]) for s in stars}
    cw = {c: exp_score(c, fields) for c in all_c}
    comps = {c: set(components(c, adj)) for c in all_c}
    denom = sum(cw.values())
    for g in stars:
        assert sum(w for c, w in cw.items() if g in comps[c])/denom <= p[g]+1e-13
    choices = [frozenset(e[i] for i in bits(j)) for j in range(1 << len(e))]
    prob = {a: math.prod(p[i] if i in a else 1-p[i] for i in e) for a in choices}
    nei = {s: neighborhood(s, adj) for s in stars}
    conflict = {a: any(nei[i] & j for i, j in combinations(a, 2)) for a in choices}
    selected = {c: frozenset(comps[c].intersection(e)) for c in all_c}
    seen = set()
    discrepancy = residual = good = fail = 0.
    changes = passed = 0
    for c in all_c:
        assert all(g in starset or g.bit_count() >= 10 for g in comps[c])
        t = selected[c]
        other = c ^ sum(t)
        for a in choices:
            m = cw[c]*prob[a]/denom
            if conflict[a] or any(nei[i] & other for i in a):
                target = (c, a)
                fail += m
            else:
                target = (other | sum(a), t)
                h, swapped = target
                assert selected[h] == a and (h ^ sum(selected[h])) == other
                assert not conflict[swapped] and not any(nei[i] & other for i in swapped)
                residual = max(residual, abs(cw[c]*prob[a]-cw[h]*prob[swapped]))
                passed += 1
                changes += (h != c)
                good += m
            seen.add(target)
            if selected[target[0]] != a:
                discrepancy += m
    assert len(seen) == len(all_c) * len(choices)
    close(good+fail, 1.)
    assert discrepancy <= fail+1e-12 and residual < 2e-14 and passed > changes > 0
    print("NS23-25 ordered pairs, good, changed, max weight difference",
          len(seen), passed, changes, "%.3g" % residual)



def local_ratio():
    """Exact finite version of the two constrained sums, with open cut faces."""
    all_c, stars, adj = dual_box((1, 1, 1, 1))
    fcount = len(adj)
    complete = (1 << fcount)-1
    ncells = cubical((1, 1, 1, 1), 2, False)
    total = swaps = different = masks = 0
    bias = gap = 0.
    for i in range(0, fcount, 3):
        target = 1 << i
        v, directions = ncells[i]
        q = tuple(x if j in directions else 1-x for j, x in enumerate(v))
        omitted = 1 << ncells.index((q, directions))
        domain = complete ^ omitted
        boundary_mask = neighborhood(omitted, adj)
        assert not (target & boundary_mask)
        local = sorted({m & domain for m in all_c})
        cost = [0.13+abs(math.sin((j+1)*1.11)) for j in range(fcount)]
        weights = {m: exp_score(m, cost) for m in set(all_c+local)}
        zg = sum(weights[c] for c in all_c)
        zl = sum(weights[c] for c in local)
        assert all(g.bit_count() == 6 for g in stars)
        for pins in (0, (1 << ((i+1) % fcount)) & domain,
                     ((1 << ((i+7) % fcount)) | (1 << ((i+15) % fcount))) & domain):
            assert not pins & target
            ca = [c for c in all_c if not c & pins]
            cb = [c for c in local if not c & pins]
            za, zb = sum(weights[c] for c in ca), sum(weights[c] for c in cb)
            assert za <= zg+1e-13 and zb <= zl+1e-13
            qa = sum(weights[c] for c in ca if not (c & target))/za
            qb = sum(weights[c] for c in cb if not (c & target))/zb
            good1 = good2 = bad1 = bad2 = 0.
            left = set(ca)
            right = set(cb)
            for x in ca:
                for y in cb:
                    if x & y & target:
                        continue
                    j = (x | y) & target
                    while True:
                        expanded = neighborhood(j, adj) & (x | y)
                        if expanded == j:
                            break
                        j = expanded
                    w = weights[x]*weights[y]
                    total += 1
                    if j & boundary_mask:
                        bad1 += w * (not x & target)
                        bad2 += w * (not y & target)
                    else:
                        change = (x ^ y) & j
                        x2, y2 = x ^ change, y ^ change
                        assert x2 in left and y2 in right and (x | y) == (x2 | y2)
                        assert x & target == y2 & target and y & target == x2 & target
                        assert abs(w-weights[x2]*weights[y2]) < 1.e-13
                        good1 += w * (not x & target)
                        good2 += w * (not y & target)
                        swaps += int(change != 0)
            close(good1, good2)
            close(good1+bad1, za*zb*qa)
            close(good2+bad2, za*zb*qb)
            err = max(bad1/(good1+bad1), bad2/(good2+bad2))
            assert (1-err)-1e-12 <= qa/qb <= 1/(1-err)+1e-12
            bias = max(bias, abs(qa-qb))
            gap = max(gap, abs(good1-good2))
            different += int(abs(qa-qb) > 1e-12)
            masks += 1
    assert different > 0 and swaps > 0
    print("NS36 masks, pairs, nonidentity swaps, good mass error, actual cut bias",
          masks, total, swaps, "%.3g" % gap, "%.3g" % bias)


def sequential_energy():
    """Verify masked inverse products, including nonempty masks and zero events."""
    family, _, adj = dual_box((1, 1, 1, 1))
    d = len(adj)
    rng = np.random.default_rng(21836)
    n = accepted = 0
    err = 0.
    for _ in range(64):
        cost = rng.uniform(-1.2, 1.4, d)
        wt = {i: exp_score(i, cost) for i in family}
        perm = rng.permutation(d).tolist()
        mask = sum(1 << i for i in perm[:int(rng.integers(0, 6))])
        groups = {}
        for c in family:
            groups.setdefault(c & mask, []).append(c)
        for obs, ids in groups.items():
            assert all(c & mask == obs for c in ids)
            top = max(ids, key=wt.get)
            cur = ids[:]
            exact = sum(wt[c] for c in cur)
            prob = 1.
            for i in perm:
                if mask & (1 << i):
                    continue
                nxt = [c for c in cur if not (c ^ top) & (1 << i)]
                step = sum(wt[c] for c in nxt)/sum(wt[c] for c in cur)
                assert 0 < step <= 1
                prob *= step
                cur = nxt
                n += 1
            assert cur == [top]
            err = max(err, abs(wt[top]/prob/exact-1.))
            accepted += 1
    assert err < 1e-13
    print("NS37 exact reference products, conditional factors, max relative error",
          accepted, n, "%.3g" % err)


def info(p):
    # Coordinates are F, X and Y.
    return np.log(p)+np.log(p.sum((1, 2), keepdims=True))-np.log(
        p.sum(2, keepdims=True))-np.log(p.sum(1, keepdims=True))


def score_check():
    rng = np.random.default_rng(21810)
    pts = checks = 0
    err = 0.
    largest = 0.
    for r in range(40):
        f, x, y = 2+r % 5, 2+(2*r) % 7, 2+(3*r) % 5
        # F has a flat label g, private endpoint coordinates are read in its frame.
        base = np.exp(rng.normal(size=(f, x, y, 2))*2.)
        base /= base.sum()
        raw = np.zeros((f, 4, x, 2, y, 2))
        for j, g, a, b in product(range(f), range(4), range(2), range(2)):
            raw[j, g, :, a, :, b] = np.roll(base[j, :, :, a ^ b],
                                              (g, -g), axis=(0, 1))/8
        sym = (raw+raw[..., ::-1])/2
        close(raw.sum((2, 3)), sym.sum((2, 3)))
        close(raw.sum((4, 5)), sym.sum((4, 5)))
        shape = f*4, x*2, y*2
        j0, j1 = [info(p.reshape(shape)).reshape(raw.shape) for p in (raw, sym)]
        projected = info(base.sum(-1))
        for g in range(4):
            delta = j1[:, g]-np.roll(projected, (g, -g), axis=(1, 2))[:, :, None, :, None]
            err = max(err, np.max(abs(delta)))
        close(j0-j1, np.log(raw/sym))
        close((raw*np.exp(j1-j0)).sum(), 1.)
        largest = max(largest, np.max(j0-j1))
        pts += raw.size
        # NS41 conditional-sector estimate. Sample a nonuniform mixture of 64 tables.
        p = raw.reshape(shape)
        q = rng.random(size=(63,)+shape)
        q /= q.sum(axis=(1, 2, 3), keepdims=True)
        q = (q.sum(axis=0)+p)/64
        ip, iq = info(p), info(q)
        xr, yr = p.sum(2, keepdims=True), q.sum(2, keepdims=True)
        xf = p.sum((1, 2), keepdims=True)
        yf = q.sum((1, 2), keepdims=True)
        xfac = yr*xf/(xr*yf)
        yfac = q.sum(1, keepdims=True)/p.sum(1, keepdims=True)
        close(np.exp(ip-iq), (p/q)*xfac*yfac)
        close((p*xfac).sum(), 1.)
        close((p*yfac).sum(), 1.)
        assert (p*np.sqrt(xfac*yfac)).sum() <= 1+1e-12
        for b, t in product((0., 1., 2., 3.), (.1, 1., 3.)):
            assert p[ip > b+math.log(64)+2*t].sum() <= 64*q[iq > b].sum()+math.exp(-t)
            checks += 1
    assert 0.69 < largest <= math.log(2)+1e-12 and err < 1e-12
    print("NS10 atoms, max score error, largest one-bit loss, NS41 tests",
          pts, "%.3g" % err, "%.9g" % largest, checks)


def q8_twists():
    # Finite group commutator test, using the 1-cell in each direction.
    q8 = np.vstack((np.eye(4), -np.eye(4)))
    grid = np.array(list(product(range(8), repeat=4)))
    u = q8[grid]
    b = []
    for i, j in combinations(range(4), 2):
        x, y = u[:, i], u[:, j]
        b.append((mul(x, y)*mul(y, x)).sum(-1))
    b = np.array(b).T
    twists = np.array(list(product((1., -1.), repeat=6)))
    assert np.array_equal(twists[0], np.ones(6))
    count = 0
    gap = 0.
    for beta in (.3, .8, 1.2):
        z = np.exp(beta*b @ twists.T).mean(0)
        assert np.all(z > 0) and np.all(z <= z[0]+1e-10)
        assert z.sum()/z[0] < 64
        for drop in range(4):
            cols = [h for h, ij in enumerate(combinations(range(4), 2)) if drop in ij]
            for i, t in enumerate(twists):
                a = t.copy()
                a[cols] = 1
                j = np.nonzero(np.all(twists == a, axis=1))[0].item()
                assert z[i] <= z[j]+1e-10
                gap = max(gap, z[i]/z[j]-1)
                count += 1
    print("Q8 fields, twist values, one-axis removals, excess",
          len(grid), len(twists), count, "%.3g" % gap)



def local_closed_weight():
    '''Enumerate the full closed-surface sum and the six/ten-face catalogue.'''
    rng = np.random.default_rng(21849)
    tested = pairs = triples = decompositions = total = 0
    err = worst = 0.
    naive_min = 1.
    naive_max = 1.
    for length in (1, 2):
        all_c, stars, adj = dual_box((length, 1, 1, 1))
        n = len(stars)
        pair = [(i, j) for i, j in combinations(range(n), 2) if stars[i] & stars[j]]
        tens = [stars[i] ^ stars[j] for i, j in pair]
        assert len(tens) == len(set(tens))
        assert set(tens) == {c for c in all_c if c.bit_count() == 10}
        assert not any(c.bit_count() == 11 for c in all_c)
        cat = stars + tens
        focus = [(i, j, n+h) for h, (i, j) in enumerate(pair)]
        special = {tuple(sorted(t)) for g in focus for t in combinations(g, 2)}
        assert len(special) == 3*len(focus)
        inc = {(i, j) for i, j in combinations(range(len(cat)), 2)
               if neighborhood(cat[i], adj) & cat[j]}
        assert special <= inc
        ordinary = sorted(inc-special)
        gates = focus+ordinary
        degree = [set() for _ in cat]
        for i, j in inc:
            degree[i].add(j)
            degree[j].add(i)
        indep = []
        def visit(active, todo):
            indep.append(tuple(active))
            while todo:
                h = todo.pop()
                visit(active+[h], [i for i in todo if i not in degree[h]])
        visit([], list(range(len(cat))))
        selected = {sum(cat[h] for h in ids) for ids in indep}
        assert len(selected) == len(indep)
        assert selected == {c for c in all_c
                            if all(m.bit_count() < 12 for m in components(c, adj))}
        total += len(all_c)
        decompositions += len(selected)
        nei = [set() for _ in cat]
        terms = {}
        for gate in gates:
            adjacent = set.union(*(nei[i] for i in gate))-set(gate)
            for i, j in combinations(gate, 2):
                for l in adjacent:
                    h = tuple(sorted((i, j, l)))
                    terms[h] = terms.get(h, 0)+1
            for i in gate:
                nei[i].update(set(gate)-{i})
        assert set(terms).isdisjoint(map(tuple, focus))
        idx = np.array(list(terms), dtype=int)
        multi = np.array(list(terms.values()))
        assert idx.shape == (len(terms), 3)
        triples += int(multi.sum())
        pairs += len(ordinary)
        def rows(vals):
            return np.array([[float(bool(c & (1 << j))) for j in range(len(adj))]
                             for c in vals])
        full = rows(all_c)
        mat = rows(cat)
        unions = rows([cat[i] | cat[j] for i, j in ordinary])
        ordinary_idx = np.array(ordinary)
        star_triples = [tuple(h) for h in idx if h.max() < n]
        star_unions = rows([cat[a] | cat[b] | cat[c] for a, b, c in star_triples])
        for bt in range(24):
            b = rng.uniform(-1., 1., len(adj))
            if bt == 0:
                b = np.ones(len(adj))
            if bt == 1:
                i, j = pair[0]
                b = np.ones(len(adj))
                for k in bits(stars[i] | stars[j]):
                    b[k] = -.99 if (stars[i] & stars[j]) & (1 << k) else .20
            b0 = b*(1-2*full[(full @ b).argmin()])
            a = mat @ b0
            assert a.min() > -2.e-13
            # Every ordinary pair already gives 12. Three stars give 12 directly.
            assert (unions @ (1-b0)+a[ordinary_idx].sum(1)).min() >= 12-1.e-11
            if star_triples:
                assert (star_unions @ (1-b0)+a[np.array(star_triples)].sum(1)).min() >= 12-1.e-11
            beta = .8 if bt < 2 else float(rng.uniform(.1, 1.9))
            w = np.exp(-2*beta*a)
            p = w/(1+w)
            z = sum(math.prod(w[h] for h in c) for c in indep)
            big = np.exp(-2*beta*(full @ b0)).sum()
            assert z <= big+1.e-10
            naive = math.prod(1+w[:n])
            naive_min = min(naive_min, naive/big)
            naive_max = max(naive_max, naive/big)
            correction = naive
            qtotal = math.prod(1+w)
            for i, j, t in focus:
                f = (cat[i] & cat[j]).bit_length()-1
                assert f >= 0
                v = 1+p[i]*p[j]*math.expm1(4*beta*b0[f])
                e = (1+w[i]+w[j]+w[t])/((1+w[i])*(1+w[j]))
                err = max(err, abs(v-e))
                correction *= v
                qtotal *= e/(1+w[t])
            for i, j in ordinary:
                correction *= 1-p[i]*p[j]
                qtotal *= 1-p[i]*p[j]
            close(correction, qtotal)
            assert 0 < correction <= z+1.e-10
            excess = math.log(z/correction)
            rhs = 2*(p[idx].prod(1) @ multi)
            assert -1.e-10 <= excess <= rhs+1.e-10
            worst = max(worst, excess)
            tested += 1
    assert err < 1.e-12
    assert naive_min < 1. and naive_max > 1.
    print("NS43-50 full sums, disjoint states, ordinary pairs, triple terms, fields",
          total, decompositions, pairs, triples, tested)
    print("triangle error, largest log ratio, uncorrected min/max ratio",
          "%.3g" % err, "%.6g" % worst, "%.6g" % naive_min, "%.6g" % naive_max)


def adj(q):
    a = q[..., 0]
    v = q[..., 1:]
    skew = np.zeros(q.shape[:-1]+(3, 3))
    skew[..., 2, 1], skew[..., 0, 2], skew[..., 1, 0] = np.moveaxis(v, -1, 0)
    skew -= np.swapaxes(skew.copy(), -1, -2)
    return ((2*a*a-1)[..., None, None]*np.eye(3)
            + 2*v[..., :, None]*v[..., None, :] + 2*a[..., None, None]*skew)


def quat_trace(q):
    return 4*abs(q[..., 0])**2-1


def frame_loops():
    rng = np.random.default_rng(21851)
    rot_err = gram_err = 0.
    frame_count = word_count = recovered = 0
    for _ in range(9):
        shape = (4, 3, 5, 5)
        links = unit(rng.normal(size=shape+(4, 4)))
        g = unit(rng.normal(size=shape+(4,)))
        def make(u):
            # Three oriented yz squares based at each lattice point.
            words = []
            for sy, sz in ((1, 1), (-1, 1), (1, -1)):
                y = u[..., 2, :]
                z = u[..., 3, :]
                if sy < 0:
                    y = inv(shift(y, 2, 1))
                if sz < 0:
                    z = inv(shift(z, 3, 1))
                words.append(mul(mul(y, shift(z, 2, -sy)), inv(mul(z, shift(y, 3, -sz)))))
            arr = np.stack(words, -2)
            v = 2*arr[..., 0:1]*arr[..., 1:]
            a, b = v[..., 0, :], v[..., 1, :]
            col1 = unit(a)
            col3 = unit(np.cross(a, b))
            col2 = np.cross(col3, col1)
            return arr, v, np.stack([col1, col2, col3], -1)
        q, v, frame = make(links)
        _, _, moved = make(gauge(links, g))
        close(moved, adj(g) @ frame, 1.e-11)
        direct = v @ np.swapaxes(v, -1, -2)
        sq = np.zeros_like(direct)
        tr = np.zeros(shape)
        for i, j in product(range(3), repeat=2):
            a, b = q[..., i, :], q[..., j, :]
            for ea, eb in product((0, 1), repeat=2):
                x = mul(inv(a) if ea else a, inv(b) if eb else b)
                sq[..., i, j] -= (-1)**(ea+eb)*quat_trace(x)/8
                word_count += x[..., 0].size
        for mask in range(8):
            x, y, z = (inv(q[..., h, :]) if mask >> h & 1 else q[..., h, :] for h in range(3))
            tr -= (-1)**mask.bit_count()*quat_trace(mul(mul(x, y), z))/8
            word_count += x[..., 0].size
        gram_err = max(gram_err, np.max(abs(direct-sq)), np.max(abs(tr-np.linalg.det(v))))
        # The positive first two basis vectors and the determinant fix the local frame.
        safe = np.abs(tr) > .03
        canonical = np.zeros_like(v)
        canonical[safe] = np.linalg.cholesky(sq[safe])
        canonical[..., 2, 2] *= np.sign(tr)
        close(canonical[safe], (v @ frame)[safe], 1e-9)
        frame_count += np.sum(safe)
        for d in range(4):
            e = links[..., d, :]
            qnext = shift(q, d)
            pairs = np.zeros_like(sq)
            for i, j in product(range(3), repeat=2):
                a, b = q[..., i, :], qnext[..., j, :]
                for ea, eb in product((0, 1), repeat=2):
                    q1 = mul(inv(a) if ea else a, e)
                    q2 = mul(inv(b) if eb else b, inv(e))
                    pairs[..., i, j] -= (-1)**(ea+eb)*quat_trace(mul(q1, q2))/8
                    word_count += q1[..., 0].size
            ok = safe & shift(safe, d)
            right = shift(canonical, d)[ok]
            lhs = np.linalg.solve(canonical[ok], pairs[ok])
            recon = np.swapaxes(np.linalg.solve(right, np.swapaxes(lhs, -1, -2)), -1, -2)
            true = (np.swapaxes(frame, -1, -2) @ adj(e) @ shift(frame, d))[ok]
            rot_err = max(rot_err, np.max(abs(recon-true)))
            recovered += np.sum(ok)
            if d == 0:
                # Invert the dangling-edge frame convention.
                close(adj(e)[ok] @ shift(frame, d)[ok] @ np.swapaxes(true, -1, -2),
                      frame[ok], 1e-9)
    assert rot_err < 2e-10 and gram_err < 2e-13
    print("NS51 absolute word traces, frames, edge reconstructions, max errors",
          word_count, frame_count, recovered, "%.3g" % gram_err, "%.3g" % rot_err)


def row_budget():
    rng = np.random.default_rng(21853)
    n = (8, 5, 4, 5)
    vertex, edges, faces_ = (cubical(n, j, True) for j in (0, 1, 2))
    assert len(vertex) == math.prod(n)
    rows = matrix(n, edges, faces_)
    core = sum(1 << i for i, ((x, t, y, z), (d,)) in enumerate(edges)
               if t == 0 and ((d == 0 and 0 < x < 6) or (d >= 2 and 0 < x < 7)))
    ids = [i for i, v in enumerate(rows) if not v & ~core]
    pos = {i: h for h, i in enumerate(ids)}
    edge_ids = list(bits(core))
    src = transpose([rows[i] for i in ids], len(edges))
    smallest = maxgap = 0.
    checks = nsub = 0
    for _ in range(16):
        u = unit(rng.normal(size=n+(4, 4)))
        b = faces(u)
        def shifted(v, s):
            return (v[0], s, v[2], v[3])
        d0 = np.array([1-b[j][v] for i, (v, j) in enumerate(faces_) if i in pos])
        assert d0.size == len(ids)
        for sign in (1, -1):
            dt = np.array([1-b[j][shifted(v, sign)]
                           for i, (v, j) in enumerate(faces_) if i in pos])
            dc = np.array([1-b[tuple(sorted((1, j)))][shifted(v, min(0, sign))]
                           if j != 1 else 0. for v, (j,) in edges])
            for h, i in enumerate(ids):
                r = math.sqrt(dt[h])+sum(math.sqrt(dc[e]) for e in bits(rows[i]))
                assert math.sqrt(d0[h]) <= r+1e-13
                checks += 1
            for j in range(24):
                if j < 12:
                    group = list(bits(src[int(rng.choice(edge_ids))]))
                else:
                    group = rng.choice(len(ids), j-7, replace=False).tolist()
                group_edges = sorted({e for h in group for e in bits(rows[ids[h]])})
                m = len(group)
                mm = np.array([[int(bool(rows[ids[h]] & (1 << e))) for e in group_edges]
                               for h in group])
                cap = np.linalg.eigvalsh(mm @ mm.T)[-1]
                maxgap = max(maxgap, cap-(m+3))
                assert 3 <= m and cap <= m+3+1e-12
                v = dt[group].sum()+dc[group_edges].sum()
                assert d0[group].sum() <= (m+4)*v+1e-12
                smallest = max(smallest, d0[group].sum()/((m+4)*v))
                nsub += 1
    b0 = 11/(3*math.pi**2)
    def alpha(j):
        return j*(1+2/(j+4))
    assert alpha(7)*b0 > 3 and alpha(5)*b0 > 2
    assert 3-5*b0 > 2-alpha(3)*b0
    print("NS53 one-side tests, subsets, max matrix excess, row exponent",
          checks, nsub, "%.3g" % maxgap, "%.8f" % (3-alpha(4)*b0))


def multi_report():
    from itertools import permutations
    rng = np.random.default_rng(21855)
    total = tests = 0
    max_info = 0.
    for m in [2, 3, 4]:
        perms = np.array(list(permutations(range(m))))
        ind = perms[:, :, None] == np.arange(m)
        def topics(n):
            values = np.array(list(product(range(n), repeat=m)))
            return np.repeat(values, len(values), axis=0), np.tile(values, (len(values), 1))
        def conditional(t, x, y):
            w = np.array([np.prod(t[x, y[:, r]], axis=1) for r in perms])
            pm = w.mean(0)
            close(pm.sum(), 1.)
            return pm, w/w.sum(0)
        def retained(p):
            xx, yy = topics(2)
            c = 0.
            for f in range(2):
                q = p[f].sum()
                pm, posterior = conditional(p[f]/q, xx, yy)
                v = np.tensordot(posterior, ind, axes=(0, 0))
                c += q*(pm @ np.square(v).sum((1, 2)))/m
            return c
        fullx, fully = topics(4)
        for j in range(3):
            base = np.exp(rng.normal(size=(2, 2, 2)))
            base /= base.sum()
            odd = rng.uniform(.02, .98, size=base.shape)
            raw = np.zeros((2, 4, 4))
            for i, k in product(range(2), repeat=2):
                raw[:, i::2, k::2] = base*(odd if i != k else 1-odd)/2
            close(raw.sum(), 1.)
            mi = 0.
            for f in (0, 1):
                freq = base[f].sum()
                pm, post = conditional(raw[f]/freq, fullx, fully)
                xx, yy = fullx//2, fully//2
                w = np.array([np.prod(base[f][xx, yy[:, r]], axis=1) for r in perms])
                masked = w/w.sum(0)
                mi += freq*(pm @ (post*np.log(post/masked)).sum(0))
                total += post.size
            assert -1.e-12 <= mi <= m*math.log(2)
            max_info = max(max_info, mi/m)
            mod = base*(1+1e-4*rng.random(base.shape))
            mod /= mod.sum()
            delta = np.abs(mod-base).sum()/2
            cost = 5*(2*m+1)*delta
            val = retained(mod)
            assert abs(val-retained(base)) <= cost
            jraw = info(raw)
            for a, b, v in product((.1, 1., 2.), (.2, 1.5), (.5, 2.)):
                assert raw[jraw > a+math.log(2)].sum()-(m-1)*math.exp(-a)-cost <= val
                assert (val <= raw[jraw > b-v].sum()+math.exp(-v)
                        +4/math.log(5)*math.sqrt(math.exp(b)/m)+cost)
                tests += 1
    print("NS55-56 true-permutation atoms, thresholds, largest extra nats per pair",
          total, tests, "%.6g" % max_info)

def controls():
    ang = np.arange(4096)*(2*math.pi/4096)
    trig = np.cos(np.outer(ang, np.arange(13)))
    last = None
    checked = 0
    for beta in np.geomspace(3., 90., 36):
        coeff = np.exp(beta*(np.cos(ang)-1)) @ trig
        ratios = coeff[1:]/coeff[:-1]
        assert np.all((0 < ratios) & (ratios < 1))
        if last is not None:
            assert np.all(ratios >= last-1e-9)
        last = ratios
        checked += len(ratios)
    b = 11/(3*math.pi**2)
    assert 3/10 < 1/3 < b < 2/5
    for k in [2**j for j in range(4, 25)]:
        square = 2*k*math.asinh(math.sin(math.pi/k))
        tube = 2*k*math.asinh(math.sin(math.pi/k**2))
        assert 0 < 2*math.pi-square < 25/k**2
        assert 0 < tube <= (2*math.pi/k)*(1+1e-13) and 2*math.pi/k-tube <= 25/k**5+1e-14
        assert 4*math.sin(math.pi/(4*k))**2 < 1/(b*math.log(k))
        close(8*math.sin(math.pi/4)**2, 4.)
        close(math.exp(-k*(3/k)), math.exp(-3.))
        assert 1/k < .1
    print("U(1) ratios, fixed scales, slope exponents",
          checked, 21, *(round(a, 8) for a in (3-10*b, 3-6*b, 4-10*b)))


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    axial()
    torus()
    tiny_surfaces()
    exchange()
    local_ratio()
    sequential_energy()
    score_check()
    q8_twists()
    local_closed_weight()
    frame_loops()
    row_budget()
    multi_report()
    controls()
    if sys.argv[1:]:
        audit()
    print("NS218 finite checks passed")


if __name__ == "__main__":
    main()

