"""Finite tests for DTX1–88. No sampling or production trajectories."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import asinh, exp, pi, prod, sin, sqrt, tanh
import os
from pathlib import Path
import re
import subprocess
import sys

for key in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RESIDUALS = Counter()


def close(where, a, b, tol=3.e-10):
    a, b = np.asarray(a), np.asarray(b)
    e = float(np.max(np.abs(a-b)) / max(1., np.max(np.abs(b))))
    assert e < tol, (where, e, a, b)
    RESIDUALS[where] = max(e, RESIDUALS[where])


def le(a, b):
    assert np.all(np.asarray(a) <= np.asarray(b)+1.e-9*(1+np.abs(b))), (a, b)


def metadata():
    s = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{DTX(\d+)\}", s)
    assert list(map(int, tags)) == list(range(1, 89)), tags
    assert not re.search(r"[\x00-\x09\x0b-\x1f]", s)
    for link in re.findall(r"\]\(([^ #)]+\.(?:md|py|lean))(?:#[^)]*)?\)", s):
        assert (HERE/link).is_file(), link
    for op, cl in ((r"\[", r"\]"), (r"\(", r"\)")):
        assert s.count(op) == s.count(cl)
        for expr in re.findall(re.escape(op)+"(.*?)"+re.escape(cl), s, re.S):
            assert expr.count("{") == expr.count("}"), expr
    for section in set(re.findall(r"\\begin\{(\w+)\}", s)):
        assert s.count(r"\begin{"+section+"}") == s.count(r"\end{"+section+"}")
    assert s.count("~~~") % 2 == 0
    print("Text         88 ordered tags, delimiters, local links")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    cache = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert cache, "Cached Mathlib libraries required"
    path = HERE/"Audit.lean"
    source = path.read_text()
    assert not re.search(r"\b(?:admit|sorry|sorryAx|unsafe|axiom|set_option)\b", source)
    names = sorted(re.findall(r"^theorem (\w+)", source, re.M))
    assert len(set(names)) == len(names) == 110
    result = subprocess.run(["elan", "run", tc, "lean", "-j2", "-DwarningAsError=true",
                             str(path)], cwd=HERE, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))))
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    axioms = re.findall(r"'Twist183\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    axioms += [(n, "") for n in re.findall(
        r"'Twist183\.(\w+)' does not depend on any axioms", result.stdout)]
    assert names == sorted(n for n, _ in axioms), result.stdout
    for n, used in axioms:
        assert not used or set(used.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print("Lean         110 declarations, cached 4.32.0, standard axioms only")


def normalize(table):
    total = sum(table.values())
    return Counter({key: F(mass, total) for key, mass in table.items() if mass})


def overlap(table, k=1):
    # Works for arbitrary total mass. Missing cells in a Counter have value zero.
    return sum(min(x*y, k*table[a, d]*table[c, b])
               for (a, b), x in table.items() for (c, d), y in table.items())


def both_marginals(table):
    p, q = Counter(), Counter()
    for (i, j), w in table.items():
        p[i] += w
        q[j] += w
    return p, q


def true_experiment(hidden, conditional):
    """Each hidden state has a law on the label, the strip and its remainder.
    The opposite half is an independent draw with the same law. Replication
    keeps the hidden state, the first strip and the first label."""
    truth, pair, p, uval, tval = (Counter() for _ in range(5))
    V = defaultdict(Counter)
    for w, pw in hidden.items():
        mu = conditional[w]
        for (j, u, v), m in mu.items():
            V[w, j, u][v] += m
            p[j] += pw*m
            uval[u] += pw*m
            tval[u+v] += pw*m
        for ((j, u, v), m), ((i, a, c), n) in product(mu.items(), repeat=2):
            truth[u+v+a+c, j] += pw*m*n
            pair[u, a+c] += pw*m*n
    assert both_marginals(pair) == (uval, tval)
    totals, priors = both_marginals(truth)
    assert priors == p
    decode = {x: max(p, key=lambda j: truth[x, j]) for x in totals}
    delta = sum(z for (x, j), z in truth.items() if decode[x] != j)
    Q = 1-sum(z*z/totals[x] for (x, j), z in truth.items())
    assert delta <= Q <= 2*delta and sum(p.values()) == 1
    p2 = sum(v*v for v in p.values())
    s = Counter()
    # The decoder has an arbitrary measurable completion off the support.
    for (a, m), (b, n) in product(tval.items(), repeat=2):
        s[decode.get(a+b, 0)] += m*n
    obs, correct = defaultdict(Counter), defaultdict(Counter)
    teacher, check1, check2 = Counter(), Counter(), Counter()
    for (w, j, u), law in V.items():
        total_m = sum(law.values())
        prob = hidden[w]*total_m
        teacher[u, j] += prob
        replica = Counter()
        for r, kr in normalize(law).items():
            for (i, a, b), mass in conditional[w].items():
                replica[(r, a+b), i] += kr*mass
        for ((x, i), mx), ((y, k), my) in product(replica.items(), repeat=2):
            mass = prob*mx*my
            obs[u][x, y] += mass
            check1[u+sum(x), i] += mass
            check2[x[1]+y[1], i] += mass
            if decode[u+sum(x)] == decode[u+sum(y)] == j:
                correct[u][x, y] += mass
    assert check1 == check2 == truth
    pre = Counter({(u, v): pair[u, v]/(uval[u]*tval[v]) for u in uval for v in tval})
    nshots = 0
    for r in (F(1, 2), F(1), F(5, 4), F(2)):
        t = sum(m for k, m in pair.items() if pre[k] > r)
        nu = {u: sum(pair[u, v] for v in tval if pre[u, v] > r)/pu
              for u, pu in uval.items()}
        assert t == sum(m*nu[u] for u, m in uval.items())
        fmean = sum(m*(2*nu[u]**2-nu[u]**4) for u, m in uval.items())
        assert fmean <= 2*t-t*t
        var = sum(m*(nu[u]-t)**2 for u, m in uval.items())
        defect = sum(m*nu[u]*(2+nu[u])*(1-nu[u])**2 for u, m in uval.items())
        assert 1 == (1-t)**2+fmean+var+defect
        for a in (1, 4):
            assert overlap(pair, a) <= (1-t)**2+2*a/r
        for rootb in (1, 2):
            b = rootb**2
            H, miss, diff, same, majority, shared = [F(0)]*6
            lows = [F(0)]*4
            for u, pu in uval.items():
                table, ok = obs[u], correct[u]
                assert sum(table.values()) == pu
                H += overlap(table, b)/pu
                a2 = sum(w for (x, y), w in table.items()
                         if pre[u, x[1]] > r and pre[u, y[1]] > r)/pu
                assert a2 >= nu[u]**2
                majority += pu*(2*nu[u]**2-a2**2)
                for ((v, w), m), ((y, z), n) in product(table.items(), repeat=2):
                    xi = min(m*n, b*table[v, z]*table[y, w])/pu
                    if not xi:
                        continue
                    good = xi*ok[v, w]*ok[y, z]/(m*n)
                    miss += xi-good
                    if not good:
                        continue
                    j = decode[u+sum(v)]
                    if j != decode[u+sum(y)]:
                        diff += good
                        continue
                    for idx, (c, d) in enumerate(((v, w), (y, z), (v, z), (y, w))):
                        if decode.get(c[1]+d[1], 0) != j:
                            continue
                        if max(pre[u, c[1]], pre[u, d[1]]) <= r:
                            lows[idx] += good
                    high = [pre[u, a[1]] > r for a in (v, w, y, z)]
                    cover = (high[0] and high[2]) or (high[1] and high[3])
                    assert cover == all(high[i] or high[jj] for i in (0, 2) for jj in (1, 3))
                    if cover:
                        shared += good
                    same += good
            assert H == miss+diff+same
            assert miss <= 4*delta and diff <= 2*rootb*delta
            assert shared <= majority <= fmean
            for idx, value in enumerate(lows):
                assert value**2 <= (b if idx < 2 else 1)*r*r*p2
            assert max(F(0), H-(1-(1-t)**2)-(6+2*rootb)*delta)**2 <= r*r*b*p2
            assert max(F(0), H-fmean-(8+2*rootb+4*b)*delta)**2 <= (
                2*(1+rootb)*r)**2*p2
            nshots += 1
    return nshots


def rational_tests():
    count = 0
    for z in range(6):
        prior = normalize({i: (z+1)*(i+1)+1 for i in range(3)})
        data = {}
        for w in prior:
            law = Counter()
            for u, r in product(range(2), repeat=2):
                key = ((u+r+w*z) % 3, u, r)
                law[key] += 1+((u+2*r+4)*(z+w+1) % 13)**2
            data[w] = normalize(law)
        count += true_experiment(prior, data)
    # Atomic diagonal and one row with a nontrivial remainder.
    for z in range(4):
        prior = normalize({i: 1 for i in range(4)})
        data = {i: normalize({(i, 10*i, 0): z+1, (i, 10*i, 1): 3}) for i in prior}
        count += true_experiment(prior, data)
    print("Conditional ", count, "exact two-table tests with four-cell routing")


def tv(p, q):
    return sum(abs(p[t]-q[t]) for t in p.keys() | q.keys())/2


def replicate(p, j):
    a = both_marginals(p)[0]
    out = Counter()
    for u, pu in a.items():
        row = {v: m/pu for (i, v), m in p.items() if i == u}
        for vs in product(row, repeat=j):
            t = pu
            for v in vs:
                t *= row[v]
            out[u, vs] = t
    return out


def bins():
    n = 0
    for z in range(15):
        p = normalize({(i, j): (2*i+z*j+3) % 7 for i, j in product(range(4), repeat=2)})
        q = normalize({(i, j): (3*i+(z+1)*j) % 5 for i, j in product(range(4), repeat=2)})
        for j in (2, 3, 4):
            a, b = replicate(p, j), replicate(q, j)
            assert sum(a.values()) == sum(b.values()) == 1
            assert tv(a, b) <= (1+2*j)*tv(p, q)
            n += 1
        for k in (1, 4, 16):
            assert abs(overlap(p, k)-overlap(q, k)) <= 2*(1+k)*tv(p, q)
    bad = 0
    for z in range(48):
        # Lengths in sixteenths of a bin in the jitter argument.
        colors = [(i*i+z*i+5*i**3) % 17 % 3 for i in range(-80, 80)]
        for shift in range(-24, 25):
            local = Counter(colors[80+shift-32:80+shift+32])
            guess = local.most_common(1)[0][0]
            for y in range(3):
                if guess != y:
                    assert sum(a != y for a in colors[16:144]) >= 32
                    bad += 1
    print("Binning     ", n, "conditional lifts and", bad, "jitter inclusions")


def affine():
    triples = pairs = quads = 0
    for q in (2, 3, 5):
        for v in (0, 2):
            # Weights have denominator 3q. One informative symbol or one
            # of q points. The pair sum is represented by its sorted digits.
            G2, G3, G4, pred = Counter(), Counter(), Counter(), Counter()
            for a, c in product(range(q), repeat=2):
                row = {q+x*q+(a*x+c) % q: 3-v for x in range(q)}
                if v:
                    row[a] = v*q
                local = Counter()
                for i, j in product(row, repeat=2):
                    s = tuple(sorted((i, j)))
                    assert 4**i+4**j == sum(4**t for t in s)
                    G2[i, j] += row[i]*row[j]
                    pred[s, a] += row[i]*row[j]
                    local[s] += row[i]*row[j]
                    if q <= 3:
                        for t, r in row.items():
                            G3[(i, j), t] += row[i]*row[j]*r
                if q <= 3:
                    for i, j in product(local, repeat=2):
                        G4[i, j] += local[i]*local[j]
            mass = sum(G2.values())
            outcomes = both_marginals(pred)[0]
            d = 1-F(sum(max(pred[s, a] for a in range(q)) for s in outcomes), mass)
            assert d <= F((3-v)**2, 9*q)
            if v == 0:
                assert F(overlap(G2), mass**2) >= 1-F(4, q)
                pairs += len(G2)**2
            if q <= 3:
                h3 = F(overlap(G3), sum(G3.values())**2)
                assert h3 >= (F(v, 3)**2*(1-F(v, 3)))**2
                triples += len(G3)**2
                for k in (1, q*q):
                    h4 = F(overlap(G4, k), sum(G4.values())**2)
                    assert h4 <= F(1, q)+4*(2+F(int(sqrt(k)), q))*d
                    quads += len(G4)**2
    assert (F(2, 3)**2*F(1, 3))**2 == F(16, 729)
    print("Incidence   ", pairs, "pair,", triples, "triple and", quads, "four-copy cells")


def critical():
    # Directly sum the two hidden types for two finite fields.
    eps, v = F(1, 100), F(1, 10)
    value = (1-eps)**2*((1-v)**4+4*v*(1-v)**3+v)
    assert value == F(102685077, 10**8) > 1
    operations = 0
    for q in (2, 3):
        m = q*q
        pair, one = Counter(), Counter()
        for s, b in product(range(q), repeat=2):
            for typ in (0, 1):
                params = product(range(q), repeat=3) if typ else [(0, 0, 0)]
                for c, d, h0 in params:
                    A = (s, b)
                    state = (eps/q**3 if typ else 1-eps)/m
                    if typ:
                        points = [(x, (s*x+c) % q, z, (b*z+d) % q, h0)
                                  for x, z in product(range(q), repeat=2)]
                    else:
                        points = [(x, (s*x+b) % q, z, w, h)
                                  for x, z, w, h in product(range(q), repeat=4)]
                    t = (1-v)/len(points)
                    one[A] += state*v
                    for p in points:
                        one[p] += state*t
                        pair[A, p] += state*v*t
                    if not typ:
                        # For distinct x,h the type-1 contribution is zero.
                        for p, y in product(points, repeat=2):
                            if p[0] != y[0] and p[4] != y[4]:
                                pair[p, y] += state*t*t
        assert sum(one.values()) == 1
        for (a, p), z in pair.items():
            ratio = z/(one[a]*one[p])
            if len(a) == 2:
                s, b = a
                assert ratio == eps+(1-eps)*q*(p[1] == (s*p[0]+b) % q)
            else:
                assert a[0] != p[0] and a[4] != p[4] and ratio == 1-eps
            operations += 1
    print("Critical    ", operations, "exact likelihood cells, limiting lower bound", value)


def mul(a, b):
    # Real component first. Quaternion multiplication uses the ordered cross product.
    r, u = a[..., :1], a[..., 1:]
    s, v = b[..., :1], b[..., 1:]
    return np.concatenate((r*s-np.sum(u*v, axis=-1, keepdims=True),
                           r*v+s*u+np.cross(u, v)), axis=-1)


def raw_plaquettes(field):
    conj = np.array([1., -1., -1., -1.])
    result = []
    for i, j in combinations(range(4), 2):
        a, b = field[..., i, :], field[..., j, :]
        path = mul(mul(a, np.roll(b, -1, axis=i)),
                   mul(np.roll(a, -1, axis=j)*conj, b*conj))
        result.append(1-path[..., 0])
    return np.stack(result)


def layer_totals(faces, axis):
    other = tuple(i for i in range(4) if i != axis)
    total = np.zeros(faces.shape[1])
    for plane, y in zip(combinations(range(4), 2), faces):
        v = y.sum(axis=other)
        total += v if axis in plane else (v+np.roll(v, -1))/2
    return total


def mirror(field, i, center):
    L = field.shape[0]
    out = np.take(field, (2*center-np.arange(L)) % L, axis=i)
    link = out[..., i, :]
    link[...] = np.roll(link, -1, axis=i)*np.array([1, -1, -1, -1])
    return out


def triangle(t):
    return 1-4*np.abs((t+.5) % 1-.5)


def wilson():
    L = 8
    beta = 5.
    phases = np.arange(4*4*L**4).reshape(*((L,)*4), 4, 4)+1
    field = np.sin(.063*phases**1.1)+np.cos(.307*phases+.1)
    field /= np.linalg.norm(field, axis=-1, keepdims=True)
    original = raw_plaquettes(field)
    grids = np.arange(L)
    scale = beta/L**2
    times = (grids+.5)/L
    watches = (triangle(times), triangle(times-.25))
    nmirror = nstars = nweights = 0
    for axis in range(4):
        layers = layer_totals(original, axis)
        close("cell sum", layers.sum(), original.sum())
        for center in range(L//2):
            refl = mirror(field, axis, center)
            close("involution", mirror(refl, axis, center), field)
            close("layers", layer_totals(raw_plaquettes(refl), axis),
                  layers[(2*center-1-grids) % L])
            nmirror += 1
        inside = (grids+1) % L < 2
        active = (grids+L//4) % L < L//2
        U = layers[inside].sum()
        R = layers[active & ~inside].sum()
        T = layers[~active].sum()
        close("strip", U+R+T, original.sum())
        # Reflect the whole first half, checking that the tangential boundary
        # links shared with its copy are kept at their actual values.
        twin = mirror(field, axis, L//4)
        sym = field.copy()
        pos = np.indices((L,)*4)[axis]
        for direct in range(4):
            mask = ((pos-L//4) % L < L//2) if direct == axis else (
                ((pos-L//4) % L > 0) & ((pos-L//4) % L < L//2))
            sym[..., direct, :][mask] = twin[..., direct, :][mask]
        ysym = layer_totals(raw_plaquettes(sym), axis)
        close("fold", ysym[~active].sum(), U+R)
        close("folded field", mirror(sym, axis, L//4), sym)
        # For one actual link, recover the linear part of the six-staple
        # energy from four unit quaternions and their negatives. Reflect the
        # link in a hyperplane preserving the staple inner product.
        for direct in range(4):
            coord = [1, 3, 5, 7]
            coord[axis] = 2
            idx = tuple(coord)+(direct,)
            energies = []
            test = field.copy()
            for q in np.vstack((np.eye(4), -np.eye(4))):
                test[idx] = q
                energies.append((raw_plaquettes(test)-original).sum())
            staple = (np.array(energies[4:])-np.array(energies[:4]))/2
            normal = field[idx]-staple*np.dot(staple, field[idx])/np.dot(staple, staple)
            test[idx] = field[idx]-2*normal
            close("repolarization", [np.linalg.norm(test[idx]), np.dot(test[idx], staple)],
                  [1., np.dot(field[idx], staple)])
            delta = raw_plaquettes(test)-original
            changed = np.abs(delta) > 1.e-10
            assert np.sum(changed) == 6
            charge = beta*original[changed].sum()
            close("star balance", beta*delta[changed].sum(), 0.)
            close("star bound", np.linalg.norm(test[idx]), 1.)
            shifts = layer_totals(delta, axis)
            for weight in watches:
                move = scale*np.dot(weight, shifts)
                le(abs(move), 2*4*charge/L**3)
                nweights += 1
            nstars += 1
    n = 0
    for ll in range(32, 513, 8):
        for m in (ll//4, 2*(ll//6), ll//2):
            assert ll//4 <= m <= ll//2 and m % 2 == 0
            assert m+2*(ll//4-m//2)+ll//2 == ll
            if m < ll//2:
                assert ll//4-m//2 >= ll/12
            n += 1
    print("Wilson      ", original.size, "faces,", nmirror, "mirrors,", nstars,
          "conserved stars,", nweights, "updates of weights,", n, "geometries")


def strict_tail(values, masses, r):
    return masses[np.abs(values) > r].sum()


def waves():
    # Exhaust all 2^L closed paths. Integer edge weights are symmetric.
    checks = paths_checked = 0
    for L in (8, 16):
        indices = np.arange(L)
        paths = (np.arange(2**L)[:, None] >> indices) & 1
        nxt = np.roll(paths, -1, axis=1)
        costs = np.array([[0, 7], [7, 3]])[paths, nxt]
        t = (indices+.5)/L
        s = np.where(t < .5, 1, -1)
        sh = np.roll(s, -L//4)
        c = np.rint(L*triangle(t)).astype(int)
        u = np.rint(L*triangle(t-.25)).astype(int)
        v = np.rint(L*triangle(2*t)).astype(int)
        u2 = np.rint(L*triangle(2*t-.25)).astype(int)
        a = s*u2
        assert np.array_equal(L*s, 2*u+s*v)
        assert np.array_equal(v, L-2*np.abs(u))
        assert np.array_equal(a, 2*(np.roll(c, L//8)+np.roll(c, -L//8)-c))
        assert np.array_equal(u2, np.roll(v, L//8))
        assert np.array_equal(s+sh+s*sh, 4*(indices < L//4)-1)
        signals = [L*s, L*(s+sh+s*sh), a, v, u, c]
        hard, quarter, even, double, odd, single = [costs@w for w in signals]
        for l, h, b in ((3, 1, 3), (4, 2, 3), (2, 1, 5)):
            transfer = np.array([[l, h], [h, b]])
            assert np.min(np.linalg.eigvalsh(transfer)) > 0
            mass = np.prod(transfer[paths, nxt], axis=1)
            assert mass.sum() == np.trace(np.linalg.matrix_power(transfer, L))
            paths_checked += len(paths)
            for g in (sh*L, v, a, c, np.ones(L, dtype=int)*L):
                assert np.array_equal(g, g[::-1])
                folded = costs@(s*g)
                full = costs@g
                for r in range(0, 7*L*L+1, 2*L):
                    assert strict_tail(folded, mass, 2*r) <= 2*strict_tail(full, mass, r)
                    checks += 1
            for r in range(0, 7*L*L+1, L):
                p = strict_tail(odd, mass, r)
                assert p == strict_tail(single, mass, r)
                assert strict_tail(even, mass, 6*r) <= 3*p
                assert strict_tail(double, mass, 12*r) <= 6*p
                assert strict_tail(hard, mass, 26*r) <= 13*p
                assert strict_tail(quarter, mass, 4*r) <= 4*strict_tail(hard, mass, r)
                checks += 5
    print("Positive    ", paths_checked, "closed binary paths,", checks, "tail comparisons")


def dyadics():
    # The continuous knot identities below are evaluated by integer arithmetic.
    nknots = ninterp = nshift = ngram = 0
    for L in (32, 40, 48, 72, 80, 104, 136, 192, 248, 264, 504, 520, 1016):
        idx = np.arange(L, dtype=np.int64)
        t = (idx+.5)/L
        # An exactly stationary law from uniform translates of one layer profile.
        signal = np.rint(2*L+1.4*L*np.sin(.63*idx)+.49*L*np.cos(.17*idx)).astype(int)
        assert signal.min() > 0
        cyclic = signal[(idx[:, None]+idx[None, :]) % L]
        samples = []
        for q in (2, 4, 6, 8, 10, 14, 16, 24, 32):
            if q > L//16:
                continue
            nstep = 4*q
            d = 2*L*nstep
            phase = (2*idx+1)*nstep
            kernel = np.r_[1, np.full(2*q-1, 2), 1]
            coeff = np.convolve(kernel, kernel)
            coeff[0] += coeff[-1]
            coeff = coeff[:-1]
            assert len(coeff) == nstep and coeff.sum() == 16*q*q

            def weights(j):
                a = (phase-2*L*j) % d
                sgn = np.where(2*a < d, 1, -1)
                v1, v2 = [d-4*np.abs((a*k+d//2) % d-d//2) for k in (q, 2*q)]
                return sgn*(v1-v2), sgn*(d-v1), v1, v2

            z, f, v, vv = weights(0)
            columns = np.stack([weights(j)[0] for j in range(nstep)])
            assert np.array_equal(coeff@columns, 4*f)
            nknots += L
            assert np.array_equal(f+np.where(2*phase < d, v, -v),
                                  d*np.where(2*phase < d, 1, -1))
            for j in range(nstep):
                a, h = divmod(L*j, nstep)
                for g, g1 in zip((z, v, vv), (weights(j)[0], weights(j)[2], weights(j)[3])):
                    diff = nstep*g1-(nstep-h)*np.roll(g, a)-h*np.roll(g, a+1)
                    # Integrate against a law with E layer (=mean signal) <= 4L.
                    error = np.sum(np.abs(diff))*np.mean(signal)/(nstep*d)
                    le(error, 512*q*q)
                    if h == 0:
                        assert not np.any(diff)
                    ninterp += 1

            for k in (q, 2*q):
                if k > L//16:
                    continue
                w = triangle(k*t)
                y = cyclic@w
                r = max(1., float(np.median(np.abs(y))))
                clip = np.clip(y/r, -1, 1)
                dy = np.roll(y, -1)-y
                dg = np.roll(clip, -1)-clip
                rhs = np.mean(clip*(2*y-np.roll(y, 1)-np.roll(y, -1)))
                close("summation", np.mean(dy*dg), rhs)
                le(r*np.mean(dg*dg), rhs)
                le(rhs, 512*k*k)
                a = L//(2*k)
                le(r*np.mean((np.roll(clip, -a)+clip)**2), 4096*k*k)
                nshift += 1
        # Shift-orbit example, not a Wilson inequality. The layer profile is
        # a single pulse. Test approximate orthogonality with 8 | L only.
        for k in (1, 2, 8, 32):
            if k > L//16:
                continue
            base = np.clip(3*triangle(k*t), -1, 1)
            vec = base-base.mean()
            vec /= np.linalg.norm(vec)
            samples.append((k, vec))
        for (k1, a), (k2, b) in combinations(samples, 2):
            shift = L//(2*k1)
            assert k2 % (2*k1) == 0
            err = np.linalg.norm(np.roll(a, shift)+a)+np.linalg.norm(np.roll(b, shift)-b)
            le(2*abs(np.dot(a, b)), err)
            ngram += 1
        U = np.stack([x[1] for x in samples])
        assert np.min(np.linalg.eigvalsh(U@U.T)) > .7
        ngram += 1
    print("Shifts      ", nknots, "exact translated identities,", ninterp,
          "interpolations,", nshift, "summation checks,", ngram, "Gram checks")


def windows():
    # A separate finite comparison, built from exact conditional projections
    # averaging over adjacent even or odd pairs on a cycle. The two matrices
    # need not commute with one another.
    count = 0
    for L in (64, 72, 96, 120, 160):
        t = (np.arange(L)+.5)/L
        base = np.stack([triangle(t), triangle(t-.25)], axis=1)
        e, o = np.zeros((L, L)), np.zeros((L, L))
        for j in range(L):
            for a, h in ((e, 0), (o, 1)):
                idx = (j+1-2*((j-h) % 2)) % L
                a[j, j] = a[j, idx] = .5
        K = e@o@e
        A = 2*np.eye(L)-e-o
        B = np.eye(L)-K
        close("projection", e@e, e)
        close("projection", o@o, o)
        le(0., np.min(np.linalg.eigvalsh(4*A-B)))
        for r in (2, 5):
            H = np.clip(2*r*base, -1, 1)/sqrt(L)
            G = np.clip(2*base, -1, 1)/sqrt(L)
            close("Gram", H.T@G, np.diag(np.diag(H.T@G)))
            c = np.min(np.linalg.eigvalsh(G.T@G))
            le(c, np.min(np.linalg.eigvalsh(H.T@G)))
            for D in (A, B):
                roots, vec = np.linalg.eigh(D)
                cutoff = 16*np.max(np.linalg.eigvalsh(G.T@D@G))/c**2
                assert 0 < cutoff < .5
                low = (roots > 1.e-9) & (roots <= cutoff)
                Z = vec.T@H
                close("zero", Z[roots <= 1.e-9], 0.)
                gram = Z[low].T@Z[low]
                le((c/2)**2, np.min(np.linalg.eigvalsh(gram)))
                # Four orthogonal copies correspond to the four axes.
                assert np.linalg.matrix_rank(np.kron(np.eye(4), gram)) == 8
                count += 1
                if D is B:
                    for n in (1, 5, L*L//80):
                        w = np.linalg.matrix_power(K, n)
                        le((c/2)**2*exp(-2*n*cutoff), np.min(np.linalg.eigvalsh(H.T@w@H)))
                        count += 1
    print("Windows     ", count, "positive-window and end-time checks on finite cycles")


def local_boxes():
    tests = packed = thresholds = 0
    for p in (32, 48, 64, 80, 96, 128):
        for L in (12*p, 12*p+8, 15*p+24):
            t = (np.arange(L)+.5)/L
            centers = np.arange(p)/p
            hats = np.maximum(0., 1-p*np.abs((t[None, :]-centers[:, None]+.5) % 1-.5))
            close("partition", hats.sum(axis=0), 1.)
            u = triangle(t-.25)
            weights = triangle(centers-.25)
            close("hat tensor", weights@hats, u)
            close("dipole", weights@(hats-np.roll(hats, L//2, axis=1))/2, u)
            # The four-dimensional test uses a separable positive field and
            # contracts each axis independently. All hat sums are included.
            H = 2*L
            x = 2*np.arange(L)+1
            arg = p*x[None, :]-H*np.arange(p)[:, None]
            h = np.maximum(0, H-np.abs((arg+L*p) % (H*p)-L*p))
            wi = p-4*np.abs((np.arange(p)+p//4) % p-p//2)
            ui = H-4*np.abs((x+H//4) % H-H//2)
            assert np.all(h.sum(axis=0) == H)
            assert np.array_equal(wi@h, p*ui)
            close("integer hat", h/H, hats)
            # Form the large final products in unbounded Python integers.
            y = np.stack([1+((a+5)*x*x+x+13) % 37 for a in range(4)])
            q = y@h.T
            target = p*int(ui@y[0])*prod(H*int(row.sum()) for row in y[1:])
            exact = int(wi@(q[0]-np.roll(q[0], p//2)))*prod(int(row.sum()) for row in q[1:])
            assert exact == 2*target
            approx = []
            for i in range(p):
                j, rem = divmod(i*L, p)
                approx.append(((p-rem)*np.roll(hats[0], j)+rem*np.roll(hats[0], j+1))/p)
            # For a lattice-translation-invariant orbit with layer mean L
            # the next line bounds the interpolation error per coordinate.
            le(L*np.sum(np.abs(np.array(approx)-hats), axis=1), 12*p)
            # Check spatial and time packing on each axis including a
            # two-cell padding on both sides. Time distance is modulo 1/2.
            for mod, n in ((L, p//8), (L//2, p//16)):
                idx = np.arange(n)*8*L//p
                gaps = np.diff(np.r_[idx, mod])
                assert np.all(gaps >= 5*L/p) and np.all(gaps > 2*L/p+4)
            N = (p//8)**3*(p//16)
            assert N == p**4//(2*8**4)
            packed += N
            # One pulse at a uniform four-dimensional site. For cutoff one,
            # clipping does nothing and the two opposite supports are disjoint.
            assert np.max(hats[0]*np.roll(hats[0], L//2)) == 0.
            variance = 2*np.mean(hats[0]**2)**4
            le(.32, p**4*variance)
            assert np.mean(abs(u) > .5) == .5
            tests += 1
    for p, m, d in product((32, 48, 64), (5, 17, 103), range(0, 201, 2)):
        t = min(F(p*p), F(d*p*p, m))
        assert t*t == p**4*min(F(1), F(d*d, m*m))
        thresholds += 1
    print("Local       ", tests, "four-dimensional hat and packing tests,", packed,
          "packed positions,", thresholds, "threshold identities")


def controls():
    L = 8
    phases = np.arange(4*L**4, dtype=float).reshape(*((L,)*4), 4)
    links = np.exp(1j*np.sin(phases*.13))

    def plaquettes(u):
        for a, b in combinations(range(4), 2):
            v, w = u[..., a], u[..., b]
            yield v*np.roll(w, -1, axis=a)*np.conj(w*np.roll(v, -1, axis=b))

    for a in range(4):
        v = links.copy()
        angle = .12*(a+1)
        v[..., a] *= np.exp(1j*angle)
        for old, new in zip(plaquettes(links), plaquettes(v)):
            close("flat plaquette", new, old)
        close("winding", np.prod(v[..., a], axis=a),
              np.exp(1j*L*angle)*np.prod(links[..., a], axis=a))
    count = 0
    for nc in (1, 3):
        v1, v3 = [1/tanh(pi*j/32) for j in (1, 3)]
        assert 0 < (4*v1*v3/(v1+v3)**2)**nc < 1
        for x in (1, 4, 16, 64):
            for Y in (1, x):
                old = float("inf")
                for N in (16, 128, 1024, 8192):
                    a = x/N
                    E = 2*asinh(sin(pi/N))/a
                    gap = abs(Y*E-2*pi*Y/x)
                    assert gap < old
                    old = gap
                    le(abs(8*N**2*sin(pi/N)**2-8*pi**2), 300/N**2)
                    V = N**4
                    assert 3*nc*(V-1)/(2*V) < 1.5*nc
                    count += 1
                assert old < 1.e-6
    assert F(4, 3)**3 == F(64, 27)
    z = exp(-.5)
    close("CFT", (1+3*z)*(1+3*z**3)-(1+3*z*z)**2, 3*z*(1-z)**2)
    assert 3*z*(1-z)**2 > 0 and 2-40*F(1, 20) == 0
    ratios = [1/2**n for n in range(12)]
    assert all(a > b > 0 for a, b in zip(ratios, ratios[1:]))
    for n in (32, 128, 512):
        i = np.arange(n)
        close("UV", np.sin(pi*i/2)**2+np.cos(pi*i/2)**2, 1)
        assert 4*sin(pi/n)**2 < 1/np.log(n)
    print("Controls    ", count, "free-field scalings, 4 flat shifts, CFT, thermal and UV checks")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    metadata()
    rational_tests()
    bins()
    affine()
    critical()
    wilson()
    waves()
    dyadics()
    windows()
    local_boxes()
    controls()
    print("Numerical    largest scaled residual %.3g" % max(RESIDUALS.values()))
    if sys.argv[1:]:
        lean()
