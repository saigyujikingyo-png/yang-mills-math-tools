"""EH finite checks. No production samples or writes to the Lean cache."""
from collections import Counter
from itertools import combinations, product
from fractions import Fraction as F
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    toolchain = (core / 'lean-toolchain').read_text().strip()
    assert toolchain == 'leanprover/lean4:v4.32.0'
    cache = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert cache
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache)))
    path = here / 'Audit.lean'
    src = path.read_text()
    assert not re.search(r'\b(sorry|admit|axiom)\b', src)
    proc = subprocess.run(['elan', 'run', toolchain, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    out = re.findall(r"'Holes212\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    out.extend((name, '') for name in re.findall(
        r"'Holes212\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert sorted(a for a, _ in out) == sorted(names) and len(set(names)) >= 30
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in out)
    print(len(out), 'Lean declarations checked')


def close(a, b, tol=5e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def marginal(p, variables):
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in variables),
                 keepdims=True)


def info(p, x, y, h):
    return (np.log(marginal(p, x+y+h)) + np.log(marginal(p, h))
            - np.log(marginal(p, x+h)) - np.log(marginal(p, y+h)))


def cap(rng):
    # A true lower arc (w,G,C), an interior box, and an exterior.
    w, g, j, k, h, r, c = [[i] for i in range(7)]
    y, d = j+k, w+h+j+k
    total = 0
    changes = []
    residual = []
    for _ in range(96):
        factor = lambda active: np.exp(rng.uniform(
            -2., 2., tuple(2 if i in active else 1 for i in range(7))))
        p = factor(w+g+c)*factor(d+g)*factor(d+r+c)
        p /= p.sum()
        u = info(p, g, r, d)
        v = info(p, g, r, w+h)
        close(info(p, g, r, d+c), 0.)
        close(u, info(p, g, c, d)-info(p, g, c, d+r))
        z = info(p, g, j, w+h+r)
        zc = info(p, g, y, w+h)
        zh = info(p, g, j, w+h)
        aj = info(p, g, j+h+r, w)
        oh = info(p, g, j+h, w)
        t = info(p, g, k, w+h+r+j)
        close(aj-oh, info(p, g, r, w+j+h))
        close(z-zh, aj-oh-v)
        close(info(p, g, y, w+h+r)-zc, u-v)
        close(z-zc, u-v-t)
        close(z-zh, u-v+info(p, g, k, w+h+j)-t)
        close(z-info(p, g, y+h, w), u-info(p, g, h+r, w)-t)
        for i in (u, v, t, z, zh, zc):
            close((p*np.exp(-i)).sum(), 1.)
        changes.append((p*(u-v)).sum())
        residual.append((p*u).sum())
        total += p.size
    assert min(changes) < 0. < max(changes)
    assert max(residual) > 0.01
    print('EH1-7', total, 'cap states, nonzero return cost', max(residual))


def reflected_cap(rng):
    # Fixed local remainder L. G,F,C,J,K,H,R each have two letters.
    # Sum the unobserved opposite arm once, with the SAME C.
    g, f, c, j, k, h, r = [[i] for i in range(7)]
    e, v = f+c, j+k+h
    moment = []
    total = 0
    for _ in range(128):
        a = np.exp(rng.uniform(-3., 3., (2, 1, 1, 2, 2, 2, 1)))
        b = np.exp(rng.uniform(-3., 3., (1, 2, 2, 2, 2, 2, 2)))
        m = marginal(a*b, g+e)
        scale = np.sqrt((m*m).sum())
        m /= scale
        a /= scale
        p = m*a*b
        close(p.sum(), 1.)
        close(marginal(p, g+e), m*m)
        rho, sigma = marginal(p, g), marginal(p, e)
        l = marginal(m*b, g+v)
        right = marginal(m*a, e+v)
        cv = marginal(p, v)
        d = info(p,g,e,v)-.5*info(p,g,e,[])
        close(d, np.log(cv*np.sqrt(rho*sigma)/(l*right)))
        av = marginal(a*np.sqrt(rho), v)
        bv = marginal(b*np.sqrt(sigma), v)
        bound = (av*bv).sum()
        close(bound, (m*np.sqrt(rho*sigma)).sum())
        assert bound <= 1.+1.e-10
        hcond = marginal(p*np.exp(d/2), v)/cv
        assert np.all(hcond*hcond*cv <= av*bv+1.e-10)
        assert (p*np.exp(d/2)).sum() <= math.sqrt(bound)+1.e-10
        z = info(p,g,j,f+h+r)
        m0 = info(p,g,v,[])
        m1 = info(p,g,j+k,h)
        price = info(p,g,f,[])
        close(z+.5*price-m0,
              d+.5*info(p,g,c,f)-info(p,g,c,f+h+r+j)-info(p,g,h+r,f)-info(p,g,k,f+c+h+r+j))
        for index, score in enumerate((m0,m1)):
            lcost = (.5+index)*math.log(2)
            expo = np.exp((z+.5*price-score-lcost)/(6+2*index))
            moment.append((p*expo).sum())
            assert moment[-1] <= 1.+1.e-10
        total += p.size
    print('EH7a-d', total, 'reflected cap states,', len(moment), 'exponential comparisons')


def refill(rng):
    # G,J and three coordinates on the auxiliary slice. Delete one publicly.
    # Mixture and old/new scores are evaluated from different posteriors.
    total = 0
    tested = 0
    for _ in range(48):
        p = np.exp(rng.uniform(-6., 6., (3, 2, 2, 2, 2)))
        p /= p.sum()
        g, j, b = [0], [1], [2, 3, 4]
        a = info(p, g, j+b, [])
        z = info(p, g, j, b)
        weights = rng.dirichlet(np.ones(3))
        q = np.zeros_like(p)
        data = []
        for l, mass in zip(b, weights):
            retained = sorted(set(b)-{l})
            qfill = rng.uniform(.01, 1., (1, 2, 2, 2, 2))
            qfill /= qfill.sum(axis=l, keepdims=True)
            mix = p.sum(axis=l, keepdims=True)*qfill
            q += mass*mix
            ao = info(p, g, j+retained, [])
            zo = info(p, g, j, retained)
            close(a-ao, info(p, g, [l], j+retained))
            close(z-zo, a-ao-info(p, g, [l], retained))
            data.append((mass, mix, ao, zo))
        aq = info(q, g, j+b, [])
        close(a-aq, np.log(p/q)-np.log(p.sum(axis=0)/q.sum(axis=0)))
        close(sum(t*(m*np.exp(aq-ao)).sum() for t, m, ao, _ in data), 1.)
        tv = np.abs(p-q).sum()/2
        # Product domination by uniform G times the true B law.
        fee = math.log(3)
        for v, threshold in product((.1, 1., 3., 8.), (-2., 0., .5, 1., 2.)):
            h = fee+6*v
            cost = 4*math.exp(-v)+(1+1/(1-math.exp(-v)))*tv
            survivor = sum(t*(p*(zo > threshold)).sum() for t, _, _, zo in data)
            assert (p*(z > threshold+h)).sum() <= survivor+cost+1.e-12
            assert sum(t*(p*(zo > z+fee+3*v)).sum()
                       for t, _, _, zo in data) <= 2*math.exp(-v)+1.e-12
            for k in (1, 2, 8):
                missed = sum(t*(p*(zo <= threshold)*(z > threshold+2*k*h)).sum()
                             for t, _, _, zo in data)
                assert missed <= 1/k+cost+2*math.exp(-v)+1.e-12
                tested += 1
        total += p.size*3
    print('EH8-12', total, 'masked states,', tested, 'same-sample comparisons')


def shift(p, a, step=1):
    ret = list(p)
    ret[a] += step
    return tuple(ret)


def face(p, a, b):
    return frozenset([(p, a), (p, b), (shift(p, a), b), (shift(p, b), a)])


def wall_edges(r):
    s = set()
    for p in product(range(r+1), repeat=3):
        for a in range(3):
            if p[a] < r:
                s.add((p+(0,), a))
    return s


def patches(r):
    s = wall_edges(r)
    inner = lambda p: all(0 < i < r for i in p[:3])
    deleted = {(p, a) for p, a in s if inner(p) or inner(shift(p, a))}
    assert len(deleted) == 3*r*(r-1)**2
    tree = {(p, a) for p, a in deleted if a == 0 and p[0] < r-1}
    assert len(tree) == (r-1)**3
    roots = {shift(p, a) for p, a in tree}
    assert roots == {p+(0,) for p in product(range(1, r), repeat=3)}
    repaired = deleted-tree
    assert len(repaired) == (2*r+1)*(r-1)**2
    usage = [Counter(), Counter()]
    rects = {}
    for e in sorted(repaired):
        p, a = e
        x, y, z, _ = p
        if a == 0:
            assert x == r-1
            rects[e] = [((u, v, z, 0), 0, 1) for u in range(r) for v in range(y)]
        else:
            rects[e] = [((u, y, z, 0), 0, a) for u in range(x)]
        cycle = set()
        for tile in rects[e]:
            cycle ^= face(*tile)
            usage[int(a == 0)][tile] += 1
        assert cycle & repaired == {e}
        assert cycle <= s
        assert face(p, a, 3) & repaired == {e}
    assert max(max(count.values()) for count in usage) <= r
    return repaired, rects


def mult(a, b):
    w, x, y, z = a
    t, u, v, s = b
    return np.array([w*t-x*u-y*v-z*s, w*u+x*t+y*s-z*v,
                     w*v-x*s+y*t+z*u, w*s+x*v-y*u+z*t])


def inv(a):
    return a*np.array([1, -1, -1, -1])


def rectangle(u, p, a, b, h=1, w=1):
    val = np.array([1., 0., 0., 0.])
    for axis, count in ((a, h), (b, w), (a, -h), (b, -w)):
        for _ in range(abs(count)):
            if count > 0:
                val = mult(val, u[p, axis])
                p = shift(p, axis)
            else:
                p = shift(p, axis, -1)
                val = mult(val, inv(u[p, axis]))
    return val


def box_fields(rng):
    count = areas = 0
    states = 0
    for r in range(2, 15):
        repaired, rects = patches(r)
        count += len(repaired)
        areas += sum(map(len, rects.values()))
        if r > 6:
            continue
        touched = {(p0, min(a, b), max(a, b))
                   for p, a in repaired for b in range(4) if b != a
                   for p0 in (p, shift(p, b, -1))}
        union = touched | {tile for tiles in rects.values() for tile in tiles}
        involved = sorted({e for f in union for e in face(*f)})
        for scale in (.01, .15, 3.):
            def sample():
                t = rng.standard_normal(4)*scale+np.array([1., 0., 0., 0.])
                return t/np.linalg.norm(t)

            old = {e: sample() for e in involved}
            price = {f: 1.-rectangle(old, *f)[0] for f in union}
            new = dict(old)
            loop_total = new_total = 0.
            for e, tiles in rects.items():
                p, a = e
                x, y, z, _ = p
                if a == 0:
                    # Path from left end of the top right x edge to its right end.
                    cursor, route = p, np.array([1., 0., 0., 0.])
                    for axis, delta in ((0, -x), (1, -y), (0, r), (1, y)):
                        for _ in range(abs(delta)):
                            if delta > 0:
                                route = mult(route, old[cursor, axis])
                                cursor = shift(cursor, axis)
                            else:
                                cursor = shift(cursor, axis, -1)
                                route = mult(route, inv(old[cursor, axis]))
                    assert cursor == shift(p, a)
                else:
                    route = old[(0, y, z, 0), a]
                    for i in range(x):
                        q = (i, y, z, 0)
                        route = mult(mult(inv(old[q, 0]), route), old[shift(q, a), 0])
                value = 1.-old[e]@route
                assert value <= len(tiles)*sum(price[f] for f in tiles)+1.e-10
                loop_total += value
                new[e] = mult(route, sample())
                new_total += 1.-new[e]@route
                states += 1
            assert loop_total <= 2*r**3*sum(price.values())
            f_new = sum(1.-rectangle(new, *f)[0] for f in touched)
            assert f_new <= 5*sum(price[f] for f in touched)+60*(loop_total+new_total)
    print('EH13-15', count, 'repaired addresses,', areas,
          'tile visits,', states, 'noncommuting SU(2) paths')


def exact_box(rng):
    # r=2 has one internal point and five non-tree unknowns.
    repaired, rects = patches(2)
    touching = sorted({tuple(sorted(face(p0, a, b)))
                       for p, a in repaired for b in range(4) if b != a
                       for p0 in (p, shift(p, b, -1))})
    edges = sorted({e for f in touching for e in f} |
                   {e for tiles in rects.values() for tile in tiles for e in face(*tile)})
    total = 0
    for _ in range(16):
        old = {e: int(rng.choice((-1, 1))) for e in edges}
        routes = {}
        for e, tiles in rects.items():
            loop = set()
            for tile in tiles:
                loop ^= face(*tile)
            routes[e] = math.prod(old[d] for d in loop if d != e)
        for a in (F(1, 2), F(1, 16), F(3, 5)):
            z, pairs = F(0), []
            for config in product((-1, 1), repeat=5):
                u = old | dict(zip(sorted(repaired), config))
                f = sum(math.prod(u[e] for e in tile) == -1 for tile in touching)
                b = sum(u[e] != routes[e] for e in repaired)
                z += a**f
                pairs.append((f, b))
            assert z <= (1+a)**5
            assert sum(a**b/(1+a)**5 for _, b in pairs) == 1
            ratios = [(a**b/(1+a)**5)/(a**f/z) for f, b in pairs]
            assert sum(a**f/z*r for (f, _), r in zip(pairs, ratios)) == 1
            assert all(r*a**f <= 1 for (f, _), r in zip(pairs, ratios))
            total += len(pairs)
    print('EH14', total, 'exact small-box conditional weights')


def mixture(rng):
    count = 0
    for n in range(2, 11):
        states = np.array(list(product((0, 1), repeat=n))).T
        for _ in range(6):
            # Conditional p,q for a whole block represented by two outcomes.
            p = rng.uniform(.002, .8, n)
            q = rng.uniform(.2, .95, n)
            a = np.where(states, p[:, None], 1.-p[:, None])
            b = np.where(states, q[:, None], 1.-q[:, None])
            ratios = b/a
            law = a.prod(axis=0)
            close(ratios@law, np.ones(n))
            li = ratios.mean(axis=0)
            tv = .5*(law@np.abs(li-1))
            for m in (.05, .5, 1., 2., 7., 19., 100., 500.):
                clipped = np.minimum(ratios, m)
                diff = clipped-(clipped@law)[:, None]
                cov = (diff*law)@diff.T
                close(cov, np.diag(np.diag(cov)))
                assert np.trace(cov) <= n*m+1.e-9
                err = np.mean((ratios*(ratios > m))@law)
                assert tv <= .5*math.sqrt(m/n)+err+1.e-11
                count += 1
    print('EH16-18', count, 'truncation and TV comparisons')


def support(p, a):
    normals = [i for i in range(4) if i != a]
    center = {face(t, a, b) for b in normals for t in (p, shift(p, b, -1))}
    exterior = []
    for (b, c), (i, j) in product(combinations(normals, 2), product((0, -1), repeat=2)):
        base = shift(shift(p, b, i), c, j)
        cube = {face(t, u, v) for u, v, w in ((a,b,c), (b,c,a), (c,a,b))
                for t in (base, shift(base, w))}
        assert len(cube) == 6
        exterior.extend(f for f in cube if (p, a) not in f)
    assert len(exterior) == len(set(exterior)) == 48
    assert len(center) == 6 and center.isdisjoint(exterior)
    return center, set(exterior)


def collinear():
    used = 0
    for a in range(4):
        for n in (1, 2, 3, 7, 16, 48):
            ctr, around = Counter(), Counter()
            roots = {(shift((0, 0, 0, 0), a, i), a) for i in range(n)}
            for p, axis in roots:
                center, exterior = support(p, axis)
                ctr.update(center)
                around.update(exterior)
                assert all(len(f & roots) == 1 for f in center)
                assert all(not (f & roots) for f in exterior)
            assert max(ctr.values()) == 1
            assert set(ctr).isdisjoint(around)
            assert max(around.values()) <= 2
            used += sum(ctr.values())+sum(around.values())
    assert F(9, 8) == F(9, 10)*(1+F(1, 4))
    # Exact hypergeometric overlap and support collisions.
    hyper = 0
    for n in range(1, 22):
        for m in range(n+1):
            for v in (F(1), F(7, 5), F(5, 2), F(19)):
                exact = sum(F(math.comb(m, j)*math.comb(n-m, m-j), math.comb(n, m))*v**j
                            for j in range(m+1))
                assert 1 <= exact <= (1+(v-1)*F(m, n))**m
                hyper += 1
    colors = 0
    for n in range(2, 15):
        for k in range(1, n+1):
            for m in range(n+1):
                law = [F(math.comb(k, i)*math.comb(n-k, m-i), math.comb(n, m))
                       for i in range(min(m, k)+1)]
                assert sum(law) == 1
                assert sum(F(i*i, k)*p for i, p in enumerate(law)) <= F(m,n)+F(m*m*k,n*n)
                colors += 1
    print('EH19-21', used, 'face visits,', hyper, 'overlap moments,', colors, 'color moments')


def allocation():
    # The exact Markov/union cost in the selection of a single mask.
    checks = 0
    for l, a, eps in product(range(1, 17), (3, 7, 31), (F(0), F(1, 2**41))):
        rhs = F(2, a)+6*l*2**l*eps
        value = sum(2**j*(F(2, a*2**(n+2*j))+3*eps)
                    for n in range(1, l+1) for j in range(1, l+1))
        assert value <= rhs < 1
        checks += 1
    # Exhaust all nonuniform fixed-count masks on adjacent/interlaced sites.
    # Every connected component with >=3 vertices has a two-edge path.
    count = 0
    for n, m, k in ((5, 6, 1), (6, 7, 2), (7, 8, 3)):
        cells = list(range(n+m))
        adjacent = {i: {j for j in cells if 0 < abs(i-j) <= 2} for i in cells}
        for mode in (0, 1):
            perm = cells if not mode else cells[::2]+cells[1::2]
            sets = [perm[:n], perm[n:]]
            rates = {i: F(k, len(block)) for block in sets for i in block}
            expected = bad = masks = 0
            for left, right in product(*(combinations(block, k) for block in sets)):
                mask = set(left+right)
                bad += any(len(adjacent[i] & mask) >= 2 for i in mask)
                expected += sum(bool(adjacent[i] & mask) for i in mask)
                masks += 1
            d = max(map(len, adjacent.values()))
            second = sum(r*r for r in rates.values())
            assert F(expected, masks) <= d*second
            assert F(bad, masks) <= d*d*max(rates.values())*second
            count += masks
    print('EH12a,21a', checks, 'finite address budgets,', count, 'nonuniform masks')


def model(rng):
    # Raw periodic transfer. The integrated time kernel must be identically one.
    total = 0
    for q, d in ((2, 1), (2, 2), (3, 1)):
        width = 4*d
        v = np.array(list(product(range(q), repeat=width)), dtype=np.int16)
        active = [i for i in range(width) if i not in (d, 3*d-1)]
        roots = [0, 2*d]
        eta = .18
        f = lambda e: eta+(1-eta)*q*(e % q == 0)
        raw = []
        for delta in v:
            w = f(v[:, roots]).prod(axis=1)
            w *= f((np.roll(v, -1, axis=1)-v-delta)[:, active]).prod(axis=1)
            close(w.mean(), 1.)
            raw.append(w)
            total += len(v)
        raw = np.asarray(raw)
        # x reflection about both roots acts with inversion on horizontal links.
        address = {tuple(t): i for i, t in enumerate(v)}
        mirror_v = np.array([address[tuple(t[(-np.arange(width)) % width])] for t in v])
        mirror_u = np.array([address[tuple((-t[::-1]) % q)] for t in v])
        close(raw, raw[mirror_u[:, None], mirror_v[None, :]])
        neg = [address[tuple((-t) % q)] for t in v]
        close(raw, raw[neg, :][:, neg])
    # Fiber counts of the periodic time difference, including even groups.
    fibers = 0
    for q, length in ((2, 6), (3, 4), (4, 4), (5, 4)):
        t = np.array(list(product(range(q), repeat=length)))
        cnt = Counter(map(tuple, (np.roll(t, -1, axis=1)-t) % q))
        assert set(cnt.values()) == {q} and len(cnt) == q**(length-1)
        assert all(sum(i) % q == 0 for i in cnt)
        fibers += len(cnt)
    # Independent check of the open kernel by enumerating all interior fields.
    pairs = rows = 0
    for q, a, s in ((2, 2, 2), (3, 2, 2), (2, 3, 2), (2, 2, 3)):
        eta = .23
        p = (1-eta)**(a*s)
        h = (1-eta)**(a*(s+1))
        hidden = np.array(list(product(range(q), repeat=(a-1)*s+a*(s-1))),
                          dtype=np.int16)
        sides = np.array(list(product(range(q), repeat=a)), dtype=np.int16)
        root_law = (eta+(1-eta)*q*(sides == 0)).prod(axis=1)/(q**a)
        for rep in range(6):
            u0, u1 = rng.integers(0, q, size=(2,s))
            m = np.empty((len(sides), len(sides)))
            u = np.empty((len(hidden), a+1, s), dtype=np.int16)
            v = np.empty((len(hidden), a, s+1), dtype=np.int16)
            u[:, 0], u[:, -1] = u0, u1
            u[:, 1:-1] = hidden[:, :(a-1)*s].reshape(-1, a-1, s)
            v[:, :, 1:-1] = hidden[:, (a-1)*s:].reshape(-1, a, s-1)
            for i, j in product(range(len(sides)), repeat=2):
                v[:, :, 0], v[:, :, -1] = sides[i], sides[j]
                e = (np.diff(v, axis=2)-np.diff(u, axis=1)) % q
                value = (eta+(1-eta)*q*(e == 0)).prod(axis=(1,2)).mean()
                match = (sum(sides[j])-sum(sides[i])-sum(u1-u0)) % q == 0
                close(value, 1.-p+p*q*match)
                m[i, j] = value
                pairs += 1
            # Integrating the root and masking one specified upper edge.
            l = root_law@m
            signal = sum(u1-u0) % q
            close(l, 1.-h+h*q*(sides.sum(axis=1) % q == signal))
            close(l.mean(), 1.)
            erased = np.mean([1.-h+h*q*(sides.sum(axis=1) % q == (signal+r) % q)
                              for r in range(q)], axis=0)
            close(erased, 1.)
            good = sides.sum(axis=1) % q == signal
            close(l[good].sum()/len(l), h+(1.-h)/q)
            for diff in range(q):
                left = np.where(sides.sum(axis=1) % q == diff)[0]
                right = np.where(sides.sum(axis=1) % q == (diff+signal) % q)[0]
                mm = m[np.ix_(left, right)]
                close(mm*mm[0,0], mm[:,0,None]*mm[None,0,:])
                rows += mm.size
    print('EH22-26', total, 'periodic transfer weights,', fibers,
          'difference fibers,', pairs, 'open kernels,', rows, 'swap products')


def physical():
    for m in (2, 4, 8, 16, 32, 64):
        a = np.arange(-10*m, 10*m+1)
        w = np.exp(-(a/m)**2)
        assert w.sum()**2/(w@w) >= m
    for side in (16, 32, 64, 128, 256, 512, 1024):
        # x=Y first, x/Y then grows at fixed transverse Y.
        value = 2*side*math.asinh(math.sin(math.pi/side))
        assert abs(value-2*math.pi) < 25/side**2
        long = 2*side*math.asinh(math.sin(math.pi/(side*side)))
        assert 0 < long < 2*math.pi/side
        assert 4*math.sin(math.pi/side)**2 < 1/math.log(side) < 2
        assert 0 < 1/(2*side) < 1/side
    for t in (.25, .5, 1., 2., 4.):
        p = np.exp(-t*np.arange(4))
        p /= p.sum()
        x = 1/(p@p)
        assert 1 < x < 4 and x*(p@((x*p-1)**2)) > 0
    print('Controls: 6 rotors, 7 paired Maxwell, bare and critical scales, 5 distinct thermal tables')


def main():
    rng = np.random.default_rng(2122026)
    cap(rng)
    reflected_cap(np.random.default_rng(2026212))
    refill(rng)
    box_fields(rng)
    exact_box(rng)
    mixture(rng)
    collinear()
    allocation()
    model(rng)
    physical()
    if '--lean' in sys.argv:
        lean()


if __name__ == '__main__':
    main()
