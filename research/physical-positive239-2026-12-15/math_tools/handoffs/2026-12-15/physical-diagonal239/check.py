"""Offline EDI checks. All sample spaces are synthetic. No production chain."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import prod, log
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

rng = np.random.default_rng(239_0423)
errors = defaultdict(float)
counts = defaultdict(int)


def check(label, x, y=0, upper=False):
    d = np.asarray(x) - y
    residual = np.maximum(d, 0) if upper else np.abs(d)
    err = float(np.max(residual))
    assert np.isfinite(err) and err < 4.e-10, (label, err)
    errors[label] = max(errors[label], err)
    counts[label] += int(residual.size)


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert libs, 'Mathlib cache required for --lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    source = here / 'Audit.lean'
    p = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                        '-DwarningAsError=true', str(source)], env=env, text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(p.stdout, end='')
    p.check_returncode()
    result = re.findall(r"'Diagonal239\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    result += [(n, '') for n in re.findall(
        r"'Diagonal239\.(\w+)' does not depend on any axioms", p.stdout)]
    names = re.findall(r'^theorem (\w+)', source.read_text(), re.MULTILINE)
    assert len(result) == len(names) == 42
    assert sorted(n for n, _ in result) == sorted(names)
    assert all(not a or set(a.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, a in result)


def geometry():
    # Twice the coordinates for edge midpoints. x,t stand for points on
    # a local lift. An edge at a cut in a y,z direction belongs to W.
    faces = 0
    for n in (4, 8, 12, 16, 24, 40):
        def side(x, t):
            a, b = min(x % (2*n), -x % (2*n)), min(t % (2*n), -t % (2*n))
            return int(a < b)-int(a > b)
        for x, t in product(range(n), repeat=2):
            lo, hi = (x-t) % n, (x+t+1) % n
            assert lo % 2 != hi % 2
            # Nearest slant cuts at zero. Each half-square is internal.
            e, f = side(2*x+1, 2*t), side(2*x+2, 2*t+1)
            g, h = side(2*x, 2*t+1), side(2*x+1, 2*t+2)
            assert 0 not in (e, f, g, h)
            if lo == 0:
                assert e == f == -g == -h
            elif hi == 0:
                assert e == g == -f == -h
            else:
                assert e == f == g == h
            for i, j in ((1, 0), (0, 1)):
                z = side(2*x+i, 2*t+j)
                assert side(2*x, 2*t) in (0, z)
                assert side(2*x+2*i, 2*t+2*j) in (0, z)
            faces += 1
        for j in range(n):
            assert side(0, 2*j+1) == side(2*j+1, n) == 1
            assert side(2*j+1, 0) == side(n, 2*j+1) == -1

    def multiply(a, b):
        return np.r_[a[0]*b[0]-a[1:]@b[1:],
                     a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]
    for _ in range(160):
        q = rng.normal(size=(6, 4))
        q /= np.linalg.norm(q, axis=1)[:, None]
        a, b = multiply(*q[:2]), multiply(*q[2:4])
        c, d = [multiply(multiply(q[4], p), q[5]) for p in (a, b)]
        beta = rng.uniform(.1, 12)
        check('Wilson halves', [beta*(a+b)@(a+b)/2-2*beta, beta*(c@d-1)],
              beta*(a@b-1))
    print('split xt faces, mixed-edge cuts', faces)


def binary_states(n):
    return ((np.arange(1 << n)[:, None] >> np.arange(n)) & 1)


def number(arr):
    return arr @ (1 << np.arange(arr.shape[-1]))


def spin_square():
    # All 2^16 configurations, with factor 2 for an equal neighbouring pair.
    n, m = 4, 2
    spins = binary_states(n*n).reshape(-1, n, n)
    hits = sum((spins == np.roll(spins, 1, axis=axis)).sum(axis=(1, 2))
               for axis in (1, 2))
    weight = np.left_shift(1, hits)
    total = int(weight.sum())
    x, t = number(spins[:, 0, :]), number(spins[:, :, 0])
    xm = number(spins[:, m, :])
    cuts = [(i, j) for i, j in product(range(n), repeat=2)
            if (i-j) % n == 0 or (i+j) % n == 0]
    assert len(cuts) == 6
    w = number(np.array([spins[:, i, j] for i, j in cuts]).T)
    data = np.zeros((64, 16, 16), dtype=np.int64)
    data_cross = np.zeros_like(data)
    np.add.at(data, (w, x, t), weight)
    np.add.at(data_cross, (w, x, xm), weight)
    for table in (data, data_cross):
        a = table.sum(axis=2).astype(object)
        b = table.sum(axis=1).astype(object)
        assert np.array_equal(table.astype(object) * a.sum(axis=1)[:, None, None],
                              a[:, :, None]*b[:, None, :])
    states = binary_states(6)
    r = number(states[:, [cuts.index((j, i)) for i, j in cuts]])
    s = number(states[:, [cuts.index((-j % n, -i % n)) for i, j in cuts]])
    assert np.array_equal(r[s], s[r]) and np.array_equal(s[s], np.arange(64))
    g = data.sum(axis=2)
    assert np.array_equal(g[r], data.sum(axis=1))
    mu = g.sum(axis=1)/total
    pi = g.sum(axis=0)/total
    G = (g / g.sum(axis=1)[:, None]) * np.sqrt(mu[:, None]/pi[None, :])
    Odd = (G-G[r]-G[s]+G[r[s]])/4
    check('crossed Gram', G.T@G[r], data.sum(axis=0)/total/np.sqrt(np.outer(pi, pi)))
    labels = binary_states(n)
    intra = (labels == np.roll(labels, 1, axis=1)).sum(axis=1)
    across = (labels[:, None, :] == labels[None, :, :]).sum(axis=2)
    S = np.exp2(.5*np.add.outer(intra, intra)+across)
    check('ordinary closure', np.trace(np.linalg.matrix_power(S, n))/total, 1)
    A = data_cross.sum(axis=0)/total/np.sqrt(np.outer(pi, pi))
    check('ordinary pair', A, (S@S)**2/total/np.sqrt(np.outer(pi, pi)))
    vals, vecs = np.linalg.eigh(S)
    vals, vecs = vals[::-1], vecs[:, ::-1]
    reversal = number(labels[:, -np.arange(n) % n])
    P = (np.eye(16)+np.eye(16)[reversal])/2-np.sqrt(np.outer(pi, pi))
    check('projection', P@P, P)
    score = labels.sum(axis=1)
    tests = []
    for flag in range(1, 31):
        h = ((flag >> score) & 1).astype(float)
        p, q = pi@h, h@data.sum(axis=0)@h/total
        d = abs(h[x]-h[xm])@weight/total
        f = h*np.sqrt(pi)
        v = p-np.linalg.norm(G@f)**2
        check('parity energy', p-q, v+2*np.linalg.norm(Odd@f)**2)
        check('variance lost', 2*v, d, True)
        posterior = (g@h)/g.sum(axis=1)
        check('binary conditional loss', abs(h[x]-posterior[w])@weight/total, 2*v)
        tests.append((f-p*np.sqrt(pi), p, q, d))
    for l in range(1, 17):
        half = (vecs[:, :l]*(vals[:l]**m))@vecs[:, :l].T
        C = half**2/total/np.sqrt(np.outer(pi, pi))
        check('ordinary order', -np.linalg.eigvalsh(A-C), 0, True)
        tail = np.sum(vals[l:]**n)/total
        a = vals**m
        next_root = a[l] if l < len(a) else 0.
        bessel = 2*next_root*a.sum()/total
        check('Bessel rate', bessel, 2*a.sum()**2/((l+1)*total), True)
        for f, p, q, d in tests:
            check('Bessel tail', f@(A-C)@f, bessel, True)
        e, u = np.linalg.eigh(P@C@P)
        for eta in (.03, .1, .35, .65, .9):
            W = u[:, e >= 1-eta]
            assert W.shape[1] <= l*(l+1)//2
            Q = W@W.T
            b = np.linalg.norm(Odd@Q, 2)**2
            for f, p, q, d in tests:
                err = (d/2+min(2*np.sqrt(tail), bessel))/eta
                check('heat leakage', np.linalg.norm(f-Q@f)**2, err, True)
                check('thermal angle', p-q,
                      d/2+2*(np.sqrt(b*p*(1-p))+np.sqrt(err))**2, True)
    print('spin fields', len(spins), 'two diamond independence entries', 2*data.size)

    # Keep all even v cuts and one u cut. Each of the four real rectangles
    # has two unreported odd sites. Reverse the last pair at the seam.
    def site(u, v):
        return ((u+v)//2 % n, (v-u)//2 % n)
    report = [site(0, v) for v in range(0, 2*n, 2)]
    report += [site(2, v) for v in range(0, 2*n, 2)]
    assert len(set(report)) == 8
    code = number(np.array([spins[:, i, j] for i, j in report]).T)
    marginal = np.zeros(256, dtype=np.int64)
    np.add.at(marginal, code, weight)

    def K(a, c):
        w = 1
        for i in range(2):
            z = sum(a[i:i+2])+sum(c[i:i+2])
            w *= (1 << z)+(1 << (4-z))
        return w
    wrong = 0
    for cod, row in enumerate(binary_states(8)):
        d = dict(zip(report, list(map(int, row))))
        a = [[d[site(u, v)] for u in (0, 2, 4)] for v in (0, 2, 4)]
        b = [[d[site(u, v+n)] for u in (4, 2, 0)] for v in (0, 2, 4)]
        assert a[2] == b[0][::-1] and b[2] == a[0][::-1]
        z = prod(K(a[i], a[i+1])*K(b[i], b[i+1]) for i in range(2))
        assert z == int(marginal[cod])
        wrong += z != K(a[0], a[1])**2*K(b[0], b[1])**2
        row[[5, 7]] = row[[7, 5]]
        swapped = prod(K(a[i], b[i+1])*K(b[i], a[i+1]) for i in range(2))
        assert swapped == int(marginal[number(row)])
    assert wrong > 0
    print('slant seam, opposite cut', len(marginal), 'erased seam errors', wrong)


def order_ratios():
    # Each transverse column has two ordered states, with a nontrivial
    # reversal of their internal coordinate at the last edge.
    orders = blocks = inversions = 0
    for m in range(2, 9):
        for _ in range(13):
            n = 6
            k = rng.integers(1, 20, (m, n, n)).tolist()
            x = [list(map(int, rng.choice(n, 2, replace=False))) for _ in range(m)]
            def weights(bits, swap_seam=True):
                z = [r if not b else r[::-1] for r, b in zip(x, bits)]
                z.append([n-1-v for v in z[0][::-1]] if swap_seam else z[0])
                direct, cross = [], []
                for i, v in enumerate(k):
                    (a,b), (c,d) = z[i:i+2]
                    direct.append(v[a][c]*v[b][d])
                    cross.append(v[a][d]*v[b][c])
                return prod(direct), [F(r,s) for r,s in zip(cross, direct)]
            all_bits = list(product((0,1), repeat=m))
            law = {b: weights(b) for b in all_bits}
            mass = sum(w for w, _ in law.values())
            for b in all_bits:
                orders += 1
                w, ratios = law[b]
                assert law[tuple(1-q for q in b)][0] == w
                inversions += w != weights(b, False)[0]
                for i, j in combinations(range(m), 2):
                    c = tuple(int(bool(y) ^ (i < l <= j)) for l,y in enumerate(b))
                    assert F(law[c][0], w) == ratios[i]*ratios[j]
                    blocks += 1
                even = (prod(1+r for r in ratios)+prod(1-r for r in ratios))/2
                assert 1/even == F(2*w, mass)
                top = sorted(ratios, reverse=True)
                if top[0]*top[1] <= F(1, 9):
                    assert 1-1/even <= F(2**(m-1)-1, 9)
    assert inversions > 0
    print('signed orientations', orders, 'block swaps', blocks, 'seam errors', inversions)


def mass_and_sectors():
    # The parity toy has a visible external switch and two signs with
    # independent fair orientations. It saturates the angular threshold.
    sharp = ledger = 0
    for n in range(2, 50):
        for j in range(1, n+1):
            p = F(j, 2*n)
            d2 = F(j,4*n)
            angle = d2/(p*(1-p))
            assert angle == 1/(2*(1-p))
            assert p-2*d2 == 0
            sharp += 1
    for n in range(2, 8):
        for _ in range(125):
            entries = rng.integers(0, 40, size=(n,n))
            q = entries+entries.T
            cap = q.copy()
            # Place only surplus from the zero row into the active classes.
            for d in range(n):
                choices = rng.multinomial(q[0,d], np.ones(n)/n)
                cap[1:,d] += choices[1:]
            total = int(q.sum())
            p = F(int(q[1:].sum()), total)
            meet = F(int(q[1:,1:].sum()), total)
            upper = F(int(np.minimum(cap, cap.T)[1:,1:].sum()), total)
            lower = p-F(int(cap[1:,0].sum()), total)
            assert lower <= meet <= upper
            assert 2*p*p-p <= max(0, 2*p-1) <= meet
            assert np.all(cap[1:].sum(axis=0) <= q.sum(axis=0))
            if p < 1:
                assert (p-meet)/(2*p*(1-p)) <= 1
            ledger += 1
    print('sharp parity tests', sharp, 'sector budgets', ledger)


def smoothed_switch():
    # Absolute errors under the true law. Only U is evaluated after a swap.
    count = raw = 0
    for i, j, d in product(range(-20, 21), range(-20, 21), (-1, 0, 1)):
        x, y = F(i, 20), F(j, 20)
        e = abs(d-x)+abs(d-y)
        assert d*d <= max(0, x*y)+e and max(0, -x*y) <= e
        count += 1
    for _ in range(250):
        w = list(map(int, rng.integers(1, 50, size=10)))
        d = list(map(int, rng.integers(0, 2, size=10)))
        failure = [F(int(j), 25) for j in rng.integers(0, 26, size=10)]
        paid = sum(a*b*c for a,b,c in zip(w,d,failure))
        active = sum(a*b for a,b in zip(w,d))
        for j in range(1, 25):
            t = F(j, 25)
            ok = sum(a for a,c in zip(w,failure) if c <= t)
            assert ok >= active-paid/t
            raw += 1
    print('signed positive part', count, 'raw conditional failures', raw)


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    geometry()
    spin_square()
    order_ratios()
    mass_and_sectors()
    smoothed_switch()
    for name, num in counts.items():
        print(name, num, 'max residual %.3g' % errors[name])
    if '--lean' in sys.argv[1:]:
        lean()

