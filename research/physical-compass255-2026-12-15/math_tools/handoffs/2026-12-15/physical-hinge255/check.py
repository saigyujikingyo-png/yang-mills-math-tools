"""Deterministic finite tests for HNG. No files created, no production input."""
import argparse
from fractions import Fraction as Q
from itertools import product
import os
from pathlib import Path
import random
import re
import subprocess

for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
            'VECLIB_MAXIMUM_THREADS', 'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np


def audit():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('A prebuilt Mathlib is needed for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Hinge255\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Hinge255\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 51
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    return len(results)



def windows():
    rng = random.Random(482551)
    count = 0
    for _ in range(300):
        p = [rng.randrange(1, 16) for _ in range(8)]
        p = [Q(x, sum(p)) for x in p]
        q = [rng.randrange(1, 16) for _ in range(8)]
        q = [Q(x, sum(q)) for x in q]
        tv = sum(abs(x-y) for x, y in zip(p, q))/2
        price_i, price_j = ([Q(rng.randrange(6), 5) for _ in p] for _ in range(2))
        public = [rng.randrange(2) for _ in p]
        pred_i = [rng.randrange(2) for _ in p]
        err_i = sum(x*z*(1-y) for x, z, y in zip(p, price_i, pred_i))
        err_j = sum(x*z*y for x, z, y in zip(q, price_j, pred_i))
        high_i = sum(x*(1-z)*e for x, z, e in zip(p, price_i, public))
        high_j = sum(x*(1-z)*e for x, z, e in zip(q, price_j, public))
        mass = sum(x*e for x, e in zip(p, public))
        assert mass <= tv + err_i + err_j + high_i + high_j
        # Conditional independent copies on reflection. The opposite side
        # is a fresh copy given the same latent state, not independently averaged.
        assert sum(x*z*z for x, z in zip(p, price_i)) >= sum(
            x*z for x, z in zip(p, price_i))**2
        for h in (1, 2, 4, 20):
            psmall = sum(x for x, y in zip(p, q) if x > h*y)
            qsmall = sum(y for x, y in zip(p, q) if y > h*x)
            alt = sum(y*e for y, e in zip(q, public))
            assert mass <= h*alt + psmall
            assert alt <= h*mass + qsmall
            count += 1
    return count


def common_slots():
    count = 0
    for n in range(1, 7):
        for slots in product(range(8), repeat=n):
            # Bits denote the shared event, and low price at i and at j.
            due = sum((s & 1)*(1-int(not s & 2)-int(not s & 4)) for s in slots)
            hits = [i for i, s in enumerate(slots) if s & 6 == 6]
            pairs = len(hits)*(len(hits)-1)//2
            assert due <= len(hits) <= 1+pairs
            count += 1
    return count


def geometry():
    # Work in half-steps. Edges carry their lower integer endpoint.
    count = 0
    for k in range(2, 32):
        period = 8*k
        for half in range(1, k):
            d = set(range(k-half, k+half))
            def reflect_t(edges, axis):
                return {(2*axis-1-e) % period for e in edges}
            a = reflect_t(d, 2*k)
            b = reflect_t(d, 0)
            c = reflect_t(a, 0)
            assert max(d) < 2*k <= min(a)
            assert max(a) < 4*k <= min(c)
            assert max(c) < 6*k <= min(b)
            assert len(set.union(d, a, b, c)) == 8*half
            # After cutting two time intervals on *one* half-strip, each
            # private endpoint must be assigned to a different component.
            for first, second in ((d, b), (a, c), (d, c), (a, b)):
                front = set(range(min(first)+1)) | set(range(max(second)+1, period))
                back = set(range(max(first)+1, min(second)+1))
                assert not (front & back) and 0 in front and 4*k in back
                assert min(first) in front and max(first)+1 in back
                assert min(second) in back and max(second)+1 in front
                count += 1
    return count


def spectra():
    rng = np.random.default_rng(482552)
    count = 0
    for n, m in product((2, 3, 5), (2, 4, 6)):
        for _ in range(15):
            f, g = (rng.normal(size=(size, size)) for size in (n, m))
            u = np.linalg.svd(f, compute_uv=False)**2
            v = np.linalg.svd(g, compute_uv=False)**2
            x = rng.normal(size=(n*m+1, n*m))
            y = rng.normal(size=(n*m-1, n*m))
            x /= np.linalg.norm(x, 2)
            y /= np.linalg.norm(y, 2)
            s = np.linalg.svd(x @ np.kron(f.T, g) @ y.T, compute_uv=False)**2
            paired = np.sort(np.outer(u, v).ravel())[::-1]
            assert np.all(s <= paired[:len(s)] + 1e-10)
            for b in range(1, max(n, m)+1):
                d = max(u[b:].sum()/u.sum(), v[b:].sum()/v.sum())
                assert s[b*b:].sum() <= (2*d-d*d)*u.sum()*v.sum() + 1e-10
                count += 1
    return count


def moments():
    count = 0
    for n in range(1, 6):
        for a in product((1, 2, 7), repeat=n):
            z = sorted((Q(t, sum(a)) for t in a), reverse=True)
            for p in (1, 2, 3, 10, 20):
                val = sum(u*(1-u)**p for u in z)
                for b in range(1, n+2):
                    tail = sum(z[b:])
                    assert tail-Q(p, b+1) <= val <= tail+Q(b, p+1)
                    count += 1
    return count


def signed_rows():
    # Pick two normalized rows with maximum area in their common span.
    rng = random.Random(482553)
    count = 0
    for _ in range(420):
        f = [[rng.randrange(-3, 4) for _ in range(2)] for _ in range(6)]
        f[0] = [0, 0]
        g = [[rng.randrange(-3, 4) for _ in range(2)] for _ in range(5)]
        a = [[sum(t*u for t, u in zip(x, y)) for y in g] for x in f]
        norm = [sum(map(abs, row)) for row in a]
        coords = [[Q(t, d or 1) for t in x] for x, d in zip(f, norm)]
        def area(pair):
            i, j = pair
            return abs(coords[i][0]*coords[j][1]-coords[i][1]*coords[j][0])
        i, j = max(product(range(len(a)), repeat=2), key=area)
        if not area((i, j)):
            continue
        v = [Q(abs(t), norm[i]) + Q(abs(u), norm[j]) for t, u in zip(a[i], a[j])]
        assert sum(v) == 2
        assert all(abs(x) <= d*y for row, d in zip(a, norm) for x, y in zip(row, v))
        count += 1
    # Entrywise absolute value can raise the rank.
    h = [[1, 0, 1], [0, 1, 1], [1, -1, 0]]
    def det3(a):
        return sum(a[0][i]*(a[1][(i+1)%3]*a[2][(i+2)%3] -
                            a[2][(i+1)%3]*a[1][(i+2)%3]) for i in range(3))
    assert det3(h) == 0 and det3([list(map(abs, row)) for row in h]) != 0
    return count


def four_cuts():
    # Fixed public fiber. A_+ and A_- each have four endpoint bits and
    # respectively three and four private values. All masses are integers.
    rng = np.random.default_rng(482554)
    count = 0
    nonzero = 0
    for _ in range(128):
        aa = rng.integers(1, 5, size=(3, 16), dtype=np.int64)
        bb = rng.integers(1, 5, size=(4, 16), dtype=np.int64)
        for col in range(16):
            aa[col % 3, col] += 20
            bb[col % 4, col] += 20
        ks, ds = [], []
        for _ in range(4):
            K = rng.integers(1, 4, size=(2, 2)) + 6*np.eye(2, dtype=np.int64)
            D = rng.integers(-4, 5, size=(2, 1)) @ rng.integers(-4, 5, size=(1, 2))
            ks.append(K)
            ds.append(D)
        def tensor(mats):
            a = np.ones((1, 1), dtype=np.int64)
            for b in mats:
                a = np.kron(a, b)
            return a
        K, D = tensor(ks), tensor(ds)
        P = aa @ K @ bb.T
        den = int(P.sum())
        row, col = P.sum(axis=1), P.sum(axis=0)
        gates = (np.ones((16, 16), dtype=np.int64),
                 (np.arange(16)[:, None] % 2 == np.arange(16)[None, :] % 2).astype(np.int64))
        for n, gate in enumerate(gates, 1):
            B = gate*D
            # Certify rank <= n exactly by splitting the rows by residue.
            # On each group every row must be parallel to a nonzero pivot.
            for group in range(n):
                block = B[group::n]
                i, j = np.unravel_index(np.abs(block).argmax(), block.shape)
                assert abs(int(block[i, j])) <= 16**4
                assert np.all(block*block[i, j] == block[:, [j]]*block[[i], :])
            paid = int((aa @ np.abs(B) @ bb.T).sum())
            for eta in (Q(1, 5), Q(1, 2), Q(1)):
                low = tensor([(np.abs(d)*eta.denominator >= k*eta.numerator).astype(np.int64)
                              for d, k in zip(ds, ks)])
                cut = aa @ (low*gate*K) @ bb.T
                for m in (Q(1), Q(11, 10), Q(2)):
                    mass = sum(int(cut[i, j]) for i, j in product(range(3), range(4))
                               if int(P[i, j])*den > m*int(row[i])*int(col[j]))
                    assert eta**4*m*mass**2 <= n*paid*den
                    nonzero += mass > 0
                    count += 1
    assert nonzero > 80
    return count, nonzero



def thermal():
    # T(t) is uniform refresh with a holding eigenvalue lam**t.
    # All entries below are rational, including the endpoint product.
    rng = random.Random(482555)
    count = rejected = 0
    for n, lam, k in product((2, 3, 4), (Q(1, 3), Q(5, 6), Q(99, 100)), range(2, 7)):
        def kernel(t):
            return np.array([[Q(1-lam**t, n)+lam**t*(i == j) for j in range(n)]
                             for i in range(n)], dtype=object)
        z4 = np.trace(kernel(4*k))
        zh = np.trace(kernel(1))
        H = zh/z4
        for v in range(1, 2*k-1):
            m = kernel(v)
            lam_uv = kernel(4*k-v)/kernel(1)[0, 0]
            p = m*kernel(4*k-v)/z4
            nu = m/n
            assert p.sum() == 1 and nu.sum() == 1
            assert np.all(p == H*lam_uv*nu)
            assert all(abs(t-Q(1, n)) <= lam**(v-1)*kernel(1)[0, 0]
                       for t in m.ravel())
            r = np.array([[Q(rng.randrange(15), 5) for _ in range(n)]
                          for _ in range(n)], dtype=object)
            rx = r[::-1, ::-1]
            e2 = (p*r**2).sum()
            u = r*rx
            assert (p*u).sum() <= e2
            for gamma in (Q(1, 100), Q(1, 10), Q(1, 3)):
                # Round the exact matrix to a mesh with <= gamma/8 error.
                mesh = gamma/8
                lam_net = np.array([[t - t % mesh for t in row] for row in lam_uv],
                                   dtype=object)
                # Uniform cell error <= 3*gamma/8, with both rounding signs.
                diag = kernel(1)[0, 0]
                scaled = m/diag
                rounded = np.array([[t - t % mesh + (j % 4)*mesh
                                     for j, t in enumerate(row)] for row in scaled],
                                   dtype=object)
                lower = np.maximum(Q(0), rounded-3*mesh)*diag
                assert np.all(lower >= 0) and np.all(lower <= m)
                assert np.all(m-lower <= gamma*diag)
                for moment in (1, 2, 5):
                    assert (p*(1-lower/m)**moment).sum() <= gamma*H
                # Retain two side records outside the unread interval.
                residual = Q(0)
                outside = kernel(4*k-v-2)
                for left, right in product((0, 1), repeat=2):
                    pre = kernel(1)*(np.arange(n) % 2 == left)[None, :]
                    post = kernel(1)*(np.arange(n) % 2 == right)[:, None]
                    exact = pre @ m @ post
                    approx = pre @ lower @ post
                    assert np.all(approx <= exact) and np.all(approx >= 0)
                    residual += ((exact-approx)*outside).sum()/z4
                assert residual == (p*(1-lower/m)).sum() <= gamma*H
                gate = (lam_net >= gamma).astype(int)
                assert np.all((lam_uv >= 2*gamma) <= gate)
                assert np.all(gate <= (lam_uv >= gamma/2))
                rejected += np.any(gate == 0)
                assert (p*(1-gate)).sum() <= 2*gamma*H
                z = (nu*u*gate).sum()
                assert z <= 2*e2/(H*gamma)
                B = m*gate*u
                gap = kernel(2*k-v)
                exact = np.trace(B @ gap @ B.T @ gap)/z4
                assert exact <= zh**2*z**2/z4 <= 4*z4*e2**2/gamma**2
                if v < k:
                    matrices = [m*r, m*rx.T, m*rx, m*r.T]
                    M = np.eye(n, dtype=object)
                    for mat in matrices:
                        M = M @ mat @ kernel(k-v)
                    assert np.trace(M)/z4 <= zh**4/z4*(nu*r).sum()**4
                count += 1
    assert rejected
    return count, int(rejected)


def twisted_scan():
    # Rational heat kernels on a stationary sector.
    # Integrate the endpoint of the last link at the shifted first state.
    cases = mass_checks = 0
    for n, length, beta in product((2, 3, 4), (4, 6), (Q(1, 3), Q(4, 5))):
        def heat(k):
            return np.array([[Q(1-beta**k, n)+beta**k*(i == j) for j in range(n)]
                             for i in range(n)], dtype=object)
        a = heat(1)
        p = heat(length//2)
        # Test the physical kernel on probability measure, k = n*p.
        thresholds = [Q(1, 10), Q(3, 10), Q(1), Q(2)]
        for shift in range(n):
            q = np.roll(p, shift, axis=0)
            z = sum((p*q).ravel())
            assert z == 1 + (n*int(shift == 0)-1)*beta**length
            assert z > 0
            for d in thresholds:
                bad = Q(int(np.count_nonzero(n*p < d)), n*n)
                assert z >= d*d*(1-2*bad)
                cases += 1
            if n == 4 and length == 6:
                continue
            cycle = Q(0)
            scan = Q(0)
            excess = Q(0)
            t = Q(1, 3)
            for word in product(range(n), repeat=length):
                weight = Q(1)
                count = 0
                pairs = zip(word, word[1:]+((word[0]+shift) % n,))
                for i, j in pairs:
                    weight *= a[i, j]
                    count += int(i == j)
                fraction = Q(count, length)
                cycle += weight
                scan += weight*fraction
                excess += weight*(fraction > t)
                mass_checks += 1
            # The event is invariant under simultaneous shifts of both ends.
            comp = heat(length-1)
            resp = sum(a[i, i]*comp[i, (i+shift) % n] for i in range(n))
            assert cycle == z
            assert scan == resp
            assert t*excess <= scan
            assert scan <= (n*max(comp.ravel()))*a[0, 0]
    return cases, mass_checks


def toy():
    rng = random.Random(482556)
    count = 0
    for n in (3, 5, 7, 12, 16):
        tau = Q(1, n*n)
        for r in (1, 2, 3):
            norm = raw = off = match = 0
            full = np.zeros((n, n), dtype=object)
            for w in range(n):
                f = [[rng.randrange(-5, 6) for _ in range(r)] for _ in range(n)]
                g = [[rng.randrange(-5, 6) for _ in range(r)] for _ in range(n)]
                for a, b in product(range(n), repeat=2):
                    diag = ((a+w) % n == b)
                    k = tau + (1-tau)*n*diag
                    full[a, b] += k/n
                    signed = sum(x*y for x, y in zip(f[a], g[b]))
                    mass = Q(signed, n**3)
                    norm += signed*mass/k
                    if diag:
                        match += mass
                    else:
                        off += mass
                    raw += mass
                    count += 1
            assert np.all(full == 1)
            assert off**2 <= tau*norm
            assert match**2 <= Q(r, n)*norm
            assert raw == match+off
    return count


def endpoint_exchange():
    # One-sided test with exact moments. Marginals and the open kernel
    # may each depend on the fixed side-wall record.
    rng = random.Random(482557)
    count = 0
    for n, m, p in product((2, 3, 5), (2, 4, 6), (1, 2)):
        for _ in range(12):
            k = np.array([[Q(rng.randrange(1, 23), 7) for _ in range(m)]
                          for _ in range(n)], dtype=object)
            law = np.array([[Q(rng.randrange(1, 19)) for _ in range(m)]
                            for _ in range(n)], dtype=object)
            law = law/law.sum()
            u = np.array([Q(i+1, n) for i in range(n)], dtype=object)
            v = np.array([Q(m-j, m) for j in range(m)], dtype=object)
            alt = k*np.outer(u, v)
            for ref in range(m):
                rel = (k[:, ref, None]/k)**p
                rel2 = (alt[:, ref, None]/alt)**p
                ratio = rel*law.sum(0)/(rel*law).sum(0)
                assert np.all((ratio*law).sum(0) == law.sum(0))
                assert np.all(ratio == rel2*law.sum(0)/(rel2*law).sum(0))
                for i, j in product(range(n), range(m)):
                    cross = sum(law[a, j]*(k[i, j]*k[a, ref]/(k[i, ref]*k[a, j]))**p
                                for a in range(n))/law[:, j].sum()
                    assert ratio[i, j]*cross == 1
                    count += 1
    return count


def projective():
    rng = random.Random(482559)
    count = 0
    for n, m in product((2, 3, 5), (2, 4, 6)):
        k = [[Q(rng.randrange(1, 30), 13) for _ in range(m)] for _ in range(n)]
        for i, ref in product(range(n), repeat=2):
            r = [k[i][j]/k[ref][j] for j in range(m)]
            span = max(r)/min(r)
            for mask in range(1, 2**m):
                ys = [j for j in range(m) if mask >> j & 1]
                low = min(r[j] for j in ys)
                for j in ys:
                    relative = low*k[ref][j]/k[i][j]
                    cross = max(k[i][j]*k[ref][y]/(k[i][y]*k[ref][j]) for y in ys)
                    assert 0 < relative <= 1 and relative*cross == 1
                    assert 1 <= cross <= span
                    count += 1
    return count


def scaled_law():
    rng = np.random.default_rng(482558)
    count = 0
    for n, m, p in product((2, 3, 5), (2, 4, 6), (1, 2)):
        for _ in range(15):
            k = rng.uniform(0.4, 2.0, size=(n, m))
            law = rng.uniform(0.4, 2.0, size=(n, m))
            law /= law.sum()
            def scale(kern):
                a, b = law.sum(1), law.sum(0)
                f = law/kern**p
                for i in range(500):
                    f *= (a/f.sum(1))[:, None]
                    f *= (b/f.sum(0))[None, :]
                    if max(abs(f.sum(1)-a)) < 1e-14:
                        break
                assert max(abs(f.sum(0)-b)) < 2e-14
                assert max(abs(f.sum(1)-a)) < 2e-14
                return f
            f = scale(k)
            factors = np.outer(rng.uniform(0.7, 2.0, n), rng.uniform(0.9, 3.0, m))
            assert np.max(abs(scale(k*factors)-f)) < 1e-12
            j = np.log(law/f)
            sym = ((law-f)*j).sum()
            assert abs(sym - p*((law-f)*np.log(k)).sum()) < 1e-12
            for z in (0.1, 0.5, 1.0):
                event = j > z
                assert f[event].sum() <= np.exp(-z)*law[event].sum()+1e-14
                assert 0.5*abs(law-f).sum()+1e-14 >= (1-np.exp(-z))*law[event].sum()
            count += 1
    return count


def synchronous():
    for n in range(2, 258):
        off = n*(n-1)
        z = n+Q(off, n**2)
        assert n/z == Q(n*n, n*n+n-1)
        assert (n+Q(off, n))/z == Q(n*(2*n-1), n*n+n-1) < 2
        assert (n+off)/z == Q(n**3, n*n+n-1) >= Q(n, 2)
    return 256


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    for test in (windows, common_slots, geometry, spectra, moments, signed_rows, four_cuts,
                 thermal, endpoint_exchange, projective, scaled_law, twisted_scan, toy, synchronous):
        print('HNG', test.__name__, test(), flush=True)
    if args.lean:
        print('HNG lean', audit())

