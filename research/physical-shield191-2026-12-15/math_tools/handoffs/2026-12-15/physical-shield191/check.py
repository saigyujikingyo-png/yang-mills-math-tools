"""Independent deterministic finite checks for SH. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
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
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Window191\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window191\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 26
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def masked_tables():
    cases = 0
    for m, p, size in [(1, 1, 5), (2, 2, 2), (2, 3, 2), (3, 3, 2),
                       (2, 2, 3)]:
        d = m*p
        orders = tuple(product(range(size), repeat=d))
        n = len(orders)
        for diagonal in (False, True):
            # joint table of H,V after integrating all secret words
            # and exact row-by-row multiplicity, computed without a rank oracle
            words = tuple((i,)*d for i in range(size)) if diagonal else orders
            assert len(words) == (size if diagonal else n)
            count = 0
            fixture = set()
            for row in orders:
                observed = set()
                for key in words:
                    col = tuple((a+b) % size for a, b in zip(row, key))
                    assert tuple((c-a) % size for a, c in zip(row, col)) == key
                    observed.add(col)
                    count += 1
                    if diagonal:
                        fixture.add(tuple((a-row[0]) % size for a in row))
                assert len(observed) == len(words)
            assert count == n*len(words)
            # All conditional matrices are permutations.
            # If secret is common, unconditional rows are equal or orthogonal.
            assert F(n*n, count) == (len(fixture) if diagonal else 1)
            if diagonal:
                assert len(fixture) == size**(d-1)
            cases += count
    return cases


def rectangle_counts():
    cases = 0
    for m, p in [(1, 1), (1, 4), (4, 2), (3, 3), (4, 3), (5, 3), (4, 4)]:
        for bits in range(1 << (m*p)):
            groups = [[] for _ in range(p)]
            lost, billed, anchors, charged = 0, 0, 0, 0
            for i in range(m):
                for j in range(p):
                    if (bits >> (i*p+j)) & 1:
                        groups[j].append(i)
                        break
                    lost += 1
            for j, rows in enumerate(groups):
                if not rows:
                    continue
                assert all((bits >> (p*i+j)) & 1 for i in rows)
                charged += len(rows)*(p-j)
                billed += len(rows)*(p-j)-1
                anchors += 1
            assert lost + charged == m*p
            assert lost + billed == m*p-anchors >= m*p-p
            cases += 1
    return cases


def marginal(x, indices):
    return x.sum(axis=tuple(i for i in range(x.ndim) if i not in indices),
                 keepdims=True)


def relative(a, b, indices):
    x, y = marginal(a, indices), marginal(b, indices)
    return float((x*np.log(x/y)).sum())


def kl_cases():
    rng = np.random.default_rng(191018)
    cc = ss = 0
    for m, p in [(1, 1), (2, 2), (3, 2), (4, 3), (3, 4)]:
        dims = (2, 3)+(2,)*(m+p)
        all_axes = tuple(range(len(dims)))
        t, z = (0,), (0, 1)
        h = tuple(range(2, m+2))
        v = tuple(range(m+2, m+p+2))
        for _ in range(100):
            joint = rng.integers(1, 10000, size=dims).astype(float)
            joint /= joint.sum()
            r = marginal(joint, z)
            for j in h+v:
                r = r*marginal(joint, t+(j,))/marginal(joint, t)
            assert abs(r.sum()-1.) < 1e-12
            # Event tilted law can be strongly correlated despite nearly product P.
            w = np.exp(rng.uniform(-10, 1, size=dims))*joint
            w /= w.sum()
            kl = lambda axes: relative(w, r, axes)
            pay = kl(all_axes)+(p-1)*kl(z+h)+(m-1)*kl(z+v)+(m-1)*(p-1)*kl(z)
            left = 0.
            reward = np.ones_like(joint)
            for i in h:
                for j in v:
                    left += kl(z+(i,j))
                    f = marginal(w, z+(i,j))/marginal(w, t+(i,j))
                    ratio = f*marginal(r, t)/marginal(r, z)
                    reward *= (1+ratio)/2
                    assert abs((ratio*r).sum()-1.) < 1e-12
            assert (w*np.log(reward)).sum() <= left+1e-10
            assert left <= pay+1e-10
            for u in (0, .5, 1):
                base = marginal(joint, t+v)
                for i in h:
                    base = base*marginal(joint, t+(i,))/marginal(joint, t)
                prod = np.ones_like(base)
                groups = [(int(i*u)+i) % (p+1) for i in range(m)]
                for c in range(p):
                    group = tuple(h[i] for i in range(m) if groups[i] == c)
                    if not group:
                        continue
                    prod *= marginal(joint, t+group+v[c:])/marginal(joint, t+v[c:])
                    for j in group:
                        prod *= marginal(joint, t)/marginal(joint, t+(j,))
                assert abs((prod*base).sum()-1.) < 1e-11
                ss += 1
            cc += 1
    return cc, ss


def signed_test():
    rng = np.random.default_rng(191119)
    checks = 0
    for n, m in [(7, 11), (13, 13), (23, 19)]:
        for k in (1, 2, 3):
            for _ in range(60):
                a = rng.normal(size=(n, k))
                b = rng.normal(size=(k, m))
                shape = a@b
                p = np.abs(shape)**4
                p /= p.sum()
                p *= 0.25
                p[:min(n,m), :min(n,m)] += np.eye(min(n,m))*(.75/min(n,m))
                # Truncated SVD deliberately keeps negative entries.
                left, vals, right = np.linalg.svd(p, full_matrices=False)
                q = (left[:, :k]*vals[:k]) @ right[:k]
                e = np.abs(p-q).sum()
                ref = p.sum(axis=1)[:, None]*p.sum(axis=0)
                left, vals, right = np.linalg.svd(np.sqrt(p), full_matrices=False)
                amp = (left[:, :k]*vals[:k]) @ right[:k]
                err = np.linalg.norm(np.sqrt(p)-abs(amp))
                for threshold in (2, 4, 6, 10, 15, 20):
                    at = (p >= threshold*ref)
                    mass = p[at].sum()
                    assert np.max(at @ p.sum(axis=0)) <= 1/threshold+1e-12
                    assert np.max(at.T @ p.sum(axis=1)) <= 1/threshold+1e-12
                    assert mass <= k/threshold+e+1e-12
                    assert math.sqrt(mass) <= err+math.sqrt(k/threshold)+1e-12
                    checks += 1
    return checks


def finite_bridge():
    # Z2 variables on a 5x5 nearest-neighbor graph with a central spin.
    # Enumerate central 3x3 for fixed outer ring. 4 corner sets of cuts.
    rng = np.random.default_rng(191000)
    sites = list(product(range(5), repeat=2))
    pairs = [(a,b) for a in sites for b in sites
             if (b[0]-a[0], b[1]-a[1]) in ((0, 1), (1, 0))]
    interior = [a for a in sites if min(*a,4-a[0],4-a[1]) > 0]
    i = 0
    for _ in range(8):
        walls = {a: int(rng.integers(2)) for a in sites if a not in interior}
        weights = {e: rng.integers(1,5,size=(2,2)).tolist() for e in pairs}
        grouped = {}
        for values in product(range(2), repeat=len(interior)):
            config = dict(walls)
            config.update(zip(interior, values))
            wt = math.prod(weights[a,b][config[a]][config[b]] for a,b in pairs)
            for u, v in product((1, 2), repeat=2):
                border = tuple(c for c in interior if
                               abs(c[0]-2) == u or abs(c[1]-2) == v)
                key = (u,v,tuple(config[a] for a in border))
                grouped.setdefault(key,[0,0])[config[2,2]] += wt
        for (u,v,values), total in grouped.items():
            border = tuple(c for c in interior if abs(c[0]-2) == u or abs(c[1]-2) == v)
            inner = [a for a in interior if abs(a[0]-2)<u and abs(a[1]-2)<v]
            edges = [(a,b) for a,b in pairs if a in inner or b in inner]
            config = dict(walls)
            config.update(zip(border, values))
            ref = [0,0]
            for states in product(range(2), repeat=len(inner)):
                config.update(zip(inner, states))
                wt = math.prod(weights[a,b][config[a]][config[b]] for a,b in edges)
                ref[config[2,2]] += wt
            assert total[0]*ref[1] == ref[0]*total[1]
            i += 1
    return i


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    print('pad outcomes / masks / finite DLR:', masked_tables(),
          rectangle_counts(), finite_bridge())
    print('KL / group products / signed+amplitude:', *kl_cases(), signed_test())
    if '--lean' in sys.argv[1:]:
        lean()
