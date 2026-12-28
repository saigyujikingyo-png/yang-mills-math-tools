"""Offline checks of the CRS finite estimates. No production sampling."""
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
    results = re.findall(r"'Creases249\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Creases249\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 29
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)




def check_close(a, b):
    assert abs(a-b) <= 2.e-10 * (1+abs(a)+abs(b)), (a, b)


def finite_grids():
    """Use both direct conditional distributions and the one-circle log derivatives."""
    rng = np.random.default_rng(249364)
    answers = [0, 0, 0]
    for d, sizes in [(2, [4, 6, 8, 10]), (3, [4, 6, 8]), (4, [4, 6])]:
        for n in sizes:
            indices = np.array(list(product(range(d), repeat=n-1)), dtype=int).T
            radix = [d**np.arange((n-1)//2), d**np.arange(n//2)]
            key0, key1 = (radix[0] @ indices[1::2], radix[1] @ indices[::2])
            k1 = int(key1.max())+1
            for itr in range(6):
                a = rng.integers(1, 14, size=(d, d))
                t = a @ a.T + np.eye(d)*rng.integers(1, 30)
                t /= np.linalg.eigvalsh(t)[-1]
                powers = [np.linalg.matrix_power(t, j) for j in range(2*n+1)]
                z = np.trace(powers[2*n])
                pi = np.diag(powers[2*n])/z
                assert np.ptp(pi) > 0.000001
                b = [None]
                for j in range(1, 2*n+1):
                    pair = powers[j]*powers[2*n-j]/z
                    y = np.sum(pair*np.log(powers[j]/np.sqrt(np.outer(pi, pi))))
                    assert np.log(z)-2e-12 <= y <= np.log(np.trace(powers[j]))+2e-12
                    b.append(y)
                check_close(b[-1], np.log(z))
                assert np.max(np.diff(b[1:])) < 1e-12
                assert np.min(np.diff(b[1:], n=2)) >= -1e-12
                cost = (n-2)*b[1]-(n-1)*b[2]+b[n]
                check_close(cost, sum((n-1-j)*(b[j]-2*b[j+1]+b[j+2])
                                      for j in range(1, n-1)))
                assert -2e-12 <= cost <= (n-2)*np.log(np.trace(t)/z)+2e-12
                direct = 0.
                for x0, xn in product(range(d), repeat=2):
                    p = t[x0, indices[0]]*t[indices[-1], xn]
                    for x, y in zip(indices, indices[1:]):
                        p *= t[x, y]
                    check_close(p.sum(), powers[n][x0, xn])
                    p = np.bincount(key0*k1+key1, weights=p/p.sum()).reshape(-1, k1)
                    r = np.outer(p.sum(axis=1), p.sum(axis=0))
                    sing = np.linalg.svd(p/np.sqrt(r), compute_uv=False)
                    check_close(sing[0], 1.)
                    conditional_info = np.sum(p*np.log(p/r))
                    direct += powers[n][x0, xn]**2/z * conditional_info
                    answers[1] += 1
                check_close(direct, cost)
                for i in range(1, 2*n-1):
                    for j in range(1, 2*n-i):
                        for k in range(1, 2*n-i-j+1):
                            mixed = b[i]-b[i+j]-b[i+k]+b[i+j+k]
                            assert mixed >= -2.e-12
                            answers[2] += 1
                answers[0] += 1
    print('grids, bridges, mixed second differences', *answers)


def finite_votes():
    """All 3-valued oriented edge assignments on five vertices."""
    n = 5
    upper = np.triu_indices(n, 1)
    nt = 0
    for edges in product((-1, 0, 1), repeat=len(upper[0])):
        mat = np.zeros((n, n), dtype=int)
        mat[upper] = edges
        mat -= mat.T.copy()
        score = np.sum(mat > 0, axis=1)
        arcs = []
        for i, j in zip(*upper):
            if mat[i, j] == 0:
                continue
            if mat[i, j] < 0:
                i, j = j, i
            if all(mat[i, k] == mat[j, k] for k in range(n) if k not in (i, j)):
                assert score[i] == score[j]+1
                arcs.append((i, j))
        assert len(arcs) == len(set(a for a, _ in arcs)) <= n-1
        nt += 1
    print('oriented vote tables', nt)


def finite_filters():
    """Positive transfer perturbation with repeated adjacent windows."""
    rng = np.random.default_rng(73623)
    m = 0
    for d in range(2, 8):
        for _ in range(19):
            v = rng.integers(1, 101, size=(d, d))
            t = v @ v.T + np.eye(d)
            vals, vecs = np.linalg.eigh(t)
            t /= vals[-1]
            gamma = vals[-2]/vals[-1]
            lead = abs(vecs[:, -1])
            base = rng.uniform(-1, 1, size=(d, d))
            f = (base+base.T)*.5
            f -= lead @ (f*t) @ lead
            for tilt in np.arange(-4, 5)*(1-gamma)/32:
                w = np.exp(tilt*f)*t
                assert np.linalg.norm(w-t, ord=2) <= 4*abs(tilt)+1.e-13
                assert abs(lead @ (w-t) @ lead) <= 4*tilt**2+1.e-13
                bound = 1+(4+32/(1-gamma))*tilt**2
                assert np.linalg.norm(w, ord=2) <= bound+1.e-13
                assert lead @ np.linalg.matrix_power(w, 12) @ lead <= bound**12+1.e-11
                m += 1
    print('centered transfer bounds', m)


def signed_rank():
    """Direct diagonal compression of near-common finite labels."""
    rng = np.random.default_rng(9951)
    tries = 0
    for n in range(2, 31):
        for step in range(8):
            p = rng.integers(1, 20, size=(n, n)).astype(float)
            p[np.diag_indices(n)] *= 4**step
            p /= p.sum()
            a = p.sum(axis=1)
            b = p.sum(axis=0)
            f = 1-np.trace(p)
            collision = .5*(a@a+b@b)
            left, vals, right = np.linalg.svd(p/np.sqrt(np.outer(a, b)))
            for d in (0.0001, .01, .05, .2, .5, .9):
                nc = int((vals > 1-d).sum())
                g = .5*(a @ np.sum(left[:, :nc]**2, axis=1)
                        + b @ np.sum(right[:nc, :]**2, axis=0))
                assert 1-f <= 1-d+d*g+1.e-12
                assert g*g <= collision*nc+1.e-12
                assert 1/nc <= collision+2*f/d+1.e-12
                tries += 1
    print('conditional rank inequalities', tries)


def deletion():
    """Conditioning on a parity label realizes the full difference in CRS27."""
    def entropy(p):
        return -sum(x*math.log(x) for x in p if x)
    n = 0
    for q in range(2, 12):
        size = 2**q
        s = [x.bit_count() % 2 for x in range(size)]
        def block_entropy(bits, signed):
            hist = {}
            for k in range(size):
                code = (k & bits, s[k] if signed else 0)
                hist[code] = hist.get(code, 0) + 1/size
            return entropy(hist.values())
        def dtc(signed):
            allmask = size-1
            return sum(block_entropy(allmask ^ (1 << j), signed) for j in range(q)) \
                - (q-1)*block_entropy(allmask, signed)-block_entropy(0, signed)
        check_close(dtc(False), 0)
        check_close(dtc(True), (q-1)*math.log(2))
        n += size
    print('parity configurations', n)


if __name__ == '__main__':
    finite_grids()
    finite_votes()
    finite_filters()
    signed_rank()
    deletion()
    if sys.argv[1:] == ['--lean']:
        lean()
    else:
        assert not sys.argv[1:]
