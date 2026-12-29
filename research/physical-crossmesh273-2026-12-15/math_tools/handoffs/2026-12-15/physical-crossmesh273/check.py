"""Offline checks of the XMS finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product, combinations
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
    results = re.findall(r"'Crossmesh273\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Crossmesh273\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 43
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def finite_intersections():
    """XMS5-11. Finite meshes only. The width at each site is nested."""
    gen = np.random.default_rng(273)
    n = strict = 0
    for m, q, b in product((2, 4, 7, 12), (1, 3, 7), (1, 2, 5)):
        for i in range(40):
            # z by y by sample. A terminal threshold q indicates a failed test.
            cutoff = gen.integers(q+1, size=(m, b, 24))
            looser = np.maximum(0, cutoff - gen.integers(q+1, size=cutoff.shape))
            narrow = np.arange(q)[:, None, None, None]
            tight = narrow >= cutoff
            loose = narrow >= looser
            assert np.all(~tight | loose)
            # A common width per finite group has the same union
            # as choosing one width for each of the finitely many z.
            chosen = np.any(np.all(tight, axis=2), axis=0)
            assert np.array_equal(np.all(chosen, axis=0),
                                  np.any(np.all(tight, axis=(1, 2)), axis=0))
            line = np.all(loose, axis=2)
            B = np.any(np.all(line, axis=1), axis=0)
            for d in range(q):
                sub = np.all(line[d], axis=0)
                bad = np.sum(~line[d], axis=0)
                assert np.all(sub <= B)
                assert np.sum((B & ~sub)*bad) <= np.sum(line[-1] & ~line[d])
                strict += int(np.any(B & ~sub))
            n += 1
    assert strict
    print("XMS5-11 nested arrays", n, "strict comparisons", strict)


def heat_tail():
    gen = np.random.default_rng(27301)
    n = 0
    # Ground-normalized positive traces, arbitrary rotated restricted eigenspaces.
    for size in (3, 5, 11, 21):
        for k in range(1, size+1):
            for _ in range(5):
                mu = np.r_[0., np.exp(gen.uniform(-3, 8, size-1))]
                Z = np.linalg.qr(gen.standard_normal((size, k)))[0]
                lam, R = np.linalg.eigh(Z.T @ (mu[:, None]*Z))
                assert lam.min() > -2e-11
                lam = np.maximum(lam, 0)
                U = Z @ R
                M = U @ U.T
                K = np.exp(-4*mu).sum()
                wt = np.exp(-4*mu) @ (U**2) / K
                C = np.dot(mu, np.exp(-2*mu))/K
                assert np.all(wt >= 0) and wt.sum() <= 1+1e-12
                for delta in np.exp2(-np.arange(0, 15., 2)):
                    S = (U * np.exp(-delta*lam)) @ U.T
                    true = np.trace(M @ np.diag(np.exp(-4*mu))
                                    - S @ np.diag(np.exp(-(4-delta)*mu)))/K
                    diff = np.dot(wt, -np.expm1(-delta*lam))
                    assert -1e-12 <= diff-true <= C*delta+1e-12
                    assert true >= -np.expm1(-1)*wt[lam > 1/delta].sum()-C*delta-1e-12
                    assert true <= delta**.5+wt[lam > delta**-.5].sum()+1e-12
                    n += 1
    # Exact wrong-weight trap. A=diag(0,2q), W=span(1,1).
    # The energy under the restricted form is q. The weight of its sole
    # state in the true overlap is 1/2, not exp(-4q)/K.
    for q in (4, 8, 16, 32, 64, 128):
        K = 1+math.exp(-8*q)
        assert abs((.5+.5*math.exp(-8*q))/K-.5) < 1e-15
        assert math.exp(-4*q)/K < 1.2e-7
    print("XMS14-16 heat cutoff tables", n, "wrong-weight traps", 6)


if __name__ == "__main__":
    finite_intersections()
    heat_tail()
    for script in ("axes_check.py", "thin_check.py", "lowest_check.py"):
        subprocess.run([sys.executable, "-IB", str(Path(__file__).with_name(script))], check=True)
    if "--lean" in sys.argv:
        lean()
