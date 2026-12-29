"""Offline checks of the CNL finite estimates. No production sampling."""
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
    results = re.findall(r"'Canal274\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Canal274\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 43
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def mat_heat(lam, vec, t):
    return (vec * np.exp(-lam*t)) @ vec.T


def run_tables():
    rng = np.random.default_rng(274119)
    nc = nr = 0
    for n in range(3, 13):
        for i in range(8):
            g = rng.uniform(.01, .8, (n,n))
            h = g + g.T
            H = np.diag(h.sum(axis=1)) - h
            cap = H + np.diag(rng.uniform(0.0, .5, n))
            take = rng.choice(n, rng.integers(1,n), replace=False)
            proj = np.eye(n)[:,take]
            ah, vh = np.linalg.eigh(H)
            ac, vc = np.linalg.eigh(cap)
            av, vv = np.linalg.eigh(proj.T@cap@proj)
            vv = proj@vv
            chi = np.sqrt(np.diag(mat_heat(ah, vh, 3)))
            root = np.linalg.solve(cap+np.eye(n), chi)
            est = vv @ ((vv.T @ chi)/(1+av))
            d = (root-est) @ ((cap+np.eye(n)) @ (root-est))
            assert abs(d - chi@(root-est))<1e-12 and d>0
            nr += 1
            for k in range(1,16):
                t = 1+2**(k/3)
                s = 1/(t*t)
                ht = mat_heat(ah,vh,s)
                back = mat_heat(ah,vh,4-s)
                killed = mat_heat(av,vv,s)
                free = mat_heat(ac,vc,s)
                assert np.min(free-killed) >= -1e-12
                assert np.max(back-chi[:,None]*chi[None,:]) < 1e-12
                defect = (proj@proj.T)@(ht-killed)
                assert defect.min() >= -1e-12
                a = np.trace(defect@back)
                b = chi@defect@chi
                c = np.sum((vv.T@chi)**2 * (-np.expm1(-s*av)))
                c += np.sqrt(s)*np.linalg.norm(chi)*np.sqrt(max(0, chi@H@chi))
                assert -1e-12 < a <= b+1e-12 and b <= c+1e-10
                assert c <= np.sum((vv.T@chi)[av>t]**2) + (
                    chi@chi+np.linalg.norm(chi)*np.sqrt(max(0,chi@H@chi)))/t+1e-11
                # CCV2 complement inside the larger restricted space.
                uk = (vc.T@vv)**2
                diff = ac[:,None]-av[None,:]
                lhs = np.trace(mat_heat(av,vv,4-s)@(free-killed))
                rhs = np.sum((uk*np.exp(-4*av)[None,:])*(np.expm1(-s*diff)+s*diff))
                assert abs(lhs-rhs)<5e-12
                nc += 1
    assert (nr, nc) == (80,1200)
    print('projected resolvents', nr, 'one-vector and energy cancellation', nc)


if __name__ == '__main__':
    if set(sys.argv[1:]) - {'--lean'}:
        raise SystemExit('usage: check.py [--lean]')
    run_tables()
    for file in ('wall_check.py', 'charge_check.py'):
        subprocess.run([sys.executable, '-IB', str(Path(__file__).with_name(file))], check=True)
    if '--lean' in sys.argv:
        lean()
