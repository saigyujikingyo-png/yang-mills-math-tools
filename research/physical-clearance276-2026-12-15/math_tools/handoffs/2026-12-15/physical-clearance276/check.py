"""Offline checks of the CLR finite estimates. No production sampling."""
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
    results = re.findall(r"'Clearance276\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Clearance276\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 33
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def grids():
    # Work in integer units with delta divisible by 16. Tests use an actual
    # failing arc, not just a point in a nonempty complement on its row.
    counts = [0, 0, 0]
    for d in range(16, 257, 16):
        for p in range(-3*d, 3*d+1):
            for ext in [-1, 0, 1]:
                c = ((p+d//4)//(d//2))*(d//2)
                assert 4*abs(p-c) <= d
                assert 8*(abs(p-c)+abs(ext)*d//16) < 3*d
                counts[0] += 1
                for t in [-2*d, -d//2, 1, d//4, 3*d]:
                    # For slope sign = +1, c = x+t. For -1, c=x-t.
                    for sign in (1, -1):
                        x = p-sign*t
                        col = c-sign*t
                        for shift in (-3*d//8, 3*d//8):
                            xy = (c-sign*(t+shift), sign*(c-col))
                            assert xy[1] == t and abs(xy[0]-col) == abs(shift)
                            assert abs(x-col)+abs(ext)*d//16 < abs(shift)
                        counts[1] += 1
        for x in range(8*d):
            lo = ((2*x-1)//d)*(d//2)
            h = d
            assert lo < x < lo+h
            assert x-3*(h+1) < lo-(h+1) < x
            assert x < lo+h+(h+1) < x+3*(h+1)
            counts[2] += 1
    pts = [(x,t) for x in range(4) for t in range(4)]
    for mask in range(1 << len(pts)):
        ss = [p for i,p in enumerate(pts) if mask >> i & 1]
        a = {x-t for x,t in ss}
        b = {x+t for x,t in ss}
        assert len(ss) <= len(a)*len(b)
        assert len({(x-t,x+t) for x,t in ss}) == len(ss)
    assert len({x-t for x,t in pts if x == t}) == 1
    assert len({x+t for x,t in pts if x == t}) == 4
    print('windows, mirrors, holes, two slants', *counts, 1 << len(pts))


def ring():
    # All 2^12 deterministic unit-cell failure sets on a 4-by-3 torus.
    # Intersect row-by-row and column-by-column. Same OR of rectangles.
    nx, ny = 4, 3
    X = (1<<nx)-1
    Y = (1<<ny)-1
    full = (1<<(nx*ny))-1
    ar = [[sum(1<<((i+j)%n) for j in range(k))
           for i in range(n) for k in range(1,n+1)] for n in (nx, ny)]
    cases = 0
    for a,b in product(*ar):
        r = sum((a if b>>t&1 else X) << (t*nx) for t in range(ny))
        c = sum(1<<(x+t*nx) for x in range(nx)
                for t in range(ny) if a>>x&1 or not (b>>t&1))
        assert r == c
        inside = full ^ r
        for m in range(full+1):
            assert ((m & r) == 0) == ((m & ~inside) == 0)
            cases += 1
    print('mixed rectangles with seams', cases)


def weights():
    # Positive row sums with exact zero drift. The unnormalized step energies
    # can have either sign, even though the two spectra are nonnegative.
    cases = 0
    for a,b,u,v in product(range(1,10), repeat=4):
        w = [F(u,a+b+u), F(a,a+b+u), F(b,a+b+u)]
        d = [0, -b, a]
        assert sum(w) == 1 and sum(x*y for x,y in zip(w,d)) == 0
        t = F(v,10)
        q = F(1, 2)
        p = [q**(4*(a+b)+v*e) for e in d]
        # Bases encode exp(-t d) through integral powers, so the tangent
        # subtraction is exact even when log(2) is irrational.
        net = sum(x*y for x,y in zip(w,p)) - q**(4*(a+b))
        assert net > 0
        assert sum(x*(a+b+e)**2 for x,e in zip(w,d)) > (a+b)**2
        assert t <= 1
        cases += 1
    # A square bistochastic overlap matrix with distinct eigenvalues and
    # zero drift in every row would have to be supported on equal energies.
    ds = [1,2,4]
    for a,b,c in product(range(7), repeat=3):
        W = np.array([[6-a-b,a,b],[a,6-a-c,c],[b,c,6-b-c]], dtype=np.int64)
        if W.min() >= 0 and (W@ds == np.array(ds)*6).all():
            assert a == b == c == 0
    print('exact drifting rows and finite rigidity', cases, 7**3)


def finite_heat():
    rng = np.random.default_rng(276)
    cases = 0
    for d in range(4,13):
        for _ in range(12):
            a = rng.uniform(0,1,(d,d))
            a = (a+a.T)/(2*d)
            H = np.diag(a.sum(axis=0))-a
            for r in (1, 2, d-1):
                Q = np.linalg.qr(rng.normal(size=(d,r)))[0]
                lam,U = np.linalg.eigh(Q.T@H@Q)
                nu,V = np.linalg.eigh(H)
                w = (U.T@Q.T@V)**2
                assert np.allclose(w.sum(axis=1),1,atol=4e-14,rtol=0)
                assert np.allclose(w@nu,lam,atol=4e-14,rtol=0)
                dif = nu[None,:]-lam[:,None]
                logB = []
                for h in (0.0625,0.125,0.1875,0.5,1.,2.,3.5):
                    D = ((Q@U)*np.exp(-(4-h)*lam))@(Q@U).T
                    C = (V*np.exp(-h*nu))@V.T
                    actual = np.trace(D@C)-sum(np.exp(-4*lam))
                    rem = np.expm1(-h*dif)+h*dif
                    result = (np.exp(-4*lam)@(w*rem)).sum()
                    assert result > 0 and abs(actual-result) < 2e-13
                    logB.append(math.log(result/h**2))
                    cases += 1
                assert 2*logB[1] <= logB[0]+logB[2]+1e-12
    # Trace agreement without pointwise ordering cannot imply equality.
    A = np.array([[1,0],[0,0]])
    B = np.array([[0,0],[0,1]])
    assert np.trace(A) == np.trace(B) and not (A == B).all()
    print('compressed heat trace comparisons', cases)


def slit():
    # Periodic versus Dirichlet on [0,1], as in LNC13. Keep only the
    # mode n=1 at the left endpoint and the periodic constant at the right.
    # Discarded terms are nonnegative in the exponential remainder.
    tvals = []
    for m in range(2,15):
        n = 2**m
        t = 1.0/n**2
        k = np.arange(n,2*n,dtype=np.float64)
        y = t*(4*k*k-1)
        w = 16/(np.pi**2*(4*k*k-1)**2)
        left = np.exp(-4)*(w*(np.expm1(-y)+y)).sum()
        k = k[k%2 == 1]
        w0 = 8/(np.pi**2*k**2)
        right = (w0*(-np.expm1(-t*k*k)-t*k*k*np.exp(-4*k*k))).sum()
        assert 0.0003 < left*n**3 < 0.01
        assert 0.01 < right*n < 1.0
        tvals.append((t, left/t**2,right/t))
    assert all(i[1] < j[1] and i[2] < j[2] for i,j in zip(tvals,tvals[1:]))
    print('slit dyadic bands', len(tvals), 'last lower tests', tvals[-1])


def extrapolate():
    # Exact exponent budget for CLH8. At small a, the endpoint loss
    # (a-s)/(b-a) can be made strictly less than any fixed positive e.
    checks = 0
    for p,q,v in product(range(1,13),range(1,27),range(1,21)):
        e = F(p,q)
        b = F(4*v,20)
        a = b*e/(2+e)
        for j in range(7):
            s = j*a/7
            assert (a-s)/(b-a) <= e/2 < e
            assert (b-s)/(b-a) == 1+(a-s)/(b-a)
            checks += 1
    print('rational extrapolation', checks)


if __name__ == '__main__':
    grids()
    ring()
    weights()
    finite_heat()
    slit()
    extrapolate()
    if '--lean' in sys.argv:
        lean()
    print('CLR, CLP, CLH checks passed')
