"""Independent deterministic finite checks for WR. No Wilson sampling."""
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
    results = re.findall(r"'Window189\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window189\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 21
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def wall_checks():
    # Five x sites, three t sites. Two full walls at t=0,2.
    # B is one binary exterior site. The middle row is -2,...,2.
    # Use conditional expectations by finite partition, all states positive.
    states = np.arange(2**16, dtype=np.uint32)
    bits = ((states[:, None] >> np.arange(16)) & 1).astype(int)
    spin = 2. * bits - 1.
    edges = [(j, j+1) for j in range(15) if j % 5 != 4]
    edges += [(j, j+5) for j in range(10)]
    edges += [(j, 15) for j in (0, 5, 10, 4, 9, 14)]
    base = [0,1,2,3,4,10,11,12,13,14]
    v, vp = [6,8], [5,9]
    wall = [1,2,3,11,12,13] + v
    B, phi = spin[:,15], spin[:,7]
    rng = np.random.default_rng(18901)
    maxerr = 0.
    gap = 0.
    for trial in range(12):
        logp = sum((rng.random()*.6+.07)*spin[:,j]*spin[:,l] for j,l in edges)
        logp += .12 * (spin[:, 5] * spin[:, 6] * spin[:, 0] * spin[:, 1])
        prob = np.exp(logp)
        prob /= prob.sum()

        def expct(x):
            return np.sum(prob*x)

        def ce(y, js):
            key = bits[:,js] @ (1 << np.arange(len(js)))
            den = np.bincount(key, weights=prob)
            return (np.bincount(key, weights=prob*y)/den)[key]

        def verify(y,z):
            nonlocal maxerr
            diff = abs(y-z).max() if np.ndim(y-z) else abs(y-z)
            maxerr = max(maxerr, diff)
            assert diff < 1e-10, diff

        h0 = ce(B,wall)
        h = ce(B,base+v)
        hp = ce(B,base+vp)
        gap = max(gap, expct((h0-h)**2))
        verify(ce(hp,base+v),h)
        verify(ce(hp,wall),h0)
        verify(expct((hp-h)**2),expct(hp*hp)-expct(h*h))
        assert expct(h0*h0) >= expct(abs(ce(B,[7])))**2-1e-12
        s = ce(B,base)
        v1 = ce((hp-s)**2,base)
        loss = ce((hp-h)**2,base)
        verify(ce((h-s)**2,base),v1-loss)
        f = ce(phi,wall)
        fp = ce(phi,base+vp)
        verify(f,ce(phi,base+v+vp+[15]))
        verify(fp,ce(phi,base+vp+[15]))
        verify(ce(f,base+vp),fp)
        verify(ce(f,base), ce(fp,base))
        verify(expct((f-fp)**2),expct(f*f)-expct(fp*fp))
        assert expct((fp-ce(fp,base))**2)+1e-12 >= max(
            0,abs(expct(phi*B))-expct(abs(s)))**2
        assert 1-expct(fp*fp)+expct(ce(fp,base)**2) <= (
            6*(1-expct(phi*B))+2*expct(abs(s))+1e-12)
    assert gap > .01
    print('WR5-8,18-22 Gibbs', 12*len(states),'max error %.3g, extension change %.7g'%(maxerr,gap))


def affinity():
    # WR14-16 with arbitrary posteriors and positive channel.
    rng = np.random.default_rng(18902)
    N = 0
    for rows, cols in product(range(2,9), repeat=2):
        for step in range(36):
            p = rng.dirichlet(np.ones(rows))
            W = rng.dirichlet(np.ones(cols)*.5, rows)
            s = rng.uniform(-1,1,rows)
            t = (p*s) @ W / (p @ W)
            m = np.sum(W * (s[:,None]-t[None,:])**2,axis=1)
            a = np.sqrt(W) @ np.sqrt(W).T
            diff = (s[:,None]-s[None,:])**2
            residual = np.sqrt(m)
            assert np.max(a*a*diff-(residual[:,None]+residual[None,:])**2)<1e-12
            q = W[:,None,:]
            r = W[None,:,:]
            pair = np.sum(q*r/(q+r),axis=2)
            assert np.max(diff*pair-m[:,None]-m[None,:])<1e-12
            v, l = p@(s-p@s)**2, p@m
            assert p @ (a*a*diff) @ p <= 4*l+1e-12
            assert p @ (a*a <= 32*l/v**2) @ p >= v/8-1e-12
            N += rows**2
    print('WR14-16 independent outer pairs', N)

def grids():
    n = 0
    for k in range(2,391):
        # On a fixed row any nondecreasing sequence with total mass <=1
        # is a convex combination of these single jumps and zero.
        start = (k+1)//2
        length = k-start+1
        d = k//2
        s = 0
        while d:
            for jump in range(1,k+1):
                count = max(0,min(jump+d-1,k)-max(jump,start)+1)
                assert k*count <= 2*d*length
                n += 1
            s += 1
            d //= 2
        assert sum(F(1,j*j) for j in range(1,s+1))<2
    print('WR10 one-jump cuts', n)


def pad():
    n = 0
    # A row is any bit sequence with independent multiplicative noises.
    for k in range(2,9):
        r = F(2*k-1,2*k)
        law = {}
        for errors in product((-1,1),repeat=k+1):
            mass = math.prod(1+r*e for e in errors)/2**(k+3)
            for h,b in product((-1,1),repeat=2):
                v = tuple(b*h*math.prod(errors[j:]) for j in range(k+1))
                law[h,b,v]=mass
        assert sum(law.values())==1
        for h,b,v in law:
            assert law[h,b,v] == law[-h,-b,v]
            assert law[h,b,v] == law[h,-b,tuple(-x for x in v)]
        for j in range(k+1):
            sm = 0
            for (h,b,v),pr in law.items():
                pred = h*v[j]*r**(k-j+1)
                sm += pr*(pred**2-pred*b)
                n += 1
            assert sm == 0
        assert r**(2*k+2)>F(1,8) and F(7,8)<=k*(1-r*r)<1
    print('Rim parity martingale exact',n)


if __name__ == '__main__':
    assert sys.argv[1:] in ([],['--lean'])
    wall_checks()
    affinity()
    grids()
    pad()
    if '--lean' in sys.argv[1:]:
        lean()
