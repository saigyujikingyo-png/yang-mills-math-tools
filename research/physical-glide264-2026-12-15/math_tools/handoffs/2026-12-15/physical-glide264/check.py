"""Offline checks of the RFL finite estimates. No production sampling."""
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
    results = re.findall(r"'Glide264\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Glide264\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def bezout(m, n):
    if n == 1:
        return 0, -1
    a = pow(m, -1, n)
    return a, (a*m-1)//n


def rect(d, l, z):
    g = math.gcd(d-z, l)
    m, n = (d-z)//g, l//g
    a, b = bezout(m, n)
    assert m*a-n*b == 1
    return g, 2*d*n, a*(d+z)+b*l


def geometry():
    menu = {'inverse':0, 'parity':0, 'basis':0, 'unshifted':0, 'slits':0}
    for q in range(2, 401):
        for a in range(1, q):
            if math.gcd(a, q) != 1:
                continue
            i = pow(a, -1, q)
            j = (1-a*i)//q
            assert -a*i-j*q == -1 and (a*i) % q == 1
            menu['inverse'] += 1
        if q % 2 == 0:
            got = {a for a in range(q) if (a*a-1) % (2*q) == 0}
            made = set()
            for n in range(1, q//2+1):
                if q % (2*n):
                    continue
                m = q//(2*n)
                if math.gcd(m,n) != 1:
                    continue
                g, L, a = rect(m, n, 0)
                assert g == 1 and L == q
                assert (a-1) % (2*n) == (a+1) % (2*m) == 0
                assert (a+rect(n,m,0)[2]) % q == 0
                assert math.gcd((a-1)//2, q//2) == n
                made.add(a % q)
                menu['unshifted'] += 1
            assert made == got
    assert (3**2-1) % 8 == 0 and (3**2-1) % 16 != 0
    for n, q, m in product(range(300,441), range(5,32,2), range(1,10,2)):
        w = min(range(n//q-2, n//q+4), key=lambda w: (w%2!=n%2, abs(w*q-n)))
        t, l = q*w, (m*q+1)*w
        h = l-m*n
        assert n%2 == t%2 and abs(n-t) <= q
        assert l%(2*w) == 0 and 2*w < min(t,n)
        assert (l-h, -l-h-m*n) == (m*n, -2*l)
        assert (l-w, -l-w-m*t) == (m*t, -2*l)
        menu['parity'] += 1
    for d, l, z in product(range(1,32), range(1,26), range(-18,19)):
        g, L, h = rect(d, l, z)
        assert g*L == 2*d*l
        for t, x in ((d-z,d+z), (-l,l)):
            assert t%g == 0 and (x-t//g*h)%L == 0
        menu['basis'] += 1
    for d in range(128,2049,128):
        for a in (d//8,d//4):
            b=d//64
            for j in range(-d//32,d//32+1):
                assert 0 < d-a-j-b < d-a-j < d
                intervals=[(0,0),(d//2,d//2),(2*d-a-b,2*d-a),(3*d//2-a-b,3*d//2-a)]
                assert all(x2<y1 or y2<x1 for (x1,x2),(y1,y2) in combinations(intervals,2))
                assert a+b < d//3 and 0 < 2*d-2*a-2*b
                menu['slits'] += 1
    print('RFL6-12,22,27,29-33,39-45 exact',menu)


def rows(L):
    return ((np.arange(1<<L)[:,None] >> np.arange(L)) & 1)


def close_trace(M, spins, s):
    # Terminal row equals the initial row rolled by s. Lattice spin x reads x-s.
    target = np.roll(spins,s,axis=1) @ (1 << np.arange(spins.shape[1]))
    return sum(M[np.arange(len(M)),target])


def ordinary(g, L, s, insertions=()):
    spins = rows(L)
    same = (spins[:,None,:] == spins[None,:,:]).sum(axis=2)
    internal = (spins == np.roll(spins,1,axis=1)).sum(axis=1)
    step = (1 << (same+internal[:,None])).astype(object)
    prod = np.eye(len(spins),dtype=object)
    for time in range(g):
        weights = np.ones(len(spins),dtype=object)
        for t, x in insertions:
            if t%g == time:
                weights *= 1+spins[:,(x-(t//g)*s)%L]
        prod = prod @ (weights[:,None] * step)
    return close_trace(prod, spins, s)


def diagonal(d, l, z, insertions=(), squared=None):
    spins=rows(l)
    def eq(X):
        return (spins[:,None,:] == X[None,:,:]).sum(axis=2)
    step = (1 << (eq(spins)+eq(np.roll(spins,-1,axis=1)))).astype(object)
    prod = np.eye(len(spins),dtype=object)
    for u in range(2*d):
        weights = np.ones(len(spins),dtype=object)
        for t, x in insertions:
            if t+x==u:
                weights *= 1+spins[:,(x-u//2)%l]
        prod = prod @ (weights[:,None] * (step if u%2==0 else step.T))
        if squared is not None and u+1==d:
            left = prod.copy()
    if squared is not None:
        assert z==0 and np.array_equal(prod,left@left.T)
        assert close_trace(prod,spins,0)==sum((left**2).flat)
    return close_trace(prod,spins,z)


def ising():
    counts = [0]*4
    for d,l,z in product(range(1,10),range(1,8),range(-9,10)):
        g,L,s=rect(d,l,z)
        if L>7:
            continue
        for inserts in ((),((0,0),),((0,1),(d-1,d))):
            assert ordinary(g,L,s,inserts) == diagonal(d,l,z,inserts)
            counts[0]+=1
        if ordinary(g,L,s)!=ordinary(g,L,0):
            counts[1]+=1
        q=L//math.gcd(L,s)
        if 1<q and q*g<=7:
            b=pow((s*q)//L,-1,q)
            assert ordinary(g,L,s)==ordinary(L//q,q*g,b*g)
            counts[2]+=1
    for d,l in product(range(2,8),range(2,8)):
        for c in range(1,d):
            inserts=((0,c),(d-c,d))
            val=diagonal(d,l,0,inserts,squared=True)
            g,L,s=rect(d,l,0)
            if L<=7:
                assert val==ordinary(g,L,s,inserts)
            counts[3]+=1
    assert min(counts)>0
    print('RFL ordinary-vs-diagonal integer Ising, seam-sensitive, inverse, reflection', counts)

def thermal():
    rng = np.random.default_rng(264)
    harm = 0
    angles = 0
    for size in range(2,14):
        modes = np.arange(size)
        rates=1-np.cos(2*np.pi*modes/size)
        def heat(t):
            return np.fft.ifft(np.exp(-rates*t)[None,:]*np.fft.fft(np.eye(size)),axis=1).real
        for t in (0.7,2.,5.):
            for j in range(size):
                for ratio in (0.1,0.25,0.5,0.9):
                    r=ratio*t
                    A=heat(t/2)
                    B=np.roll(A,j,axis=0)
                    G=np.sqrt(A*B)
                    val=lambda t: np.trace(np.roll(heat(t),j,axis=0))
                    assert np.sum(G*(heat(r)@G)) <= val(t+r)+1e-11
                    assert 2*val(t)**2 <= (np.trace(heat(t-r))+val(t-r))*val(t+r)+1e-10
                    angles+=1
        for _ in range(12):
            tags=rng.integers(0,2,size=size)
            tags=tags*tags[-modes]
            times=rng.random(7)+0.25
            seams=rng.integers(0,size,size=7)
            V=tags*(np.exp((-times[:,None]*rates)+2j*np.pi*seams[:,None]*modes/size))
            Gram=np.array([[np.sum(tags*np.exp(-rates*(r+s))*
                np.cos(2*np.pi*(h-j)*modes/size)) for s,h in zip(times,seams)]
                for r,j in zip(times,seams)])
            assert np.max(np.abs(V.conj()@V.T-Gram))<1e-10
            assert np.min(np.linalg.eigvalsh(Gram))>-1e-10
            U=np.linalg.qr(rng.normal(size=(size,size)))[0]
            D=(U*np.exp(-rates))@U.T
            K=(U*(tags*np.exp(-rates)))@U.T
            assert np.linalg.norm(K@(D-K))<1e-12
            assert abs(np.sum(K*K)-np.sum(D*K))<1e-12
            harm+=1
    print('RFL20-27,47-51 thermal checks, Gram and Harnack',harm,angles)


if __name__ == '__main__':
    assert sys.flags.optimize == 0
    geometry()
    ising()
    thermal()
    if '--lean' in sys.argv:
        lean()
    print('RFL checks passed')
