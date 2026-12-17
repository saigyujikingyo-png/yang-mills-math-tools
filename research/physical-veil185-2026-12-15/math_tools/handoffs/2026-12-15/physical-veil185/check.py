"""Independent deterministic finite checks for VL1–54. No Wilson sampling."""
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
    results = re.findall(r"'Veil185\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Veil185\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 51
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



def walk_area():
    # Non-backtracking planar closed words modulo first direction.
    best, count = 0, 0
    def step(i, x, y, area, d):
        nonlocal best, count
        if x == 0 and y == 0:
            assert abs(area) <= (i*i)//16
            best, count = max(best, abs(area)), count + 1
        if i + abs(x) + abs(y) >= 13 or i == 12:
            return
        for k, (u, v) in enumerate(((1,0),(0,1),(-1,0),(0,-1))):
            if (k-d) % 4 != 2:
                step(i+1, x+u, y+v, area+x*v, k)
    step(1,1,0,0,0)
    assert best == 9 and count > 1000
    print('Closed planar walks, maximal area', count, best)


def caps(rng):
    total = 0
    for L in (232, 248, 256, 336, 384, 448, 512, 768, 1024):
        r, R = 9*L//32, 11*L//32
        t0 = 5*L//16
        assert r < t0 < t0+1 < R
        u, v = rng.integers(2,size=(2,L,L),dtype=np.int8)
        faces = u ^ v ^ np.roll(u,-1,1) ^ np.roll(v,-1,0)
        for x in (L//4, 3*L//4):
            for cut in (L//2+1, L//2+L//96):
                assert abs(cut-x)+1 < r
            for s in (r,R):
                xx = (np.arange(x-s,x+s))%L
                tt = (np.arange(-s,s))%L
                inner = np.zeros((L,L), dtype=bool)
                inner[np.ix_(xx,tt)] = True
                area = int(inner.sum())
                assert area == 4*s*s
                rim = int((u[xx,-s].sum()+u[xx,s].sum()+v[(x-s)%L,tt].sum()
                           +v[(x+s)%L,tt].sum()) % 2)
                assert faces[inner].sum()%2 == faces[~inner].sum()%2 == rim
                if s == r:
                    blocks = [(xx, tt)]
                else:
                    a = np.arange(x+s,x-s+L)%L
                    blocks = [(a,np.arange(L)),(xx,np.arange(s,L-s))]
                tiles, cover = 0, np.zeros_like(faces)
                for aa, bb in blocks:
                    cover[np.ix_(aa,bb)] += 1
                    tiles += ((len(aa)+2)//3)*((len(bb)+2)//3)
                    # local width <= 3, height <= 3
                assert np.array_equal(cover, inner if s==r else ~inner)
                actual = int(cover.sum())
                assert actual/9 <= tiles <= actual/9 + 3*L
                total += tiles
    print('Two centres, tiled dual fillings', total)


def pair_sum(z, n):
    # parity transfer of a string of n independent Z2 plaquettes
    a, b = F(1), F(0)
    for _ in range(n):
        a, b = a*(1+z)+b*(1-z), a*(1-z)+b*(1+z)
    assert a+b == 2**n
    return {1:a/2**(n-1),-1:b/2**(n-1)}


def flux():
    # Independent enumeration of the 2D Z2 plaquette law with one global constraint.
    tested = 0
    for z, n, r, R in product((F(1,2),F(3,5),F(9,10)),(8,10,12),(1,2),(2,3)):
        if not r < R < n//2:
            continue
        l,c,o = 4*r*r, 4*(R*R-r*r), n*n-4*R*R
        left, mid, right = (pair_sum(z, size) for size in (l,c,o))
        p = {(a,b):left[a]*right[b]*mid[a*b] for a,b in product((-1,1),repeat=2)}
        t = {(a,b):left[a]*right[b]*mid[-a*b] for a,b in p}
        tau = sum(t.values())/sum(p.values())
        assert tau == (1-z**(n*n))/(1+z**(n*n))
        for a,b in p:
            assert p[a,b]+t[a,b] == 2*left[a]*right[b]
            assert (p[a,b]-t[a,b])/(p[a,b]+t[a,b]) == a*b*z**c
        tested += 1
    print('Z2 full tori with and without seam', tested)


def close(a,b):
    np.testing.assert_allclose(a,b,rtol=3e-11,atol=2e-12)


def hidden(rng):
    for _ in range(96):
        u, v = rng.uniform(-.999,.999, (2,5))
        k = rng.uniform(-.999,.999,(5,5))
        W = rng.random((5,5)) + .001
        l = np.stack([1+u, 1-u], axis=1)*rng.random((5,1))
        r = np.stack([1+v, 1-v], axis=1)*rng.random((5,1))
        sgn = np.array([1.,-1.])
        K = k[:,None,:,None]*sgn[None,:,None,None]*sgn[None,None,None,:]
        mid = W[:,None,:,None]*l[:,:,None,None]*r[None,None,:,:]
        p, q = mid*(1+K), mid*(1-K)
        if q.sum() > p.sum():
            p,q,k,K = q,p,-k,-K
        p0 = p.sum((1,3))
        q0 = q.sum((1,3))
        hk = 1+u[:,None]*v[None,:]*k
        close(p0, W*l.sum(1)[:,None]*r.sum(1)[None,:]*hk)
        H = (1+K)/hk[:,None,:,None]
        close(q0/p0,(2-hk)/hk)
        assert np.max(H - 1 - (q0/p0)[:,None,:,None]) < 2e-12
        assert (p*H).sum()/p.sum() <= 2
        ij = rng.integers(5,size=(4,80))
        ab = rng.integers(2,size=(4,80))
        i,j,x,y = ij
        a,b,c,d = ab
        def cross(m):
            return m[i,a,j,b]*m[x,c,y,d]/(m[x,c,j,b]*m[i,a,y,d])
        close(cross(p),cross(H)*(p0[i,j]*p0[x,y]/(p0[x,j]*p0[i,y])))
        # explicitly sum the 7 ordered intermediate signs
        kernels = rng.uniform(-1,1,8)
        mat = np.ones((2,2))*.0 + np.eye(2)
        for t in kernels:
            mat = mat @ ((1+t*np.outer(sgn,sgn))/2)
        close(2*mat,1+np.prod(kernels)*np.outer(sgn,sgn))
    print('Erased odds and signed cross identities', 96*80)


def semigroup(rng):
    count = 0
    for n in (2,3,4):
        flip = np.arange(2*n)^1
        cen = np.eye(2*n)[flip]
        even = (np.eye(2*n)+cen)/2
        for _ in range(12):
            v = rng.random((2*n,2*n))
            w = v @ v.T + np.eye(2*n)
            w += cen @ w @ cen
            w /= np.linalg.eigvalsh(w)[-1]
            we = w @ even
            for gaps in ((1,1,2),(2,3,2),(1,2,1,2)):
                # retain only orbit labels, sum all representatives
                size = len(gaps)
                i = np.indices([2*n]*size).reshape(size,-1)
                a,b,c = np.ones((3,i.shape[1]))
                for j,h in enumerate(gaps):
                    x,y = i[j],i[(j+1)%size]
                    p = np.linalg.matrix_power(w,h)
                    a *= p[x,y]
                    b *= p[x,flip[y] if j==0 else y]
                    c *= np.linalg.matrix_power(we,h)[x,y]
                co = np.ravel_multi_index(i//2,[n]*size)
                law = lambda val: np.bincount(co,weights=val)/val.sum()
                close(law(a+b),law(c))
                close(c.sum(),(a.sum()+b.sum())/2)
                assert a.sum() >= b.sum()-1e-12
                assert np.all(law(a)<=2*law(c)+1e-12)
                count += i.shape[1]
    print('Commuting positive kernels, full root tuples',count)

def coupled(rng):
    n = 7
    for _ in range(80):
        p = rng.random((2,n,n))**3+.0001
        q = p.sum()*(rng.random((2,n,n))**3+.0001)
        q = (p/p.sum()+q/q.sum())/2
        p /= p.sum()
        cp, cq = p.sum((1,2)), q.sum((1,2))
        sp, sq = p.sum(2)/cp[:,None], q.sum(2)/cq[:,None]
        tp, tq = p.sum(1)/cp[:,None], q.sum(1)/cq[:,None]
        lp = p / cp[:,None,None] / sp[:,:,None] / tp[:,None,:]
        lq = q / cq[:,None,None] / sq[:,:,None] / tq[:,None,:]
        hc = cp/cq
        hs = p.sum(2)/q.sum(2)
        ht = p.sum(1)/q.sum(1)
        h = p/q
        close(lp/lq, h*hc[:,None,None]/(hs[:,:,None]*ht[:,None,:]))
        # source 0 to target 1, monotone transport of the row marginal
        a,b = np.cumsum(sp,axis=1)
        start = np.maximum(np.r_[0,a[:-1]][:,None],np.r_[0,b[:-1]][None,:])
        pi = np.maximum(0,np.minimum(a[:,None],b[None,:])-start)
        close(pi.sum(0),sp[1])
        close(pi.sum(1),sp[0])
        for eta in (.05,.2,.4):
            if min(hc) < eta:
                continue
            d = sq-eta/2*sp
            assert np.min(d) > 0
            psi = eta/2*pi + np.outer(*d)/(1-eta/2)
            close(psi.sum(0),sq[1])
            close(psi.sum(1),sq[0])
            for z,c in ((0,1),(1,0)):
                arc,arcq = (pi,psi) if z==0 else (pi.T,psi.T)
                keep = hs[z]>=eta
                assert np.all(arcq[keep,:]/sq[z,keep,None]+1e-14 >=
                              eta**2/4*arc[keep,:]/sp[z,keep,None])
                # destination col with a foreign independent row
                true_row,new_row,col = np.indices((n,n,n))
                ok = (h[c,true_row,col]>=eta) & (hs[c,new_row]>=eta)
                dp = lp[c,true_row,col]/lp[c,new_row,col]
                dq = lq[c,true_row,col]/lq[c,new_row,col]
                assert np.all(dp[ok] >= eta**2/4*dq[ok]-1e-10)
    print('Dominated changes of two row laws', 80)


def repeat_check():
    # Two labels coarsened to one plus an independent common bit.
    # Exact finite tests of the empirical test over product records.
    bad = count = 0
    for n in (2,6,16,36,66,128):
        for a,b in product((.05,.2,.4,.55,.7,.95),repeat=2):
            if a >= b:
                continue
            mid = n*(a+b)/2
            def prob(p,low):
                return math.fsum(math.comb(n,j)*p**j*(1-p)**(n-j)
                                 for j in range(n+1) if ((j<=mid)==low))
            err = max(prob(a,False),prob(b,True))
            assert err <= 1/(n*(b-a)**2)+1e-14
            if err < .1:
                bad += 1
            count += 1
    assert bad > 0
    # A dominated law with individually identical repeated coordinates
    # violates a naive inference without conditional independence.
    for theta in (F(1,5),F(1,2),F(17,20)):
        p = {(a,b,c): F(1,8)*(1+theta*a*c) for a,b,c in product((-1,1),repeat=3)}
        assert sum(p.values())==1 and max(p.values()) <= F(1,4)
        assert sum(abs(w-F(1,8)) for w in p.values())/2 == theta/2
    print('Fixed-size repetition witnesses and three counterchecks',count)


def reject(rng):
    # Verify the cycle inequalities on arbitrary positive joint laws.
    n = 6
    for _ in range(96):
        t = rng.random((n,n))**4+1e-6
        t /= t.sum()
        a,b = t.sum(1),t.sum(0)
        k = t/(a[:,None]*b[None,:])
        lift = rng.random((n,n))**2
        lift /= a@lift
        fail = (rng.random((n,n))<.25)
        e = np.sum(t*fail)
        i,j,l,m = np.indices((n,n,n,n))
        wt = t[i,j]*t[l,m]
        D = k[i,j]*k[l,m]/(k[i,m]*k[l,j])
        D0 = k[i,j]/k[l,j]
        dual = np.sum(wt*fail[i,m]*fail[l,j]*np.sqrt(lift[i,j]*lift[l,m]/D))
        single = np.sum(wt*fail[l,j]*np.sqrt(lift[i,j]/D0))
        assert dual <= e+1e-12 and single <= math.sqrt(e)+1e-12
    print('Weighted positive row contractions', 96*n**4)


if __name__ == '__main__':
    rng = np.random.default_rng(185)
    walk_area()
    caps(rng)
    flux()
    hidden(rng)
    semigroup(rng)
    coupled(rng)
    repeat_check()
    reject(rng)
    if '--lean' in sys.argv[1:]:
        lean()
    print('VL1–54 finite checks passed. Uniform Wilson bounds not tested.')
