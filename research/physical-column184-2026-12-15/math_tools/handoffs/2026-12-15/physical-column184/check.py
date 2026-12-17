"""Independent deterministic finite checks for CL1–35. No Wilson sampling."""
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
    results = re.findall(r"'Column184\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Column184\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 46
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def near(x, y, tol=3e-11):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def le(x, y, tol=3e-11):
    assert x <= y + tol*(1 + abs(x)+abs(y)), (x,y)


def tilt(rng):
    # Two synchronized arcs, on an actual positive heat semigroup, no IID shortcut.
    from itertools import combinations
    cases = paths = 0
    for m in (2, 3, 4):
        for test in range(6):
            a = rng.uniform(.05,1,(m,m))
            v = rng.uniform(.1,1,m)
            v /= np.linalg.norm(v)
            a = (a+a.T)/2
            a -= np.diag((a@v)/v)
            val, vec = np.linalg.eigh(a)
            b = (1 + test) / 16
            w = (vec*np.exp(b*val))@vec.T
            assert w.min() > 0
            w = np.kron(w,w)
            psi = np.kron(v,v)
            near(w@psi,psi)
            m2 = m*m
            n = 2
            grids = np.indices((m2,)*(2*n)).reshape(2*n,-1)
            pathweight = (psi@w)[grids[0]] * (w@psi)[grids[-1]]
            for x,y in zip(grids[:-1],grids[1:]):
                pathweight *= (w@w)[x,y]
            near(pathweight.sum(),1)
            eta = np.exp(b*val[-2])
            for inds in combinations(range(m2),2):
                h = np.zeros(m2)
                h[list(inds)] = 1
                mean = (psi*psi)@h
                s = h[grids].sum(axis=0)
                near(pathweight@s, 2*n*mean)
                zeta = .25
                t = zeta/16
                diag = np.exp(t*(h-1))
                tmat = (w*diag) @ w
                amp = np.linalg.matrix_power(tmat,n)@psi
                lhs = pathweight@np.exp(t*(s-2*n))
                near(lhs,amp@amp)
                le(pathweight@(s>=2*n*(mean+zeta)),np.exp(2*n*t*(1-mean-zeta))*lhs)
                a0 = np.linalg.norm(psi*diag)
                near(a0,np.exp(-t)*np.sqrt(1+mean*np.expm1(2*t)))
                le(np.linalg.norm(tmat,2),a0+eta)
                le(a0+t*zeta/16, np.exp(t*(mean-1)+t*zeta/4))
                cases += 1
                paths += s.size
    print('Open arms   ',cases,'real heat tests,',paths,'weighted paths')


def votes():
    # Values are integer weights for four categorical laws, row vectors are counts.
    mu = np.array([[12,2,3,3],[2,10,4,4],[2,2,7,9],[12,3,2,3]])
    d2 = np.abs(mu[:,None,:]-mu[None,:,:]).sum(axis=-1)
    n = 5
    table = np.array([r for r in product(range(n+1),repeat=4) if sum(r)==n])
    ballots = []
    for row in table:
        mask = 0
        for i in range(4):
            for j in range(i):
                if d2[i,j] <= 8:
                    continue
                ev = (mu[i]>mu[j]).astype(int)
                if 40*(ev@row)>n*(ev@(mu[i]+mu[j])):
                    mask |= 1<<(4*i+j)
        ballots.append(mask)
    def verify(i,j,k):
        tally = (i&j) | (j&k) | (i&k)
        accepted = set(range(4))
        for u in range(4):
            for w in range(u):
                if d2[u,w] > 8:
                    accepted.discard(w if tally & (1<<(4*u+w)) else u)
        assert all(d2[a,b]<=8 for a in accepted for b in accepted)
    for a,b,c in product(ballots, repeat=3):
        verify(a,b,c)
    print('Tournament  ',len(ballots)**3,'three-band rows checked exactly')


def ratios(rng):
    count = 0
    for it in range(240):
        n = 2+it%5
        m = 3+it%3
        p = rng.integers(1,17,(n,m)).astype(float)
        p /= p.sum()
        a,t = p.sum(axis=1),p.sum(axis=0)
        lam = p/np.outer(a,t)
        y = np.arange(m)%3
        aj = np.arange(n)%2
        cell = np.eye(2)[aj].T @ p @ np.eye(3)[y]
        prior = cell.sum(axis=0)
        post = (cell/cell.sum(axis=1,keepdims=True))[aj][:,y]
        rr = post/prior[y]
        near(a@rr,1)
        near(np.sum(p*abs(1-1/rr)),np.abs(cell-np.outer(cell.sum(axis=1),prior)).sum())
        mask = (p < rng.uniform(.7,1.3)/(m*n)).astype(float)
        h = np.sqrt(lam*rr*np.outer(a,t))
        le(np.linalg.norm(h,2),1)
        x,z,u,w = np.indices((n,m,n,m))
        weight = p[x,z]*p[u,w]
        d = lam[x,z]*lam[u,w]/(lam[x,w]*lam[u,z])
        near((weight/d).sum(),1)
        pair = (weight*np.sqrt(rr[x,z]*rr[u,w]/d)*mask[x,w]*mask[u,z]).sum()
        le(pair,(p*mask).sum())
        single = lam[x,z]/lam[u,z]
        near((weight/single).sum(),1)
        le((weight*np.sqrt(rr[x,z]/single)*mask[u,z]).sum()**2,(p*mask).sum())
        for v in (1,1.4,2.8,4):
            far = (post[x,z] > v*prior[y].max())
            tv = abs((cell.T/prior[:,None])[y[z]]-(cell.T/prior[:,None])[y[w]]).sum(axis=-1)/2
            le(np.sum(weight*far*(tv<=.1)), .1+1/v)
        count += 1
    print('Column      ',count,'positive tables, two-sided and single-column bounds')

def thresholds():
    checked = 0
    for l in range(4,25):
        for s in range(l+1):
            for v in range(1,(l//4)+1):
                sp = min(l-v,max(3*v,s))
                assert 3*v <= sp <= l-v and -v<=sp-s<=3*v
                for c,c2 in product(range(l+1),repeat=2):
                    # log thresholds with v losses, taking w=v.
                    if c+c2>sp:
                        assert max(c,c2)>v and 2*l+c+c2-v >= 2*l+s-2*v
                    else:
                        assert max(c,c2)<=l-v and 4*l-c-c2-v >= 4*l-s-4*v
                    if max(c,c2)<=sp:
                        assert 4*l-c-c2-v >= 4*l-2*s-7*v
                    if c<=sp:
                        assert c<=l-v and 2*l-c-v >= 2*l-s-4*v
                    else:
                        assert c>v and l+c-v>=l+s-2*v
                    checked += 1
    print('Thresholds  ',checked,'paired and single cutoffs including endpoints')


def retain():
    # Two positive binary tables, distinct conditional row laws.
    # Keep the reports, evaluate each assigned column at both real inputs.
    rows = (((1,2),(3,1)), ((3,2),(2,3),(1,1)))
    def cuts(tab):
        s = sum(map(sum,tab))
        t = [F(0)]
        for r in tab:
            t.append(t[-1]+F(sum(r),s))
        return t
    def likelihood(tab, y):
        return [F(r[y]*sum(map(sum,tab)),sum(r)*sum(w[y] for w in tab))
                for r in tab]
    checked = 0
    for size in range(2,130):
        for tab,other in product(rows, repeat=2):
            x1,x2 = cuts(tab),cuts(other)
            bad = 0
            for i in range(size):
                a,b = F(i,size), F(i+1,size)
                if any(a<w<b for w in x1+x2):
                    bad += 1
                    continue
                for z,xx in ((tab,x1),(other,x2)):
                    u = next(j for j in range(len(z)) if xx[j]<=a<xx[j+1])
                    for y in (0,1):
                        vals = likelihood(z,y)
                        averaged = size*sum(val*max(0,min(bb,b)-max(aa,a))
                              for val,aa,bb in zip(vals,xx,xx[1:]))
                        assert averaged == vals[u]
                        checked += 1
            assert bad <= len(tab)+len(other)-2
    print('Retained    ',checked,'integer-column decodings with unequal cuts')


def centre(rng):
    count = 0
    for n in range(2,10):
        for m in range(2,8):
            for _ in range(2):
                q = rng.uniform(size=(n,4,m))
                q /= q.sum(axis=2,keepdims=True)
                avg = q.mean(axis=1)
                assert np.all(q <= 4*avg[:,None,:])
                # Average over the four shifts before applying one-sided channels.
                base = rng.integers(1,12,size=(n,n,4))
                joint = np.zeros((n,4,n,4))
                for i,j in product(range(4),repeat=2):
                    joint[:,i,:,j] = base[:,:,i^j]
                joint /= joint.sum()
                inter = joint.sum(axis=(1,3))
                law = np.einsum('iajb,ik,jl->ikjl',joint,avg,avg)
                dense = law/(law.sum(axis=(2,3))[:,:,None,None]*law.sum(axis=(0,1))[None,None,:,:])
                near(dense,(inter/(inter.sum(axis=1)[:,None]*inter.sum(axis=0)))
                     [:,None,:,None]*np.ones_like(dense))
                count += 1
    # Forgetting one unaligned bit can erase all likelihood signal.
    m = F(2,3)
    p = ((m/2,(1-m)/2),((1-m)/2,m/2))
    assert p[0][0]*p[1][1]/(p[0][1]*p[1][0]) == 4 and sum(map(sum,p))==1
    print('Centre      ',count,'simultaneous four-shift tables and one bit-loss control')


def main():
    assert sys.argv[1:] in ([], ['--lean'])
    rng = np.random.default_rng(184)
    tilt(rng)
    votes()
    ratios(rng)
    thresholds()
    retain()
    centre(rng)
    if '--lean' in sys.argv:
        lean()


if __name__ == '__main__':
    main()
