"""Independent deterministic finite checks for LV1–29. No Wilson sampling."""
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
    results = re.findall(r"'Level179\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Level179\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 24
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



def entropy(p):
    a = p[p>0]
    return -a @ np.log(a)


def cond(t):
    return entropy(t)-entropy(t.sum(axis=0))


def sparse(rng):
    tests = 0
    nclip = 0
    nz = 0
    for r in (2, 3, 4):
        for _ in range(150):
            m = rng.integers(3, 10)
            w = 5
            raw = rng.uniform(-1/8, 1/8, m)
            p = (1+raw-raw.mean())/m
            n = rng.integers(1, m)
            groups = np.minimum(np.arange(m), n-1)
            rng.shuffle(groups)
            x = rng.dirichlet(np.full(w, .2), n)
            chan = .992*x[groups]+.008*rng.dirichlet(np.full(w,.5),m)
            nu = p @ chan
            a = rng.random((w,)*r)**6
            s = 'ijkl'[:r]
            u = ','.join([s]+list(s))+'->'
            q = float(rng.uniform(.4, 1.6))
            f = a * min(1, q/(m**(r-1)*np.einsum(u,a,*([nu]*r))))

            def feats(z):
                cols = []
                for i in range(r):
                    others = [k for k in range(r) if k != i]
                    fmt = ','.join([s]+[s[k].upper()+s[k] for k in others])
                    cols.append(np.einsum(fmt+'->'+s[i]+''.join(s[k].upper() for k in others),
                                          z,*([chan]*(r-1)),optimize=True).reshape(w,-1))
                return np.concatenate(cols,axis=1)
            H = feats(f).sum(axis=1)
            cr = r*(4/3)**(r-1)*q
            assert nu @ H <= cr+1e-12
            B = rng.uniform(1,5)
            G = (H<=B)
            nclip += int(not G.all())
            f2 = f.copy()
            for i in range(r):
                f2 *= G.reshape((1,)*i+(w,)+(1,)*(r-1-i))
            phi = feats(f2)/math.sqrt(B)
            assert (phi**2).sum(axis=1).max()<=1+1e-11
            v = chan@phi
            hit = np.array([np.einsum(u,f,*([row]*r)) for row in chan])
            keep = np.array([np.einsum(u,f2,*([row]*r)) for row in chan])
            assert 0 <= p@(hit-keep)+1e-12 <= r*nu[~G].sum()+1e-10
            diam = max(np.linalg.norm(v[i]-v[j]) for i,j in product(range(m),repeat=2)
                       if groups[i]==groups[j])
            size = np.bincount(groups)
            score = np.maximum(0,np.bincount(groups,weights=keep)/size-r*diam*math.sqrt(B))
            nz += int(score.sum()>0)
            assert (size**r)@score <= q*m/(m*p.min())**r+1e-10
            for k in range(1, 17):
                D = (k+1)**r-k**r
                assert D*(size@score) <= (size**r)@score+n*(D*k-k**r)+1e-10
                tests += 1
    assert nclip>10 and nz>10
    print("LV9–14, arbitrary tensors",tests,"clipped",nclip,"nonzero",nz)


def gram(rng):
    tests = 0
    noncomm = 0
    for m in range(3,30):
        for _ in range(48):
            p = rng.dirichlet(np.full(m,1.5))
            chan = rng.dirichlet(np.full(m,.25),m)
            alpha = rng.dirichlet(np.full(m,.13),m)
            a = p**.5
            d = chan.T*p
            post = d / d.sum(axis=1)[:,None]
            D = (post.T @ d) / np.outer(a,a)
            for rank in [1,min(m,4),m]:
                _,eig = np.linalg.eigh(D)
                proj = eig[:,-rank:]
                assert np.linalg.norm(proj.T @ proj-np.eye(rank))<1e-11
                tests += 1
            joint = alpha.T*p
            W = (joint / joint.sum(axis=1)[:,None]).T @ joint
            G = W/np.outer(a,a)
            noncomm += int(np.linalg.norm(D@G-G@D)>1e-6)
            eye = np.eye(m)
            for x in [G,D]:
                vals = np.linalg.eigvalsh(x)
                assert vals.min()>-1e-10 and vals.max()<1+1e-10
            h = (eye-G)
            loss = np.trace(h@D)
            assert loss**2 <= m*np.trace(h@D@D)+1e-10
            assert abs(np.trace(G-D)-(np.trace(G@(eye-D))-loss))<1e-10
            lhs = ((D-G)**2).sum()+np.trace(D-D@D+G-G@G)
            assert abs(lhs-loss-np.trace(G@(eye-D)))<1e-10
            z = D/a[None,:]
            assert abs(np.trace(h@D@D)-.5*np.einsum('ij,kij->',W,
                              (z[:,:,None]-z[:,None,:])**2))<1e-9
            assert cond(d.T) >= 2*math.log(2)*(1-np.trace(post.T @ d))-1e-11
    assert noncomm>1250
    print("LV15–23, Gram",tests,"noncommuting",noncomm)


def spill(rng):
    tests = 0
    for m in range(4,31):
        for _ in range(30):
            p = rng.dirichlet(np.full(m, 4))
            chan = rng.dirichlet(np.full(9, .1),m)
            k = m//3
            chan[:k] = .97*chan[0]+.03*chan[:k]
            alpha = rng.dirichlet(np.full(m,.5),m)
            joint = alpha.T*p
            W = (joint / joint.sum(axis=1)[:,None]).T @ joint
            Z = W[:,:,None]*chan[:,None,:]
            V = W[:,:,None]*chan[None,:,:]
            V[:k,:,:] = W[:k,:,None]*chan[0]
            er = abs(Z-V).sum()*.5
            h = (np.sqrt(chan)[:,None,:]-np.sqrt(chan)[None,:,:])**2
            ds = h.sum(axis=2)
            ds[:k,:k] = 0
            assert er<=.03+math.sqrt((W*ds).sum())+1e-11
            penalty = entropy(np.array([er,1-er]))+er*math.log(m)
            assert cond(W)-cond(Z)<=entropy(np.array([p[:k].sum(),p[k:].sum()]))+penalty+1e-11
            assert abs(cond(Z)-cond(V))<=penalty+1e-11
            assert entropy(p)-cond(W)>=entropy(p)-cond(Z.sum(axis=1))-(cond(W)-cond(Z))-1e-11
            tests += 1
    print("LV25–29, compressed alphabets",tests)


def exact():
    n = 0
    for r in range(2,9):
        for k in range(1,32):
            D = (1+k)**r-k**r
            for a in range(1,100):
                assert a**r-D*a >= k**r-D*k
                assert k-F(k**r,D) >= k*(1-F(1,r))
                n += 1
    for k in range(256):
        for j in range(256):
            x = F(k,256)
            y = F(j,256)
            assert (x-y)**2+x*(1-x)+y*(1-y)==x*(1-y)+y*(1-x)
            assert 1-x*x-(1-x)**2*y==2*x*(1-x)+(1-x)**2*(1-y)
            n += 1
    print("exact rational cells",n)


if __name__=="__main__":
    rng = np.random.default_rng(17991)
    exact()
    sparse(rng)
    gram(rng)
    spill(rng)
    if '--lean' in sys.argv:
        lean()
    print("Level179 OK. Conditional comparisons only.")
