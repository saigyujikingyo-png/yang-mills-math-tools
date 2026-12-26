"""Independent deterministic finite checks for JM. No Wilson sampling."""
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
    results = re.findall(r"'Joint204\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Joint204\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 29
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def common():
    path = Path(__file__).resolve().parent
    doc = (path / 'README.md').read_text()
    tags = [int(i) for i in re.findall(r'\\tag\{JM(\d+)\}',doc)]
    assert tags == list(range(1,27)), tags
    for md in path.glob("*.md"):
        for link in re.findall(r'\]\(([^)]+\.md)\)', md.read_text()):
            if '://' not in link:
                assert (path/link).exists(), link


def exact():
    n = 0
    for b in range(1,13):
        for a in range(1,b+1):
            h = F(a,b)
            t = F(1)
            for k in range(1,130):
                t *= (1-h)
                assert (1+k*h)*t <= 1
                assert k*t*t <= 1/(2*h)
                n += 1
    for q in range(1,95):
        for k in range(1,q+1):
            # f=parity of k coordinates, D_i=q/k f on its support
            m=F(q,k)
            assert 1==k*m/q
            assert sum(F(1 if i<k else 0)*m*m/q for i in range(q))==m
            assert k*F(1,q)==1/m
            n += 1
    return n


def coverage(rng):
    """WN48 with noncommuting positive contractions and shared array."""
    n = 0
    for d, steps in product((3,4,7,10),(1,2,3,7,17)):
        for _ in range(12):
            a = rng.normal(size=(d,5))
            b = a.copy()
            paid = 0.
            for _ in range(steps):
                u = np.linalg.qr(rng.normal(size=(d,d)))[0]
                v = rng.uniform(size=d)**2
                P = (u*v)@u.T
                paid += np.sum(a*(a-P@a))
                b = P@b
            assert np.sum(a*(a-b)) <= 2*paid+1.e-8
            n += 1
    return n


def mixture(rng):
    """Same hidden root and adaptive query. Normalize by the selected output mass."""
    n = 0
    for m,k in product((3,6,9), (1,2,4)):
        for _ in range(30):
            u = rng.dirichlet(np.ones(m),size=k)
            p = rng.dirichlet(np.ones(k))
            v = rng.dirichlet(np.ones(5),size=k)
            coin = rng.dirichlet(np.ones(m),size=m)
            joint = np.einsum('j,ja,jb,ar->rb',p,u,v,coin)
            loss = np.abs(joint-joint.sum(1)[:,None]/5).sum()
            assert loss <= np.sum(p[:,None]*np.abs(v-.2))+1.e-9
            close(joint.sum(0),p@v)
            n+=1
    return n


def tensor(mats):
    z = np.ones((1,1))
    for m in mats:
        z = np.kron(z,m)
    return z


def product_test(rng,q,rep):
    """Binary finite counterpart. Quadrature is exhaustive on the conditional fibres.

    E identifies one of several product laws. Z is a function on the joint sheet,
    Y of E. Use the two-point finite difference and its genuine weighted adjoints
    on the full and marginal spaces. C is the exact change of divergence.
    """
    d0, d, r, scale = 2**q, 3, 4, 2.+rep
    T = 1.+0.25*rep
    N = 17.+rep
    s = scale/N
    x = np.array(list(product((0,1),repeat=q)))
    outer = rng.dirichlet(np.ones(r))
    tilt = rng.uniform(.06,.94,size=(r,q))
    mu = np.prod(np.where(x[None,:,:],tilt[:,None,:],1-tilt[:,None,:]),axis=2)
    law = outer[:,None]*mu
    pi = law.sum(0)
    def ip(a,b):
        return np.sum(law[...,None]*a*b)
    def norm(a):
        return ip(a,a)
    y = rng.normal(size=(r,1,d))
    z = rng.normal(size=(d0,d))
    b = (law.T/ pi[:,None]) @ y[:,0,:]
    f = (z-y)*math.sqrt(N/T)
    e = norm(f)
    eye = np.eye(d0)
    D = []
    C = []
    eta = 0.
    for i in range(q):
        j = np.arange(d0) ^ (1 << (q-i-1))
        der = (2*x[:,i,None]-1)*(eye-eye[j])
        adj = (der.T*pi[None,:]) /pi[:,None]
        full = (der.T[None,:,:]*mu[:,None,:])/mu[:,:,None]
        p = np.linalg.solve(eye+scale*adj@der,b)
        a = math.sqrt(scale)*der@p
        eta += np.sum(pi[:,None]*b*(b-p))/q
        dx = full@a
        close((dx*law[...,None]).sum(0)/pi[:,None],adj@a)
        close((b-p)/math.sqrt(scale),adj@a)
        # Conditional integration of the i-th bit is exactly zero.
        close(mu[...,None]*dx+(mu[...,None]*dx)[:,j,:],0.)
        C.append((adj@a)-dx)
        D.append(dx)
    dbar = np.mean(D,axis=0)
    cbar = np.mean(C,axis=0)
    M = np.mean([norm(a) for a in D])
    close(eta,math.sqrt(scale)*ip(b-y,dbar))
    err = abs(eta-math.sqrt(s*T)*ip(f,dbar))
    assert err <= math.sqrt(norm(z-y))+1.e-9
    assert norm(cbar) <= norm(dbar)+1.e-9
    coeff = lambda p:np.array([[math.sqrt(1-p),math.sqrt(p)],
                               [-math.sqrt(p),math.sqrt(1-p)]])
    basis = np.array([tensor([coeff(p) for p in row]) for row in tilt])
    wt = np.sqrt(law[...,None])
    met = lambda f:basis @ (wt*f)
    F0, D0, C0 = met(f),met(dbar),met(cbar)
    di = np.stack([met(a) for a in D])
    ms = np.mean(np.sum(di**2,axis=(1,3)),axis=0)
    k = x.sum(1)
    ds = np.sum(D0**2,axis=(0,2))
    assert np.all(ds<=ms*k/q+1.e-9)
    close(ms.sum(),M)
    close((F0*D0).sum(),ip(f,dbar))
    A = []
    scalar=[]
    for h in (.0001,.07,.21,.5,.88,1.):
        upd = np.array([tensor([(1-h)*np.eye(2)+h*np.array([[1-p,p]]*2)
                               for p in row]) for row in tilt])
        res = (1-h)**k
        close(met(upd@dbar),D0*res[:,None])
        a = math.sqrt(s*T)*ip(f,upd@dbar)
        A.append(a)
        scalar.append(res)
        assert a*a <= s*e*T*M/(2*q*h)+1.e-9
        # Compute a separate paired expectation; both quantities must be updated.
        paired = 0.
        for l in range(r):
            cross = ((z[:,None,:]-z[None,:,:]) *
                     (cbar[l,:,None,:]-cbar[l,None,:,:])).sum(-1)
            paired += np.sum(law[l,:,None]*upd[l]*cross)
        close(paired,2*ip(z-y,cbar-upd@cbar))
        assert abs(eta+.5*math.sqrt(scale)*paired) <= (
            2*math.sqrt(norm(z-y))+math.sqrt(s*e*T*M/(2*q*h))+1.e-8)
        close(np.sum(F0*C0*(1-res)[:,None]),.5*math.sqrt(N/T)*paired)
    for _ in range(12):
        w = rng.normal(size=len(A))
        assert (w@A)**2 <= s*e*T*M/q*np.max(k*(w@scalar)**2)+1.e-9
    return 6,12

def low_precision(rng):
    """Gaussian reference, with correlations retained and coefficients adapting to U."""
    n = 0
    for q, r, v in product((2,3,4,6,11), (1,2,7), (.0003,.02,.4,2.)):
        for _ in range(9):
            amp = rng.normal(size=(q,r))
            S = amp@amp.T
            a = rng.normal(size=(4,q))
            a /= 2*q*np.linalg.norm(a,axis=0,keepdims=True)
            e = np.trace(a@np.linalg.solve(np.eye(q)+v*S,S)@a.T)
            assert e <= 1/(4*q*v)+1.e-8
            assert e >= -1.e-8
            n+=1
    return n


def audit():
    common()
    rng = np.random.default_rng(204191)
    qv = [product_test(rng,q,rep) for q in range(2,7) for rep in range(10)]
    print('JM1-26 exact scalars',exact(), 'noncommuting',coverage(rng),
          'coupled mixtures',mixture(rng),'conditional product laws',len(qv),
          'resampling, signed filters',np.sum(qv,axis=0).tolist(),
          'joint covariance',low_precision(rng))


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    audit()
    if sys.argv[1:]:
        lean()
