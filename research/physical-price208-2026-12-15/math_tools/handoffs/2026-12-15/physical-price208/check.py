"""Independent deterministic finite checks for PR. No Wilson sampling."""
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
    results = re.findall(r"'Price208\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Price208\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 35
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def prob(a):
    return a/a.sum()


def cross(d):
    N,M = d.shape
    x,y = np.indices((N,M))
    x,y = x.ravel(),y.ravel()
    c = d[x[:,None],y[None,:]]
    return c*c.T/np.outer(d.ravel(),d.ravel())


def certificate(d,p):
    mu,nu = p.sum(1), p.sum(0)
    B = np.log(d)
    F = B - (B@nu)[:,None]-(mu@B)[None,:]+mu@B@nu
    base = np.outer(mu,nu)
    A = np.sqrt(base)*F
    U,s,V = np.linalg.svd(A,full_matrices=False)
    u = U/np.sqrt(mu[:,None])
    v = V.T/np.sqrt(nu[:,None])
    w = ((u[:,None,:]+v[None,:,:])*np.sqrt(s)/2).reshape(p.size,-1)
    logc = np.sum(np.log1p(4*s)/4 - np.log1p(2*s)/2 - w*w/(1+2*s),axis=1)
    c = np.exp(logc)
    gram = np.exp(-np.sum((w[:,None,:]-w[None,:,:])**2,axis=2))
    W = cross(d)
    assert (np.log(gram) <= np.log(W)+1.e-8).all()
    assert np.linalg.eigvalsh(gram-np.outer(c,c))[0] > -1.e-8
    phi = np.log1p(2*s)-.5*np.log1p(4*s)+2*s/(1+2*s)
    assert -2*p.ravel()@logc <= phi.sum()+1.e-7
    close((u*s)@v.T,F)
    return c.reshape(p.shape), gram, phi.sum()


def audits(rng):
    groups = 0
    logcost = 0
    for j in range(500):
        d,e,f,g = rng.integers(2,6,4)
        F = np.exp(rng.normal(0,1,(d,e)))
        G = np.exp(rng.normal(0,1,(e,f)))
        J = F@G
        M = np.exp(rng.normal(0,.9,(d,f)))
        H = J+M
        x,y = rng.normal(size=d), rng.normal(size=f)
        p = prob(J*np.exp(x[:,None]+y[None,:]))
        a = np.outer(p.sum(1),p.sum(0))
        K = p/a
        W = cross(J)
        close(cross(p),W)
        gg = rng.normal(0,1,p.shape)
        lhs = (np.abs(gg)*p).ravel()
        val = lhs@W@lhs
        close(val,np.sum(np.abs(gg)*(p@np.abs(gg).T@p)))
        assert val <= np.sum(gg**2*a)+1.e-10
        cond = F[:,:,None]*G[None,:,:]/J[:,None,:]
        close(cond.sum(1),np.ones((d,f)))
        wf = cross(F).reshape(d,e,d,e)
        wg = cross(G).reshape(e,f,e,f)
        close(np.einsum("abc,def,abde->acdf",cond,cond,wf),W.reshape(d,f,d,f))
        close(np.einsum("abc,def,bcef->acdf",cond,cond,wg),W.reshape(d,f,d,f))
        root = np.sqrt(cond).transpose(0,2,1).reshape(-1,e)
        sf = (root@root.T)**2
        assert np.max(sf-W)<1.e-7
        assert np.linalg.eigvalsh(sf)[0] > -1.e-8
        c,gram,cost = certificate(J,p)
        check = np.sum(c**2*K*p)
        assert check <= 1+1.e-7
        assert (p*np.log(K)).sum() <= cost+1.e-8
        h = H/J
        fu = (p*h).sum(1)/p.sum(1)
        fv = (p*h).sum(0)/p.sum(0)
        hp = prob(H*np.exp(x[:,None]+y[None,:]))
        close(K*h*np.sum(p*h)/np.outer(fu,fv),
              hp/np.outer(hp.sum(1),hp.sum(0)))
        c2,g2,cost2 = certificate(H,prob(np.exp(rng.normal(0,.8,(d,f)))))
        assert np.sum(p*K*h**2*c2**2/np.outer(fu,fv)) <= 1+1.e-8
        assert np.sum(p*(K*c2**2)**(1/3)) <= np.sum(p*h)**(2/3)+1.e-8
        if j%5==0:
            B = rng.uniform(.1,2,(2,2))
            D = np.kron(J,B)
            pp = prob(D*np.exp(rng.normal(size=(2*d,1))+rng.normal(size=(1,2*f))))
            z,m,Wb = certificate(B,prob(B))
            assert np.sum(pp**2*np.kron(c,z)**2/np.outer(pp.sum(1),pp.sum(0)))<1+1.e-7
            # Reorder the tensor factor and entry-coordinate indices.
            WF = cross(D).reshape(d,2,f,2,d,2,f,2)
            close(WF.transpose(0,2,1,3,4,6,5,7).reshape(4*d*f,4*d*f),
                  np.kron(W,cross(B)))
            groups += 1
        # Differentiation on the finite state spaces and truncated trace bound.
        U,V = np.linalg.qr(rng.normal(size=(d,d)))[0],np.linalg.qr(rng.normal(size=(f,f)))[0]
        xx,yy = np.sort(rng.uniform(.01,8,d)),np.sort(rng.uniform(.01,8,f))
        qc = U.T@(np.log(J)*np.sqrt(a))@V
        L = qc*np.sqrt(np.outer(xx,yy))
        s0 = np.linalg.svd(qc,compute_uv=False)
        for r in range(d):
            for t in range(f):
                zt = np.linalg.svd(L[r:,t:],compute_uv=False).sum()/np.sqrt(xx[r]*yy[t])
                assert s0[r+t:].sum() <= zt+1.e-8
                logcost += 1
    print("PR1–30 biased edges, coupled products, compressed trace bounds",500,groups,logcost)


def exact():
    count = 0
    # Exact analytic primal and dual witnesses on all diagonal pairs and products.
    for n,a,t,b in product(range(1,11),range(1,11),range(1,8),range(1,7)):
        z = F(n*a*a,a*a+n-1)
        w = F(t*b*b,b*b+t-1)
        def gram(v,h):
            s = F(v*h*h,h*h+v-1)
            e = F(1,h*h)
            return (s*(1+(v-1)*e),s*(1-e))
        s1,s2 = gram(n,a)
        t1,t2 = gram(t,b)
        assert s1==n and t1==t and min(s2,t2)>=0
        assert (s1*t1-n*t)==0 and min(s2*t1,t2*s1,t2*s2)>=0
        norm = F(n)+F(n*(n-1),a*a)
        norm2 = F(t)+F(t*(t-1),b*b)
        assert F((n*t)**2,1)/(norm*norm2)==z*w
        count += 1
    # Exact PR13 on nonsymmetric rectangular integer tables, including all four corners.
    pieces=0
    for k in range(1,27):
        f = [[1+(i+3*l+k+i*k*l)%13 for l in range(4)] for i in range(3)]
        g = [[1+(i*l+2*i+k*l+7)%11 for l in range(3)] for i in range(4)]
        D = [[sum(f[x][a]*g[a][y] for a in range(4)) for y in range(3)] for x in range(3)]
        for x,y,u,v in product(range(3),repeat=4):
            left = right = 0
            for a,b in product(range(4),repeat=2):
                w = F(f[x][a]*g[a][y]*f[u][b]*g[b][v],D[x][y]*D[u][v])
                left += w*F(f[x][b]*f[u][a],f[x][a]*f[u][b])
                right += w*F(g[a][v]*g[b][y],g[a][y]*g[b][v])
            assert left == right == F(D[x][v]*D[u][y],D[x][y]*D[u][v])
            pieces += 1
    print("PR2–4,13,31 rational products and bridge entries",count,pieces)


def gaussian(rng):
    cases = hess = 0
    for n,j,b in product(range(1,13),range(2,11),range(1,11)):
        if b>=j:
            continue
        a = 1/j
        p = math.hypot(float(rng.uniform(0.,1.0)),2/a*math.sin(math.pi*b/(2*j)))
        theta = 2*math.asinh(a*p/2)
        c = math.sinh(theta)/a
        vec = np.full(n+1,2/a+a*p*p)
        vec[[0,-1]] *= .5
        z = np.diag(-np.ones(n)/a,k=1)
        Q = z+z.T+np.diag(vec)
        C0 = np.linalg.inv(Q)
        H = C0[[0,-1],:][:,[0,-1]]
        analytic = c*np.array([[1/math.tanh(n*theta),-1/math.sinh(n*theta)],
                               [-1/math.sinh(n*theta),1/math.tanh(n*theta)]])
        close(np.linalg.inv(H),analytic)
        close(H[1,1],1/math.tanh(n*theta)/c)
        bound = 1/math.tanh(n*theta)/math.sinh(n*theta)
        R = rng.normal(size=(n+1,4))
        assert max(np.diag(np.linalg.inv(Q+R@R.T))[[0,-1]])*c/math.sinh(n*theta) <= bound+1.e-9
        cases+=1
    for n in range(2,32):
        a,b,c,d=rng.normal(0,.7,(4,n))
        w=prob(np.exp(c))
        rhs = w@d+w@(a*b)-(w@a)*(w@b)
        def lg(x,y):
            return np.log(np.sum(np.exp(c+x*a+y*b+x*y*d)))
        for step in (.0005,.0002):
            v = sum(x*y*lg(x*step,y*step) for x,y in product((-1,1),repeat=2))
            close(v/(4*step**2),rhs,2.e-6)
            hess+=1
    print("PR34–36 positive Gaussian Schur complements, Hessian differences",cases,hess)


def main():
    d = Path(__file__).resolve().parent
    s = (d/'README.md').read_text()
    refs = re.findall(r'\]\(([^)]+)\)',s)
    assert all((d/f).is_file() for f in refs),refs
    assert list(map(int,re.findall(r'\\tag\{PR(\d+)\}',s)))==list(range(1,37))
    rng = np.random.default_rng(208137)
    exact()
    audits(rng)
    gaussian(rng)
    if '--lean' in sys.argv:
        lean()

if __name__=='__main__':
    main()
