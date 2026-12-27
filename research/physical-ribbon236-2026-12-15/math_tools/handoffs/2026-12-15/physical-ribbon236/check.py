"""Offline checks of the RIB finite estimates. No production sampling."""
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
    results = re.findall(r"'Ribbon236\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Ribbon236\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 35
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)





from collections import defaultdict

audit = defaultdict(list)


def eq(name, val, right=0, tol=3.e-10):
    e = float(np.max(np.abs(np.asarray(val)-right)))
    assert e < tol, (name, e)
    audit[name].append(e)


def le(name, val, upper, tol=3.e-10):
    eq(name, np.maximum(0., np.asarray(val)-upper), tol=tol)


def prob(rng, n, m):
    A = np.exp(rng.normal(size=(n,m))*1.4)
    return A / A.sum(axis=1, keepdims=True)


def table(rng):
    """F contains the hidden variables. All switch sets at once."""
    sides, m = 5, 4
    p = prob(rng, 1, sides)[0]
    H = np.arange(sides) % 2 == 0
    L = np.asarray([prob(rng, sides, 2) for _ in range(m)])
    X = np.array(list(product(range(2), repeat=m)))
    mask = list(product(range(2), repeat=m))
    cond = np.prod([L[i][:, X[:,i]] for i in range(m)], axis=0)
    law = p[:,None]*cond
    x = law.sum(axis=0)
    factors, costs = [], []
    for i in range(m):
        den = (p@L[i])[X[:,i]]
        ratio = L[i][:, X[:,i]] / den
        factors.append(ratio)
        equal = np.equal(X[:,None,:],X[None,:,:])
        part = np.all(np.delete(equal,i,axis=2),axis=2)@x
        costs.append((x/(den*part)).max())
    tests = np.array(factors)
    for t in mask:
        matches = np.all((X[:,None,:] == X[None,:,:]) | np.logical_not(t),axis=2)
        ref = law@matches
        Q = ref/ref.sum(axis=0)[None,:]*x
        eq('both margins', Q.sum(axis=1), p)
        eq('both margins', Q.sum(axis=0), x)
        for i in range(m):
            if t[i]:
                for bit in (0,1):
                    eq('kept joint', (Q-law)[:,X[:,i]==bit].sum(axis=1))
            else:
                le('switched half moment',(Q*np.sqrt(tests[i])).sum(),math.sqrt(costs[i]))
        for u in (1., 2., 4., 8.):
            fail = np.any((tests > u) != np.asarray(t)[:,None,None], axis=0)
            bound = sum((law[H]*(tests[i]>0)[H]*(tests[i]<=u)[H]).sum() if t[i]
                        else math.sqrt(costs[i]/u) for i in range(m))
            le('joint test', (Q[H]*fail[H]).sum(), bound)


def posterior(rng):
    nf, nx, ny = 7, 5, 4
    p = prob(rng, 1, nf)[0][:,None,None]
    x = prob(rng, nf, nx)[:,:,None]
    y = prob(rng, nf, ny)[:,None,:]
    A = p*x*y
    a = x/A.sum(axis=(0,2),keepdims=True)
    b = y/A.sum(axis=(0,1),keepdims=True)
    w = A.sum(axis=0,keepdims=True)
    r = w/w.sum(axis=2,keepdims=True)/w.sum(axis=1,keepdims=True)
    Q,R = p*a*w, p*b*w
    eq('Bayes alternatives',Q*b/r,A)
    eq('Bayes alternatives',R*a/r,A)
    for u in (1.,1.2,5.,40.,200.):
        for d in (1,3,5,7):
            mass = p[:d].sum()
            eq('marked marginal', Q[:d].sum(), mass)
            for z,L in ((a,Q),(b,R)):
                bad = (A[:d]*(z[:d]<=u*r)).sum()
                le('marked ordering', (L[:d]*(z[:d]<=u*r)).sum(),mass-mass**2/2+bad)
            e,f = [(A[:d]*(z[:d]<=u*r)).sum() for z in (a,b)]
            c = mass-mass**2/2
            le('marked affinity',np.sqrt(Q[:d]*R[:d]).sum(),2*mass/math.sqrt(u)+math.sqrt((c+e)*(c+f)))
        for k in (1.,1.25,2.,5.):
            le('tight upper',np.sqrt(Q*R).sum(),1/math.sqrt(u)+math.sqrt((p*x*(a<=u*k)).sum()+(w*(r>k)).sum()))


def binary(n):
    """Exact longest common prefix probabilities in the tree example."""
    eps = F(1,n)
    c = (1-eps)**2
    probs, overlaps, affs = [], [], []
    for ell in range(n+1):
        base = F(1, 2**(ell+(ell<n)))
        probell = base*(1-c+c*F(2**(ell+1)-2,n))
        probs.append(probell)
        overlaps.append(eps+(1-eps)*F(ell,n))
        # At level i>ell the two elevated atoms are distinct.
        shared = F(ell,n)
        mixed = sum(2**(1-i)*math.sqrt(float(eps)*(1-float(eps)+float(eps)*2.**(-i))) * 2.**(i/2)
                    + (1-2.**(1-i))*float(eps) for i in range(ell+1,n+1))
        affs.append(float(shared)+mixed/n)
        le('tree root hull',float(overlaps[-1]),affs[-1])
        le('tree root hull',affs[-1],float(shared)+2*math.sqrt(eps))
    assert sum(probs) == 1
    if n<=6:
        words = np.arange(2**n)
        p = np.zeros((2**n,2**(n+1)-2))
        pos = 0
        for d in range(1,n+1):
            p[:,pos:pos+2**d] = (float(eps)/2**d + float(1-eps) *
                                 ((words >> (n-d))[:,None]==np.arange(2**d)))/n
            pos+=2**d
        eq('prefix posterior',p.sum(axis=1),1.)
        for a in words:
            for b in words:
                ell = n - int(a^b).bit_length()
                eq('prefix posterior',np.minimum(p[a],p[b]).sum(),float(overlaps[ell]))
                eq('prefix posterior',np.sqrt(p[a]*p[b]).sum(),affs[ell])
    return float(sum(x*y for x,y in zip(probs,overlaps))),sum(float(x)*y for x,y in zip(probs,affs))


def band(rng):
    """Two copies of a binary Markov strip with two ends. Projection after a gap."""
    n = 6
    keys = np.array(list(product(range(2),repeat=n)))
    mats = [prob(rng,2,2) for _ in range(n-1)]
    rho = prob(rng,1,2)[0][keys[:,0]]
    for i,M in enumerate(mats):
        rho *= M[keys[:,i],keys[:,i+1]]
    joint = rho[:,None]*rho
    one = np.ones_like(joint)
    # Width 0 swaps columns 2,3. Width 1 forgets columns 1,4.
    def project(f, holes):
        digits = 1 << np.arange(n)
        use = np.ones(n,dtype=bool)
        use[holes] = False
        a = keys@(use*digits)
        b = keys@(((np.arange(n)==2)|(np.arange(n)==3))*digits)
        idx = a[:,None]*2**n+a
        alt = (a[:,None]-b[:,None]+b)*2**n+(a-b+b[:,None])
        val = np.bincount(idx.ravel(),(joint*f).ravel(),minlength=2**(2*n))
        mass = np.bincount(idx.ravel(),joint.ravel(),minlength=2**(2*n))
        return (val[idx]-val[alt])/(mass[idx]+mass[alt])
    p0 = project(one,[])
    p1 = project(one,[1,4])
    eq('nested sign orbit',project(p1,[]),p1)
    eq('nested sign orbit',project(p0,[1,4]),p1)
    eq('nested sign orbit',project(p1,[1,4]),p1)
    marker = (keys[:,0] == 0)[:,None]
    for h in (marker,one):
        eq('weighted increment',np.sum(joint*h*(p1-p0)**2),
           np.sum(joint*h*((1-p1)**2-(1-p0)**2)))
    left = np.linalg.multi_dot(mats[:2])
    right = np.linalg.multi_dot(mats[3:])
    u,v = keys[:,0],keys[:,5]
    g,h = keys[:,2],keys[:,3]
    a = left[u,g]*right[h,v]
    ratio = ((left[u[:,None],g]*right[h,v[:,None]]) *
             (left[u,g[:,None]]*right[h[:,None],v]))/(a[:,None]*a)
    eq('four wall reading',p1,(1-ratio)/(1+ratio))
    # The signed projection has no common fixed vector with the four colours.
    for j in range(2,9):
        pi = prob(rng,1,j)[0]
        q = 1-j/pi/(1/pi).sum()
        eq('cyclic orbit',q.sum(),0)
        eq('cyclic orbit',q@pi,(q*q)@pi)
        le('cyclic orbit',np.max(np.abs(q)),j-1)

def roots(rng):
    shape = tuple(rng.integers(2,5,size=4))
    margins = [prob(rng,1,s)[0] for s in shape]
    P = np.einsum('i,j,k,l->ijkl',*margins)
    h = rng.random(shape) < rng.random()
    a = P[h].sum()
    for n in (1,3,10,23):
        rb = np.array([np.minimum(1,n*(P*h).sum(axis=tuple(j for j in range(len(shape)) if j!=i))/q)@q
                       for i,q in enumerate(margins)])
        le('projected mark', a, rb.prod()+len(rb)/(4*n))
        nu = rng.random(len(rb))
        for r in range(2,9):
            z = 1-(1-nu)**(1/r)
            le('root deficit',np.maximum(rb-z,0)**r,np.maximum(1-(1-rb)**r-nu,0))
            le('truncated product',a, z.prod()+len(rb)/(4*n)+np.maximum(rb-z,0).sum())
            aa = min(a,z.prod())
            le('total inverse',4*aa*((1-z)**2).sum(),1-aa)
            le('log budget',aa*(1-z).sum(),-aa*math.log(max(aa,1.e-150)))


def halfreturn(rng):
    """Explicit i.i.d. half tables and quadrature independent of the formulas for J."""
    p = prob(rng, 1, 3)[0]
    ch = prob(rng, 3, 4)
    base = p@ch
    X,W = np.polynomial.legendre.leggauss(72)
    def batch(n):
        words = np.asarray(list(product(range(len(p)),repeat=n)))
        weight = p[words].prod(axis=1)
        means = ch[words].mean(axis=1)
        return weight,means,weight@((means*np.log(means/base)).sum(axis=1))
    for n in (1,2,3):
        weight,U,jn = batch(n)
        j2n = batch(2*n)[2]
        delta = (U[:,None,:]-U[None,:,:])**2
        integral = 0.
        for y,z in zip(X,W):
            u = (1+y)/4
            r = np.sum(delta/(u*U[:,None,:]+(1-u)*U[None,:,:]),axis=2)
            integral += (z*u/4)*(weight@r@weight)
        eq('half return quadrature',integral,jn-j2n,3.e-8)
        le('batch tail',jn,(p[:,None]*ch*np.log1p(ch/(n*base))).sum())


if __name__ == '__main__':
    if '--lean' in sys.argv:
        lean()
    rng = np.random.default_rng(236073)
    for it in range(120):
        table(rng)
        posterior(rng)
        roots(rng)
        if it<36:
            band(rng)
        if it<18:
            halfreturn(rng)
    for n in (2,3,4,5,6,16,32,64,128,256,512):
        x,y = binary(n)
        if n==512:
            assert .5 < x <= y < .502
            print('depth 512, posterior overlap and affinity',x,y)
    for k,row in sorted(audit.items()):
        print(f'{k:30s} {len(row):7d} {max(row):9.3g}')
    print('RIB finite comparisons',sum(map(len,audit.values())),'max error',
          max(map(max,audit.values())))
