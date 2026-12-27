"""Offline checks of the WLV finite estimates. No production sampling."""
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
    results = re.findall(r"'Walls233\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Walls233\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 36
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



res = []
def eq(x, y, tol=2.e-11):
    a = np.max(np.abs(np.array(x, dtype=float)-np.array(y, dtype=float)))
    res.append(a)
    assert a < tol, (a,x,y)

def circle(seed):
    """Two independent binary 8-cycles, unbalanced nonstationary positive edges.
    The common report is fixed. All 65536 states are retained."""
    rng = np.random.default_rng(seed)
    edges = rng.uniform(.18,2.0,(8,2,2))
    edges[:,[0,1],[0,1]] += .7
    bits = np.arange(65536)
    b = (bits[None,:]>>np.arange(16)[:,None])&1
    rho = np.ones(len(bits))
    for r in (0,8):
        for i, a in enumerate(edges):
            rho *= a[b[r+i],b[r+(i+1)%8]]
    rho /= rho.sum()
    perm = bits.copy()
    for j in range(2,6):
        change = b[j]^b[j+8]
        perm ^= (change << j) + (change << (8+j))
    assert (bits == perm[perm]).all()
    def cond(f, hide):
        mask = 65535 - sum((1<<i) for i in hide)
        idx = bits & mask
        return np.bincount(idx, rho*f)[idx]/np.bincount(idx,rho)[idx]
    def odd(f, hide):
        g = cond(f,hide)
        r = cond(rho[perm]/rho,hide)
        return (g-r*g[perm])/(1+r)
    one = np.ones(len(bits))
    H = (b[0] > 0).astype(float)
    Hu = np.maximum(H,b[8])
    masks = ([], [2,6,10,14], [j for j in range(16) if j%4])
    proj = lambda f,j: odd(f,masks[j])
    q = [proj(one,j) for j in range(3)]
    f = np.cos(bits)
    for j in range(3):
        Q = proj(f,j)
        eq(Q,-Q[perm])
        eq(Q,proj(Q,j))
        eq(rho@Q,rho@(q[j]*f))
        eq(q[j],1-2*(1-q[j])/2)
        for l in range(j+1):
            eq(proj(Q,l),Q)
            eq(proj(proj(f,l),j),Q)
    for M in (H,Hu,1-H,one,cond(H,[0])):
        for l in range(3):
            for j in range(l+1):
                if M is not H and M is not Hu and l==2 and not ((M == 1-H).all() or (M==1).all()):
                    continue
                eq(proj(M,j),M*q[j])
                eq(rho@((M*(q[j]-q[l]))**2),
                    rho@((M*(1-q[l]))**2-(M*(1-q[j]))**2))
    for j in (1,2):
        for M in (H,Hu):
            eq(rho@(M*(1-q[j])**2), rho@(M*(1-q[j])))
            eq(rho@(M*(1-q[j])**2), rho@(M*(1-q[j]**2)))
    # Direct boundary comparison, no averaging over the selected pair.
    seg = [edges[i]@edges[i+1] for i in (1,5)]
    def cross(w,lay):
        return math.prod((w[b[lay+8*i],b[lay+2+8*(1-i)]] /
                          w[b[lay+8*i],b[lay+2+8*i]]) for i in (0,1))
    rr = cross(seg[0],1)*cross(seg[1],5)
    eq(q[1],(1-rr)/(1+rr))
    # WLV26 integrating all four subarcs gives the same probability.
    arcs = [edges[i] @ edges[(i+1)%8] for i in (1,3,5,7)]
    def wallpair(l,r):
        x=[b[1+8*l],b[3+8*r],b[5+8*r],b[7+8*l]]
        return math.prod(A[x[i],x[(i+1)%4]] for i,A in enumerate(arcs))
    eq(rr,wallpair(0,1)*wallpair(1,0)/(wallpair(0,0)*wallpair(1,1)))
    for j in range(4):
        ms = [cond(H,[(8+e)%8 for e in range(1-l,l)]) for l in range(1,5)]
        eq(sum(rho@((a-c)**2) for a,c in zip(ms[:j],ms[1:])),rho@((ms[0]-ms[j])**2))
    pi = np.bincount(2*b[0]+b[4],rho).reshape(2,2)
    joint = np.log(pi/np.outer(pi.sum(1),pi.sum(0)))
    for t in (-.1,0,.1,.5,1.):
        fp = rho@((joint[b[0],b[4]]<=t)*H)
        alt = rho@(joint[b[0],b[12]]>t)
        assert alt <= math.exp(-t)+1.e-12
        assert rho@(H*(1-q[2])**2)<=2*fp+2*math.exp(-t)+1.e-12
    # Colour and sign steps at several times.
    def step(f):
        return (proj(f,1)+sum(cond(f,list(range(i,16,4))) for i in range(4)))/5.
    y=one
    for d in range(8):
        eq(rho@(y*step(y)),rho@((step(y))*y))
        assert rho@((y-step(y))*y) >= -2.e-12
        assert rho@((y-step(y))*y) <= rho@(one-step(one))+2.e-12
        y=step(y)
    return len(bits)

def displaced():
    """Exact worst multiplicities on deterministic and report-chosen groups."""
    sizes=0
    for h in range(4,33):
        k=6*h
        for s in range(1,h//4+1):
            prediction = [(-i%(4*k),i) for i in range(h,2*h+2*s)]
            exchange = [(k+j,k-j,3*k+j,3*k-j) for j in range(k-4*h,k-3*h+2*s)]
            entries = prediction+exchange
            allx = [i for block in entries for i in block]
            assert len(set(allx)) == len(allx)
            for L in (prediction,exchange):
                for first in range(h):
                    # all possible gaps of the first unhit successor
                    for gap in range(1,s+1):
                        x = {L[first+i][(first+i)%len(L[0])] for i in range(gap)}
                        assert min(d for d in range(1,s+1)
                                   if x.isdisjoint(L[first+d]))==gap
                        assert sum(x.isdisjoint(L[first+d]) for d in range(1,2*s+1))>=s+1
                        sizes+=1
            coef = [0]*(h+2*s)
            for i in range(h):
                for d in range(1,2*s+1):
                    for j in range(i,i+d):
                        coef[j]+=1
            assert max(coef) == s*(2*s+1)<2*s*(s+1)
    return sizes

def schedule():
    """WLV19 by enumeration, preserving a nonuniform common distribution."""
    checks=0
    rng=np.random.default_rng(937)
    for _ in range(12):
        p=rng.uniform(.1,1.,3)
        p/=p.sum()
        f=rng.normal(size=3)
        mats=[]
        vals=[]
        rhs=0.
        order=np.array(list(product(range(3),repeat=6)),dtype=int).T
        weights=p[order[0]].copy()
        diff=0.
        for j in range(5):
            a=rng.uniform(.1,1.,(3,4))
            a/=a.sum(1,keepdims=True)
            a=a@((p[:,None]*a).T/(p@a)[:,None])
            a=(1-(j+1)/7)*np.eye(3)+(j+1)*a/7
            eq(a.sum(1),np.ones(3))
            eq(p[:,None]*a,(p[:,None]*a).T)
            g=np.linalg.solve(np.eye(3)+a,f)
            ag=a@g
            x,y=order[j],order[j+1]
            weights*=a[x,y]
            diff=diff+(g[y]-ag[x])-(g[x]-ag[y])
            eq(diff,f[y]-f[order[0]])
            c=p@(f*(g-ag))
            eq(c,np.sum(p[:,None]*a*(g[None,:]-ag[:,None])**2))
            rhs+=c
        eq(weights.sum(),1.)
        assert weights@np.max((f[order]-f[order[0]])**2,axis=0)<=40*rhs
        checks+=order.shape[1]
    return checks

def posterior():
    """Positive two-point weight estimators and the exact tilted proposal."""
    def table(n,p,x):
        lo,hi=1-x,1+x*(1-p)/p
        for k in range(n+1):
            m=F(math.comb(n,k))*p**k*(1-p)**(n-k)
            yield m,((n-k)*lo+k*hi)/n
    def layouts(n,P):
        for a,b in product(table(n,*P[0]),table(n,*P[1])):
            yield a[0]*b[0],a[1]*b[1]
    passes=0
    for n in (1,2,3,5):
        for i in (1,3,9):
            data=[(F(1,1+i+d),F(2+d,7)) for d in range(4)]
            l=[list(layouts(n,data[:2])),list(layouts(n,data[2:]))]
            assert all(sum(p*u for p,u in a)==1 for a in l)
            for t in (F(1,100),F(1,5),F(1,2),F(2,3),F(49,50)):
                V=0
                pair=[[F(),F()] for j in range(2)]
                for ((a,u),(b,v)) in product(*l):
                    s=t*u+(1-t)*v
                    ss=t*u/s
                    V+=a*b*s*(ss-t)**2
                    for j,h in enumerate((t*u,(1-t)*v)):
                        pair[j][0]+=a*b*h*ss
                        pair[j][1]+=a*b*h*(1-ss)
                    passes+=1
                assert pair==[[t*t+V,t*(1-t)-V],[t*(1-t)-V,(1-t)**2+V]]
                assert F()<=V<t*(1-t)
                cost=sum((t if j<2 else 1-t)*x*x*(1-p)/p for j,(p,x) in enumerate(data))
                assert V<=cost/n
                diff=sum(abs(pair[j][k]-u*v) for j,u in enumerate([t,1-t])
                         for k,v in enumerate([t,1-t]))/2
                assert diff==2*V
    assert (F(1,1)/(1+F(1,2))+F(1,1)/(1+F(3,2)))/2 == F(8,15)
    return passes

def variational():
    """WLV23 on a signed graph and an exact divergence representation."""
    rng=np.random.default_rng(233)
    count=0
    for n,k in product(range(2,9),range(9)):
        p=rng.uniform(.1,1.,2*n)
        p/=p.sum()
        d=np.eye(2*n)-np.roll(np.eye(2*n),1,axis=1)
        d*=rng.uniform(.1,1.5,2*n)[:,None]
        test=np.vstack([np.eye(n),-np.eye(n)])
        grad=d@test
        rhs=test.T@p
        x=np.linalg.solve(grad.T@grad,rhs)
        V=grad@x
        eq(grad.T@V,rhs)
        eq((p@(test@x))**2/(V@V),V@V)
        z=1-(d.T@V)/p
        eq(test.T@(p*z),np.zeros(n))
        v=test@rng.uniform(-1.,1.,n)
        for _ in range(10):
            g=V+rng.normal(size=2*n)
            assert p@v <= np.linalg.norm(d@v)*np.linalg.norm(g)+p@abs(1-(d.T@g)/p-z)+1e-12
            count+=1
    return count

def main():
    states=sum(circle(i) for i in range(1,10))
    gaps=displaced()
    words=schedule()
    votes=posterior()
    dual=variational()
    if '--lean' in sys.argv:
        lean()
    print('WLV OK',states,'marked orbit states',gaps,'shift checks',words,'schedule paths',
          votes,'tilted vote integrands',dual,'dual tests',f'max error {max(res):.3g}')

if __name__=='__main__':
    main()
