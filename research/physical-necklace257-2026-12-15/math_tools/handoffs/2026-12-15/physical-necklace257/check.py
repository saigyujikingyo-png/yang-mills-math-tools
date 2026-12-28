"""Offline checks of the NCK finite estimates. No production sampling."""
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
    results = re.findall(r"'Necklace257\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Necklace257\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 41
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)











def units(n, rng):
    z = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
    return np.linalg.qr(z)[0]


def spectral():
    """Finite compression, mirrored readout and two-sided reductions."""
    rng=np.random.default_rng(257)
    ntest=0
    cross=0
    for sectors in range(2,6):
        for width in (2,3,4):
            p=width*sectors
            T=units(p,rng)
            h=[]
            for i in range(sectors):
                h.append(T[:,i*width])
            vals=np.tile(np.arange(width,0,-1)/width,sectors)
            power=lambda a: (T*vals**a)@T.conj().T
            projs=[(T*(abs(vals-v)<1e-8))@T.conj().T for v in sorted(set(vals))]
            Q=projs[-1]
            def lift(g):
                return T@np.kron(np.eye(sectors),g)@T.conj().T
            obs=[lift(units(width,rng)) for _ in range(5)]
            E=[T[:,i*width:(i+1)*width]@T[:,i*width:(i+1)*width].conj().T
               for i in range(sectors)]
            for i,j in product(range(sectors),repeat=2):
                e,f=E[i],E[j] if i!=j else np.eye(p)-E[j]
                for g in obs:
                    for a in (.13,.5,1.,3.):
                        L=power(2)@g.conj().T@power(a)@f@power(a)@g@power(2)
                        k=np.trace(L@Q@e@Q)
                        actual=np.linalg.norm(f@power(a)@g@h[i])**2
                        assert abs(k-actual)<1e-11 and abs(k)<1e-11
                        ntest+=1
                if i==j: continue
                A=units(p,rng);B=units(p,rng)
                def split(y):
                    z=T.conj().T@y
                    return A@np.diag(z)@B.conj().T
                for _ in range(15):
                    def chain(x):
                        for g in obs:
                            x=projs[rng.integers(width)]@g@x
                        return x
                    u=chain(h[i]); v=chain(h[j])
                    assert np.linalg.norm(E[j]@u)<1.e-12
                    a,b=split(u),split(v)
                    for M in (a@b.conj().T,a.conj().T@b):
                        assert np.linalg.svd(M,compute_uv=False).sum()<1e-12
                        cross+=1
            gram=np.stack([P@obs[0]@h[i] for i in range(sectors) for P in projs])
            assert np.linalg.matrix_rank(gram,tol=1e-10)==p
            # A reduction is a mixture with squared moduli, even for complex bases.
            U=units(sectors,rng)
            for i in range(sectors):
                v=np.stack(h,axis=-1)@U[i].conj()
                lhs=split(v)@split(v).conj().T
                rhs=sum(abs(U[i,j])**2*split(w)@split(w).conj().T
                        for j,w in enumerate(h))
                assert np.linalg.norm(lhs-rhs)<1.e-11
    # A projection that works only at the top need not work after an insertion.
    # The crossing continuation is substantive.
    g=np.array([[0.,1.],[1.,0.]])
    F=np.diag([0.,1.]);Q=np.eye(2)-F
    X=np.diag([1.,.5])
    assert np.trace(F@X@g@g@X@Q)==0
    assert np.trace(g@X@F@X@g@Q)==.25
    return ntest,cross

def conditional():
    """NCK14-17 on exact marginal limits and arbitrary reference laws."""
    rng=np.random.default_rng(11257)
    count=0
    for s in (1,2,4):
        for a in (2,5,13):
            for b in (3,7,11):
                for _ in range(10):
                    p=rng.uniform(size=(2,s,a,b))**5
                    p/=p.sum((1,2,3),keepdims=True)
                    edge=p.sum(-1)
                    prob=p/edge[...,None]
                    psi=rng.uniform(size=(2,s,1,b))**4
                    psi/=psi.sum(-1,keepdims=True)
                    v=(np.sqrt(p)*np.sqrt(psi)).sum(-1)
                    for level in (.5,1.,2.,9.,100.):
                        hit=(prob<=level*psi)
                        low=(prob*hit).sum(-1)
                        assert (v*np.sqrt(level)+1e-14>=np.sqrt(edge)*low).all()
                        E=np.clip(rng.uniform(size=(s,a)),0,1)
                        allowed=((E*v[0])*v[1]+((1-E)*v[0])*v[1]).sum()
                        value=np.sum(np.sqrt(edge.prod(0))*low.prod(0))
                        assert value<=level*allowed+1e-13
                        ix=low.argmax(axis=0)
                        loss=(low[0]*(ix!=0)+low[1]*(ix!=1))
                        assert (loss**2<=low.prod(0)+1e-14).all()
                        count+=1
    # Same observed marginal. State 0 has B=0. State 1 has B=A on 1..n.
    for n in (2,3,5,13,31,127,512):
        p=np.zeros((n,n+1));r=np.zeros_like(p)
        p[:,0]=1/n
        r[:,1:]=np.eye(n)/n
        assert np.allclose(p.sum(1),r.sum(1))
        assert np.isclose(np.linalg.norm(np.sqrt(p).T@np.sqrt(r)),1/np.sqrt(n))
        def info(q):
            ind=q.sum(1)[:,None]*q.sum(0)
            return (q[q>0]/ind[q>0])
        assert np.allclose(info(p),1) and np.allclose(info(r),n)
        # One cannot add the count of a single pair twice.
        assert np.allclose(info(.5*(p+r)),np.tile([1.,n],n))
    return count


def characters():
    # Exact vector modes on a unit circle using i^k, with repeated residues.
    t=0
    for q in (1,2,3,4,5):
        for a in product(range(4),repeat=q):
            for h in (1,2,4,7):
                b=[1]
                for u in a:
                    root=1j**(u*h%4)
                    b=[-root*z+w for z,w in zip(b+[0],[0]+b)]
                assert sum(abs(z) for z in b)<=2**q+1e-10
                def x(i):
                    return sum((k+1)*1j**((j*i)%4) for k,j in enumerate(a))
                for i in range(4):
                    assert sum(z*x(i+h*k) for k,z in enumerate(b))==0
                    t+=1
    return t

def counting():
    rng=np.random.default_rng(78257)
    total=0
    for a,b,p,q in product(range(12),repeat=4):
        x=min(a,b)
        assert x*abs(p-q)<=abs(a*p-b*q)+(a-x)*p+(b-x)*q
        total+=1
    t=0
    for d in range(1,7):
        for z in product(range(6),repeat=d):
            assert 5*sum(z)<=25+sum(i*j for i,j in combinations(z,2))
            t+=1
    for k in range(1000):
        assert 2*k<=2+k*(k-1)
    # Disjoint supports of rows in a single connected unitary block.
    # The first two mirrors connect rows 0,1 and 2,3. A final mixing of
    # 1,2 makes the graph connected while rows 0,3 stay disjoint.
    def mix(n,a,b):
        V=np.eye(n,dtype=object)
        V[a,a]=V[b,b]=F(3,5)
        V[a,b]=F(4,5);V[b,a]=-F(4,5)
        return V
    U=mix(4,1,2)@mix(4,0,1)@mix(4,2,3)
    assert (U@U.T==np.eye(4,dtype=object)).all()
    pairs=[(i,j) for i,j in combinations(range(4),2)
           if not any(a*b for a,b in zip(U[i],U[j]))]
    assert pairs==[(0,3)]
    assert max(sum(z) for z in product((0,1),repeat=4)
               if z[0]+z[3]<=1)==3
    s=0
    for n in range(2,9):
        for _ in range(50):
            n_groups=rng.integers(1,5)
            sizes=rng.integers(1,10,size=n)
            group=rng.integers(0,n_groups,size=n)
            groups=set(group)
            a=rng.integers(0,100,size=n)
            maximum={g:max(a[group==g]) for g in groups}
            bound=max(sum(sizes[group==g]) for g in groups)
            assert a@sizes<=bound*sum(maximum.values())
            s+=1
    return total,t,s


def kl(p,q):
    return np.sum(p*np.log(p/q))


def prodm(p):
    return np.outer(p.sum(1),p.sum(0))


def fold(p):
    return p.reshape(2,2,2,2).sum(axis=(1,3))


def budget():
    # Finite analogue of the two x-halves given a common hidden path.
    # tau is a positive sum of symmetric squares, symmetric in the
    # two halves. f(A,A')f(B,B') dominates it at every entry.
    rng=np.random.default_rng(12257)
    I=np.arange(4)//2
    stats=[0,0,0]
    for case in range(120):
        K=np.exp(rng.normal(size=(2,2))*(1+case%4))
        theta=np.exp(rng.normal(size=(7,4,4)))
        tau=np.einsum('iab,icd->acbd',theta,theta)
        f=np.sqrt(np.max(tau))*np.ones((4,4))
        # k(a,b) times a left and right single-end weight
        h=np.exp(rng.normal(size=4))
        g=np.exp(rng.normal(size=4))
        P=h[:,None]*K[np.ix_(I,I)]*g
        weight=P[:,None,:,None]*P[None,:,None,:]
        normalizer=np.sum(weight*tau)
        p=np.sum(weight*tau,axis=(1,3))/normalizer
        ref=np.sum(weight*f[:,:,None,None]*f[None,None,:,:],axis=(1,3))/normalizer
        C=ref.sum()
        ref/=C
        assert C>=1-1e-11 and np.isclose(p.sum(),1.)
        i,j=np.log(fold(p)/prodm(fold(p))),np.log(p/prodm(p))
        assert np.sum(p*np.exp((j-2*i[np.ix_(I,I)])/5))<=C**.2+1.e-9
        assert abs(np.sum(p*np.exp(i[np.ix_(I,I)]-j))-1)<1e-9
        for n in range(12):
            v=p*np.exp(n/3*rng.normal(size=(4,4)))
            v/=v.sum()
            q=fold(v)
            ax=v.sum(1)/q.sum(1)[I]
            by=v.sum(0)/q.sum(0)[I]
            bar=np.outer(ax,by)*q[np.ix_(I,I)]
            ii,ij=kl(q,prodm(q)),kl(v,prodm(v))
            lhs=ij+kl(bar,ref)
            assert lhs<=2*(ii+kl(v,p))+np.log(C)+1e-8
            stats[0]+=1
        # All n-tuples at fixed n. Check the exact operator norm of the
        # cyclic change of measure and separately the chain-rule identities.
        v=p*np.exp(rng.normal(size=(4,4)))
        v/=v.sum()
        q=fold(v)
        ax=v.sum(1)/q.sum(1)[I]
        by=v.sum(0)/q.sum(0)[I]
        bar=np.outer(ax,by)*q[np.ix_(I,I)]
        ii,ij=kl(q,prodm(q)),kl(v,prodm(v))
        for n in (2,3,4):
            if n==4 and case>=12:continue
            A,B=np.indices((4,)*(2*n),dtype=int).reshape(2,n,-1)
            Bn=np.roll(B,-1,axis=0)
            KP=K[I[A],I[B]]
            KN=K[I[A],I[Bn]]
            r=(KN/KP).prod(axis=0)
            p0=p[A,B].prod(axis=0)
            r0=ref[A,Bn].prod(axis=0)
            assert np.sum((p0*r)**2/r0)<=C**n*(1+1.e-9)
            law=v[A,B].prod(axis=0)*(q/prodm(q))[I[A[:-1]],I[B[1:]]].prod(axis=0)
            assert abs(law.sum()-1)<1.e-9
            assert abs(kl(law,p0)-n*kl(v,p)-(n-1)*ii)<1e-9
            assert kl(law,r0)>=n*ij+(n-1)*kl(bar,ref)-ii-1.e-8
            assert kl(law,r0)<=2*kl(law,p0)-2*np.dot(law,np.log(r))+n*np.log(C)+1e-8
            assert abs(np.dot(law,np.log(r)))<=np.ptp(np.log(K))+1.e-9
            stats[1]+=1
            stats[2]+=len(r)
    for x,y,u,v in product(range(1,8),repeat=4):
        l,r=F(u,v),F(v,u)
        assert x*min(1,l)+y*min(1,r)>=min(x,y)
    return *stats,7**4


if __name__=='__main__':
    for test in (spectral,characters,conditional,counting,budget):
        print('NCK',test.__name__,test(),flush=True)
    if '--lean' in sys.argv:
        lean()
