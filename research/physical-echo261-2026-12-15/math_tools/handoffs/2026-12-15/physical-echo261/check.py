"""Offline checks of the ECH finite estimates. No production sampling."""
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
    results = re.findall(r"'Echo261\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Echo261\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 34
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def testclose(x,y,eps=3e-9):
    x=np.asarray(x)
    y=np.asarray(y)
    scale=max(1.,float(np.max(np.abs(x))),float(np.max(np.abs(y))))
    assert float(np.max(np.abs(x-y))) < eps*scale, (x,y)

def norm(x):
    return np.linalg.norm(x.ravel())

def singular(x):
    return np.linalg.svd(x,compute_uv=False)

def sample(rng, n, p):
    # One unobserved private d-state chain with p open K's. The set
    # contains each transpose. Two steps at a time give positive T.
    a = rng.lognormal(0.,rng.uniform(.5,2.),size=(p,n,n))
    a += np.eye(n)*rng.uniform(.25,5.)
    a = np.concatenate([a,np.transpose(a,(0,2,1))])
    T = sum(np.kron(t,t) for t in a)
    a = a/np.sqrt(np.linalg.eigvalsh(T)[-1])
    k=np.array([x@y for x,y in product(a,repeat=2)])
    T=sum(np.kron(x,x) for x in k)
    assert np.min(k)>0 and np.linalg.eigvalsh(T)[0]>-1e-11
    return k,T

def parity(T):
    n=round(math.sqrt(len(T)))
    d=np.eye(n*n).reshape(-1,n,n)
    branches=[]
    for ss in [1,-1]:
        cols=[(d[i*n+j]+ss*d[j*n+i]).ravel()/np.sqrt(2)
              for i in range(n) for j in range(i+1,n)]
        if ss==1:
            cols.extend(d[i*n+i].ravel() for i in range(n))
        q=np.stack(cols,axis=1)
        e,b = np.linalg.eigh(q.T@T@q)
        for x,u in zip(e, (q@b).T):
            P=u.reshape(n,n)
            testclose(P.T,ss*P)
            branches.append((max(x,0.),P,ss))
    e,p,s=map(np.asarray, zip(*branches))
    U=p.reshape(n*n,n*n).T
    testclose(U.T@U,np.eye(n*n))
    testclose(U@np.diag(e)@U.T,T)
    return e,p,s,U

def root(x,alpha):
    e,V=np.linalg.eigh(x)
    assert min(e)>0
    return (V*e**alpha)@V.T

def weight(T, h, rng, eps=.00001):
    e,p,s,V=parity(T)
    n=p.shape[1]
    om=root(sum(x**h*y@y.T for x,y in zip(e,p)),.5)
    phi=om+eps*np.eye(n)
    A=root(phi,.5)
    I=root(phi,-.5)
    R=[x**(.5*h)*I@y@I for x,y in zip(e,p)]
    for _ in range(5):
        F=[a for a in range(len(e)) if rng.integers(2)]
        G=sum((np.kron(R[a],R[a]) for a in F),np.zeros_like(T))
        testclose(G,G.T)
        assert singular(G)[0] <= 1+2e-9
    return (e,p,s,V,A,I,np.array(R))

def cut(K,A,I,r):
    G=A@K@A
    U,v,W=np.linalg.svd(G)
    g=np.sum(v*v,axis=-1)
    lo=(U[:,:,:r]*v[:,None,:r])@W[:,:r,:]
    hi=G-lo
    zeta=0. if r>=v.shape[1] else (v[:,r]*v[:,:r].sum(axis=1)).sum()
    X=np.stack([lo,hi,G])
    eta=(X**2).sum(axis=(1,2,3))
    testclose(eta[0]+eta[1],eta[2])
    L=I@X@I
    testclose(L[0]+L[1],K)
    return L,eta,zeta

def transfer(U,V):
    return np.einsum('eij,ekl->ikjl',U,V).reshape(U.shape[1]**2,U.shape[1]**2)

def trprod(args):
    return np.trace(np.linalg.multi_dot(list(args)))

def sample_bounds(seed=261):
    rng=np.random.default_rng(seed)
    mixed=thermal=comm=power=0
    for d in [2,3,4,5,7]:
        for trial in range(11):
            K,T=sample(rng,d,1+trial%3)
            h=1+trial%2
            e,p,s,V,A,I,R=weight(T,h,rng)
            r=1+trial%(d-1)
            L,eta,zeta=cut(K,A,I,r)
            assert np.min(eta)>-1e-12
            M={};Y={}
            for i,j in product(range(3),repeat=2):
                M[i,j]=transfer(L[i],L[j])
                Y[i,j]=(e[:,None]*e[None,:])**(.5*h)*(V.T@M[i,j]@V)
                assert norm(Y[i,j]) <= np.sqrt(eta[i]*eta[j])+2e-9
                if {i,j}=={0,1}:
                    assert norm(Y[i,j]) <= zeta+2e-9
                    if (j,i) in Y:
                        testclose(Y[j,i],s[:,None]*s[None,:]*Y[i,j])
                testclose(Y[i,j],np.einsum('aij,tik,bkl,tjl->ab',R,A@L[i]@A,R,A@L[j]@A,optimize=True))
                mixed+=1
            for _ in range(12):
                X,W=rng.normal(size=(2,d,d))
                y=np.einsum('aij,ik,bkl,jl->ab',R,X,R,W,optimize=True)
                assert norm(y)<=min(norm(X)*norm(W),singular(X).sum()*singular(W)[0],
                    singular(W).sum()*singular(X)[0])+1e-8
                comm+=1
            for k in [2,3,4,5]:
                for _ in range(5):
                    b=list(zip(rng.integers(3,size=k),rng.integers(3,size=k)))
                    gap=rng.integers(h+1,h+4,size=k)
                    a=trprod(M[x]@np.linalg.matrix_power(T,int(g)) for x,g in zip(b,gap))
                    c=trprod(Y[x]*(e**(g-h))[None,:] for x,g in zip(b,gap))
                    testclose(a,c)
                    G=np.prod([norm(Y[x]) for x in b])
                    assert abs(c) <= G+1e-9
                    for lam in [.05,.21,.77]:
                        cp=trprod(Y[x]*((e>=lam)*e**(g-h))[None,:] for x,g in zip(b,gap))
                        assert abs(c-cp) <= G*lam**(min(gap)-h)+2e-8
                        thermal+=1
            for m in [2,3,4,5]:
                # Reversing both observed records transposes the operator.
                B=T@M[1,1]@T
                testclose(B,B.T)
                H=np.linalg.matrix_power(B,m)
                T2=np.linalg.matrix_power(T,3*m)
                Z=norm(T2)**2
                a=np.vdot(T2,H)/Z
                b=norm(H)**2/Z
                testclose(1-norm(T2-H)**2/Z,2*a-b)
                assert b>=a*a-1e-10
                testclose(b,np.sum(np.linalg.eigvalsh(B)**(2*m))/Z)
                power+=1
    return mixed,comm,thermal,power

def cells(triples,n):
    # All record paths, fixed matrix dimension on one private slice.
    it=np.array(list(product(range(len(triples)),repeat=n)),dtype=int)
    out=triples[it[:,0]]
    for j in range(1,n):
        out=out@triples[it[:,j]]
    return out

def two_paths():
    rng=np.random.default_rng(2621)
    cuts=edges=pairs=tails=0
    for n in [2,3,4,6]:
        for trial in range(5):
            v=rng.lognormal(size=(2,n,n))
            K=v@v.transpose(0,2,1)
            K/=np.sqrt(np.linalg.eigvalsh(transfer(K,K))[-1])
            # Record choices at the two seams have 4 letters each.
            X=cells(K,2)
            T=transfer(K,K)
            e,p,s,V,A,I,R=weight(T,1,rng)
            for r in [1,2,3]:
                L,eta,zeta=cut(K,A,I,r)
                W=K.copy()
                idx=np.asarray(list(product(range(2),repeat=3)))
                R0=W[idx[:,0]]@W[idx[:,1]]@W[idx[:,2]]
                R1=L[1][idx[:,0]]@W[idx[:,1]]@L[1][idx[:,2]]
                def ring(left,right):
                    return np.einsum('tab,xbc,ucd,yda->tuxy',left,X,right,X,optimize=True)
                Z=np.sum(e**10)
                psi=ring(R0,R0)/np.sqrt(Z)
                a=ring(R1,R0)/np.sqrt(Z)
                b=ring(R0,R1)/np.sqrt(Z)
                f=ring(R1,R1)/np.sqrt(Z)
                testclose(norm(psi),1.)
                testclose(norm(a),norm(b))
                # Only the observations of one seam at a time are free in D.
                low=ring(R0-R1,R0-R1)/np.sqrt(Z)
                testclose(low,psi-a-b+f)
                for M in (R0-R1):
                    assert np.count_nonzero(singular(M)>2e-9)<=2*r
                assert norm(low)<=eta[2]**2/np.sqrt(Z)+2e-8
                L0=a+b-f
                u=norm(a)**2+norm(b)**2-norm(f)**2
                assert norm(L0)**2-u <= 8*eta[2]**3*zeta/Z+1.e-8
                assert norm(f)+1.e-9>=norm(a)**2
                # No product reweighting of the slit kernel.
                p=psi**2
                z=p.sum(axis=(2,3),keepdims=True)
                ll=np.log((p*z)/(p.sum(axis=2,keepdims=True)*p.sum(axis=3,keepdims=True)))
                for m in (-.2,0.,.01,.15,.7):
                    U=psi*(ll>m)
                    v=np.sqrt(z[:,:,0,0])*math.exp(-m/2)
                    assert np.max(singular(U)[:,:,0]-v)<1e-8
                    p0=norm(U)**2
                    assert abs(np.vdot(low,U))<=2*r*math.exp(-m/2)*norm(low)+1e-9
                    assert p0<=norm(L0)**2+4*r*math.exp(-m/2)*norm(low)+1e-8
                    cuts+=len(idx)**2
                for mask in product(range(2),repeat=4):
                    left=L[mask[0]][idx[:,0]]@W[idx[:,1]]@L[mask[1]][idx[:,2]]
                    right=L[mask[2]][idx[:,0]]@W[idx[:,1]]@L[mask[3]][idx[:,2]]
                    C=ring(left,right)/np.sqrt(Z)
                    assert norm(C)**2*Z<=np.prod(eta[list(mask)])+1e-9
                    edges+=1
                # Nested truncations with a larger rectangle. Left and right
                # paddings have one full transfer step each.
                small=L[0]
                early=W[idx[:,0]]@small[idx[:,1]]@W[idx[:,2]]
                c0=norm(A@early@A)**2
                top=norm(A@A)**2*eta[0]*e.sum()
                assert c0<=top+2e-8
                for s0 in [1,2,n]:
                    big,etab,_=cut(R0,A,I,s0)
                    y=(e[:,None]*e[None,:])**.5*(V.T@transfer(early,big[1])@V)
                    assert norm(y)<=np.sqrt(c0*etab[2]*r/(s0+1))+2e-8
                    tails+=1
                pairs+=len(idx)**2
    return cuts,edges,pairs,tails

def dyadic():
    rng=np.random.default_rng(26131)
    exact=cases=tail=0
    for m in range(1,16):
        n=2**m
        for _ in range(22):
            w=1+int(rng.integers(0,10))
            vals=np.sort(rng.zipf(1.75,size=n).astype(float)+w)[::-1]
            mass=np.sum(vals*vals)
            total=sum(vals[2**j]*vals[:2**j].sum() for j in range(m))
            assert total<5*mass
            cases+=1
            x=vals**2/mass
            for j in range(m):
                r=2**j
                R=min(2*r,n)
                for p in [1,4,16,64,112,512]:
                    f=(1-x)**p
                    f[r:]-=1.
                    assert np.dot(x,f**2)<=r/(2*p+1)+x[r:R].sum()+(p/(R+1))**2+1e-9
                    tail+=1
    for n in [3,5,9,17,33,65,129,257]:
        for d in range(1,16):
            v=[F(1,d+i) for i in range(n)]
            S=sum(t*t for t in v)
            assert sum(v[1<<j]*sum(v[:1<<j]) for j in range((n-1).bit_length()))<5*S
            exact+=1
    return cases,exact,tail

if __name__=='__main__':
    print('mixed, norm, heat cutoff, mirror',sample_bounds())
    print('slit tests, words, paired records, nested',two_paths())
    print('dyadic, exact, polynomial',dyadic())
    if '--lean' in sys.argv:
        lean()
        print('ECH Lean OK')
