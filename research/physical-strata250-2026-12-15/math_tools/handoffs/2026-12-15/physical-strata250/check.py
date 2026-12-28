"""Offline checks of the STA finite estimates. No production sampling."""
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
    results = re.findall(r"'Strata250\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Strata250\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 31
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)





def triangle_enumeration():
    from itertools import combinations
    tables = states = nonzero = exact = tests = bias = 0
    for n in (2, 3, 4):
        edges = list(combinations(range(n), 2))
        for vals in product((-1, 0, 1), repeat=len(edges)):
            a = np.zeros((n,n), dtype=np.int64)
            for (x,y),v in zip(edges,vals):
                a[x,y], a[y,x] = v, -v
            tables += 1
            for weights in (np.ones(n,dtype=np.int64), np.arange(1,n+1),
                            np.arange(n,0,-1)**2):
                m = int(weights.sum())
                pair = np.outer(weights,weights)
                b = a @ weights
                R = m*a-b[:,None]+b[None,:]
                dnum = int(np.sum(pair*a*a))
                bnum = int(np.dot(weights,b*b))
                rnum = int(np.sum(pair*R*R))
                assert dnum*m*m == 2*bnum*m + rnum
                sums = a[:,:,None]+a[None,:,:]+a.T[:,None,:]
                w3 = pair[:,:,None]*weights[None,None,:]
                assert int(np.sum(w3*sums*sums))*m == 3*rnum
                assert 9*int(np.sum(w3*(abs(sums)==3)))*m <= 3*rnum
                losses = np.sum(pair[:,:,None]*sums*sums,axis=(0,1))
                eligible = np.flatnonzero(losses*m*m <= 3*rnum)
                assert eligible.size
                eta, d = F(rnum,m**4), F(dnum,m*m)
                for k in eligible:
                    t = a[:,k]
                    lo,hi = (int(weights[t==x].sum()) for x in (-1,1))
                    assert 2*lo*hi*m*m <= 3*rnum
                    H = (t>0).astype(int) if lo<=hi else (t>=0).astype(int)
                    mismatch = F(int(np.sum(pair*(a!=H[:,None]-H[None,:]))),m*m)
                    assert max(F(0),mismatch-3*eta)**2 <= 6*eta
                    assert d<=3*eta or (mismatch-3*eta)*(d-3*eta)<=12*eta
                    p=F(int(weights@H),m)
                    assert abs(d-2*p*(1-p))<=mismatch
                    assert F(int(np.sum(weights*abs(b-m*H+int(weights@H)))),m*m)<=2*mismatch
                    tests += 1
                if eta==0:
                    assert int(np.max(abs(R)))==0 and d<=F(1,2)
                    exact += 1
                else:
                    nonzero += 1
                states += 1
                bias += int(bnum!=0)
    assert tables==759 and states==3*tables and exact>0 and nonzero>0 and bias>0
    print("STA2,7–10",tables,"scores",states,"laws",exact,"binary",nonzero,"cyclic residual",tests,"pivots")


def coupled():
    rng = np.random.default_rng(250)
    errors = []
    totals = [0,0,0,0,0]
    for n in (2, 3, 4, 6, 9):
        for _ in range(75):
            v = rng.integers(1,50,(n,n)).astype(float)
            a = rng.integers(1,50,n).astype(float)
            eta = 10**rng.uniform(-4,0)
            p = (1-eta)*np.diag(a/a.sum())+eta*v/v.sum()
            b,c=p.sum(axis=1),p.sum(axis=0)
            x=p/np.sqrt(np.outer(b,c))
            L,w,R=np.linalg.svd(x)
            assert abs(w[0]-1)<1e-12
            delta = 10**rng.uniform(-4,0)
            dim=int((w*w>=1-delta).sum())
            totals[min(dim,5)-1]+=1
            P=L[:,:dim]@L[:,:dim].T
            P0=P-np.outer(np.sqrt(b),np.sqrt(b))
            S=[]; e=0
            for j in range(8):
                f=np.triu(rng.integers(-1,2,(n,n)),1)
                f=f-f.T
                if rng.random()<.83:
                    g=f
                else:
                    g=np.triu(rng.integers(-1,2,(n,n)),1)
                    g=g-g.T
                err=np.einsum('ai,bj,abij->',p,p,(f[:,:,None,None]!=g[None,None,:,:]))
                e+=err
                T=f*np.sqrt(np.outer(b,b))
                l=(f@b)*np.sqrt(b)
                t=T-np.outer(l,np.sqrt(b))+np.outer(np.sqrt(b),l)
                bad=np.linalg.norm(t-P0@t@P0)**2
                full=bad+2*np.linalg.norm(l-P@l)**2
                errors.append(abs(full-np.linalg.norm(T-P@T@P)**2))
                assert full*delta<=4*err+1e-11
                S.append(t.ravel())
            tail=np.sum(np.linalg.svd(S,compute_uv=False)[(dim-1)*(dim-2)//2:]**2)
            assert tail*delta<=4*e+1e-11
    assert max(errors)<1e-11 and min(totals)>0
    print("STA3–6",len(errors),"scores on",sum(totals),"couplings, dimensions",totals)


def block_moments():
    rng=np.random.default_rng(2501)
    n=0
    for m in range(2,7):
        for count in (2,3,4):
            for bunch in range(8):
                X=rng.integers(1,8,(12,count,m)).astype(float)
                X/=X.sum(axis=2,keepdims=True)
                Z=X.reshape(len(X),-1)
                G=(Z.T@Z)/len(X)
                assert np.linalg.eigvalsh(G)[0]>-1e-11
                for i,j in product(range(count),repeat=2):
                    A,B=X[:,i,:],X[:,j,:]
                    H=A.T@B/len(A)
                    assert np.max(abs(G[i*m:(i+1)*m,j*m:(j+1)*m]-H))<1e-11
                    assert np.linalg.eigvalsh(np.diag(A.mean(0))-A.T@A/len(A))[0]>-1e-11
                    assert abs(np.trace((A-B).T@(A-B)/len(A))-
                               np.trace((A.T@A+B.T@B)/len(A)-H-H.T))<1e-11
                    n+=1
    I=np.eye(5,dtype=np.int64);J=np.ones_like(I)
    A=np.roll(I,1,axis=0)+np.roll(I,-1,axis=0)
    D=J-2*A
    W=90*I+50*A+J
    assert (W.sum(axis=0)==195).all() and np.trace(D@W)==-45
    assert np.linalg.eigvalsh(W)[0]>9
    total=0
    for p in product(range(7),repeat=5):
        y=np.array(p,dtype=np.int64)
        assert y@D@y>=0
        total+=1
    print("STA12–15",n,"blocks,",total,"exact pentagon tests, signed trace",F(-45,975))


def posterior_checks():
    rng=np.random.default_rng(2502)
    for _ in range(250):
        y,u,v=3,5,2
        joint=rng.integers(1,25,(y,u,v))
        # v indexes a partial transcript. Independent second arm at fixed y.
        for z in joint:
            row=z.sum(axis=1); m=int(row.sum())
            W=rng.integers(-1,2,(u,u)); W=np.triu(W,1); W-=W.T.copy()
            b=W@row
            pred=z.T@b
            assert np.array_equal(pred,np.einsum("ij,ia,j->a",W,z,row))
            assert np.sum(abs(pred))<=np.einsum("ij,ia,j->",abs(W),z,row)
            H=rng.integers(0,2,u)
            prob=H@row
            lhs=np.sum(abs(z.T@(m*H-prob)))
            assert lhs<=np.sum(abs(pred))+row@abs(m*H-prob-b)
    print("STA16–18",750,"one-arm transcript contractions")


def colour_graphs():
    from itertools import combinations
    import cmath
    counts=[]
    z=cmath.exp(2j*math.pi/3)
    for n in (2,3,4):
        ed=list(combinations(range(n),2))
        ok=0
        for a in product((-1,1),repeat=len(ed)):
            H=np.eye(n,dtype=complex)
            for (i,j),t in zip(ed,a):
                H[i,j]=z**t; H[j,i]=H[i,j].conjugate()
            good=True
            for i,j,k in combinations(range(n),3):
                r=H[i,j]*H[j,k]*H[k,i]
                pred=1-3*abs(z)**2+2*r.real
                val=np.linalg.det(H[np.ix_([i,j,k],[i,j,k])])
                assert abs(pred-val)<1e-12
                if pred < -1: good=False
            assert good==(np.linalg.eigvalsh(H)[0]>-1e-10)
            ok+=good
        counts.append(ok)
    assert counts==[2,2,0]
    sig=lambda a,b:(0,1,-1)[(a-b)%3]
    eta=F(sum((sig(a,b)+sig(b,c)+sig(c,a))**2 for a,b,c in
              product(range(3),repeat=3)),3*27)
    assert eta==F(2,3)
    assert sum((a!=b)*(c!=d) for a,b,c,d in product(range(3),repeat=4))==36
    print("STA19–21 cyclic profile",counts,"triangle residual",eta)


if __name__ == '__main__':
    triangle_enumeration()
    coupled()
    block_moments()
    colour_graphs()
    posterior_checks()
    if "--lean" in sys.argv:
        lean()
