"""Offline checks of the LMM finite estimates. No production sampling."""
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
    results = re.findall(r"'Loom263\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Loom263\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 35
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def close(a, b, tol=1e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)

def ordinary():
    gen = np.random.default_rng(294263)
    counts = [0]*4
    for n in range(2, 11):
        for j in range(12):
            X = gen.random((n, n))
            T = X @ X.T + .025*np.eye(n)
            lam, U = np.linalg.eigh(T)
            lam /= lam[-1]
            def H(t):
                return (U * (lam**t)) @ U.T
            s = 4+j % 5
            d = (1+j%3)/4
            h = H(s/2)
            P = np.diag([int(i%3 == j%3) for i in range(n)])
            Q = np.eye(n) - P
            p = U.T @ P @ U
            for dist in [d,s/2,s-d]:
                a, b = lam**dist, lam**(s-dist)
                jj = np.trace(P @ H(dist) @ Q @ H(s-dist))
                rhs = ((p*p) * (a[:, None]-a) * (b[:, None]-b)).sum()/2
                close(jj,rhs)
                assert jj >= -1.e-12
                if dist == s/2:
                    close(2*jj,np.sum((h@P-P@h)**2))
                counts[0] += 1
            R = gen.normal(size=(n,n))
            R /= np.linalg.norm(R,2)
            # LMM20 trace order. No LMM18 bound for arbitrary R on a full slice.
            A = P @ H(d) @ R @ H(d) @ Q
            D = (s-4*d)/2
            close(np.sum((H(D/2)@A@H(D/2))**2),
                  np.trace(A @ H(D) @ A.T @ H(D)))
            counts[1] += 1
            T1 = H(1)
            for length in (2,4,6):
                words = []
                for bits in product((0,1),repeat=length):
                    M = np.eye(n)
                    for bit in bits:
                        M = M @ (P if bit else Q) @ T1
                    tr = np.trace(M)
                    assert tr >= -1.e-12
                    words.append(tr)
                v = np.trace(H(length))
                close(sum(words),v)
                y,w = gen.uniform(-1,1,size=2)
                signed = sum(m*y**sum(b)*w**(length-sum(b))
                             for b,m in zip(product((0,1),repeat=length),words))
                Ai = H(.5)@(y*P+w*Q)@H(.5)
                close(signed,np.trace(np.linalg.matrix_power(Ai,length)))
                assert np.linalg.norm(Ai,2)**length <= signed + 1.e-10
                assert signed <= v+1.e-10
                counts[2] += len(words)
            if np.trace(P)>0:
                assert np.linalg.norm(T1@P-P@T1)>1.e-9
                counts[3] += 1
    return counts

def permutations():
    # Haar permutation matrices K_g. T=E K x K projects onto the two fixed pair orbits.
    from itertools import permutations as perm
    lists = [0]*4
    for n in range(2,9):
        unit = np.ones((n,n))/n
        oth = np.eye(n)-unit
        inv = np.vstack([unit.ravel(),oth.ravel()/math.sqrt(n-1)])
        close(inv@inv.T,np.eye(2))
        root = unit+oth/(n-1)**.25
        ref = inv.T@inv
        moments = np.zeros(3,dtype=np.int64)
        raw = np.zeros_like(ref)
        for g in perm(range(n)):
            f = sum(x==y for x,y in enumerate(g))
            moments += [1,f-1,(f-1)**2]
            if n<=6:
                K = np.eye(n)[list(g)]
                raw += np.kron(K,K)
                W = root @ K @ root
                close(W@W.T,unit+oth/(n-1))
                close(inv@np.kron(K-unit,K-unit)@inv.T, np.diag([0.,1.]))
                lists[0] += 1
            lists[1] += 1
        close(moments,[math.factorial(n),0,math.factorial(n)])
        if n<=6:
            close(raw/math.factorial(n),ref)
        # Tie cut in the standard representation.
        base = np.eye(n)[:,:n-1]-np.eye(n)[:,[-1]]
        basis = np.linalg.qr(base)[0]
        for r in range(1,n+1):
            D = basis[:,:r-1]
            proj = unit+D@D.T
            frac = F(r-1,n-1)
            head = inv@np.kron(proj,proj)@inv.T
            tail = np.eye(n)-proj
            close(head,np.diag([1.,float(frac)]))
            close(inv@np.kron(tail,tail)@inv.T,np.diag([0.,1-float(frac)]))
            close(inv@np.kron(tail,proj)@inv.T,np.zeros((2,2)))
            lists[2] += 1
            for l in range(2,9):
                assert 0<=1-frac**l<=l*(1-frac)
                assert (1-frac)**l + frac**l <= 1
                assert 1-(1-frac)**l <= l*frac
                lists[3] += 1
    return lists

def folded():
    # One classical control register and one non-diagonal private action.
    rng = np.random.default_rng(654263)
    counts = [0]*3
    for n in (2,3,4):
        for ncontrol in (1,2,3):
            for it in range(8):
                Fm = rng.uniform(.1,1,size=(2,ncontrol,ncontrol,n,n))
                K = []
                for c,cp in product(range(ncontrol),repeat=2):
                    # Intermediate register h belongs to the wall record.
                    terms = [Fm[g,c,h] @ Fm[b,cp,h].T
                             for g,b in product(range(2),repeat=2) for h in range(ncontrol)]
                    K.append(terms)
                B = np.block([[sum(np.kron(m,m) for m in K[c*ncontrol+h])
                                for h in range(ncontrol)] for c in range(ncontrol)])
                close(B,B.T)
                B /= max(np.linalg.norm(B,2),1)
                assert np.linalg.eigvalsh(B)[0]>=-1.e-11
                R = rng.normal(size=(ncontrol,n,n))
                R /= np.maximum(1,np.linalg.norm(R,2,axis=(1,2)))[:,None,None]
                def block(q):
                    return np.block([[q[i] if i==j else np.zeros_like(q[i]) for j in range(ncontrol)]
                                      for i in range(ncontrol)])
                one = block([np.kron(r,np.eye(n)) for r in R])
                two = block([np.kron(r,r) for r in R])
                for j in (1,2,3):
                    H = np.linalg.matrix_power(B,j)
                    J = np.linalg.matrix_power(B,4-j)
                    Z = np.trace(H@J)
                    a = np.trace(one@H@one.T@J)
                    b = np.trace(two@H@two.T@J)
                    assert b >= -1.e-10 and b <= Z + 1.e-10
                    assert a*a <= Z*b+1.e-10
                    counts[0] += 1
                if n*ncontrol<=6:
                    Z = a = b = 0.
                    for c,h in product(range(ncontrol),repeat=2):
                        for v,w in product(K[c*ncontrol+h],K[h*ncontrol+c]):
                            u = np.trace(v@w)
                            t = np.trace(R[c]@v@R[h].T@w)
                            Z += u*u
                            a += t*u
                            b += t*t
                            counts[1]+=1
                    close(np.trace(one@B@one.T@B)/np.trace(B@B),a/Z)
                    close(np.trace(two@B@two.T@B)/np.trace(B@B),b/Z)
                    counts[2]+=1
    return counts

def slant():
    # Both primitive periods remain present. Never replace the half shift.
    counts = [0]*6
    for N in range(16,513,16):
        U=N//4
        assert N%16==0 and U%4==0
        assert U*N+U*N==U*2*N
        assert (4*U-N,4*U+N)==(0,2*N)
        for t in range((N-1)//64+1):
            p = (t,0)
            reflected = (U//2-p[1],U//2-p[0])
            assert reflected==(U//2,U//2-t)
            assert t<U//4 and reflected[0]==U//2
            counts[0] += 1
        for i,j in product(range(-N//64,N//64+1),repeat=2):
            if abs(i)*64>N or abs(j)*64>N or i%2:
                continue
            gaps = (U+i+2*j,U-i-2*j)
            assert sum(gaps)==N//2 and all(x%2==0 and x>N//8 for x in gaps)
            counts[1]+=1
        for j in range(-N//64,N//64+1):
            if abs(j)*64>N:
                continue
            i=-j+(j%2)
            assert i%2==0 and (i+j in (0,1))
            counts[2+j%2]+=1
        m=np.arange(1,N//2+1)
        for k in range(2,N//4+1):
            z=np.abs(np.sin(np.pi*m*k/N)/(k*np.sin(np.pi*m/N)))
            assert np.all(z<=N/(2*k*m)+1.e-12)
            assert np.all(z[m*k>=N]<=.5+1.e-12)
            counts[4]+=int((m*k>=N).sum())
        # A pure Nyquist spike is invisible if only even steps are kept.
        assert all((-1)**i==1 for i in range(0,N,2)) and (-1)**(N-1)==-1
        counts[5]+=1
    return counts

def transcript_tests():
    rng=np.random.default_rng(2845263)
    totals = [0]*6
    for m in (2,3,4):
        for rep in range(24):
            n=2+rep%4
            shape=(n,)*m
            # Correlated inputs with holes. No product-law substitution.
            joint=rng.integers(0,21,size=shape).astype(float)
            joint[(0,)*m]=10
            joint/=joint.sum()
            marg=[joint.sum(axis=tuple(i for i in range(m) if i!=j),
                            keepdims=True) for j in range(m)]
            prod0=np.prod(np.broadcast_arrays(*marg),axis=0)
            pos=joint>0
            den=joint.sum(axis=tuple(range(1,m)),keepdims=True)
            f=rng.uniform(-1,1,size=shape)
            v=f*np.sqrt(joint)
            h=np.sqrt(joint)
            sv=np.linalg.svd(v.reshape(n,-1),compute_uv=False)
            sh=np.linalg.svd(h.reshape(n,-1),compute_uv=False)
            L = m+1
            # Adaptive Bernoulli conversation. Last speaker depends on prior answers.
            coins=rng.integers(0,11,size=(L,2**(L-1),n))/10.
            col=rng.uniform(-1,1,size=(2**L,n))
            allprob = np.zeros(shape)
            corr=0.
            logbook=[]
            emix=0.
            for b,word in enumerate(product((0,1),repeat=L)):
                likelihood=np.ones(shape)
                pref=0
                for j,bit in enumerate(word):
                    who=j if j<m else pref%m
                    q=coins[j,pref].reshape((1,)*who+(n,)+(1,)*(m-who-1))
                    likelihood*=q if bit else (1-q)
                    pref=2*pref+bit
                allprob+=likelihood
                q0=float((joint*likelihood).sum())
                if not q0:
                    continue
                p=joint*likelihood/q0
                true=p>0
                score=col[b].reshape((n,)+(1,)*(m-1))
                corr+=float((p*q0*score*f).sum())
                R=likelihood/q0
                logbook.append((R,p*q0,f*score))
                # Check LMM45 in counting measure and against product marginals.
                logs=np.zeros(shape)
                d=(m-1)*np.log(joint[pos]/prod0[pos])
                term=np.zeros(shape)
                D=np.zeros(shape)
                D[pos]=d
                for j in range(m):
                    rj=joint.sum(axis=j,keepdims=True)
                    pj=p.sum(axis=j,keepdims=True)
                    qj=np.divide(pj,rj,out=np.zeros_like(pj),where=rj>0)
                    logs[true] += np.log(R[true]/np.broadcast_to(qj,shape)[true])
                    dj=joint.sum(axis=j,keepdims=True)/np.maximum(prod0.sum(axis=j,keepdims=True),1.e-100)
                    D[pos] -= np.log(np.broadcast_to(dj,shape)[pos])
                    term += np.log(np.maximum(pj,1.e-100))
                g=np.exp(term[true]/(m-1))/p[true]
                close(logs[true]+D[true]+(m-1)*np.log(g),np.log(R[true]))
                emix+=q0*(g*p[true]).sum()
                totals[0]+=int(true.sum())
                totals[1]+=1
            close(allprob,np.ones(shape))
            assert emix<=1+1.e-12
            totals[2]+=1
            for u in (-2.,-.25,0.,.25,1.,2.,4.):
                leak=sum(p[r>math.exp(u)].sum() for r,p,_ in logbook)
                qscore=np.zeros(shape)
                for r,p,nf in logbook:
                    ll=np.log(np.maximum(1.e-100,r))
                    chopped=np.minimum(math.exp(u),r)
                    ct=np.where(r==0,0,np.sqrt(r)*np.exp(u/2-abs(ll-u)/2))
                    close(ct,chopped)
                    qscore+=p*nf*np.divide(ct,r,out=np.zeros_like(ct),where=r>0)
                    totals[3]+=1
                for d,k in product(range(1,n+1),repeat=2):
                    b=float(np.linalg.norm(sv[:k]))
                    eps=float(np.linalg.norm(sh[d:]))
                    t=sv[k] if k<n else 0.
                    hi=b+np.linalg.norm(v)*eps+math.exp(u/2)*math.sqrt(d)*t
                    assert abs(float(qscore.sum()))<=hi+1.e-11
                    assert abs(corr)<=hi+leak+1.e-11
                    totals[4]+=1
            # Rank-cover likelihood loss LMM46 on true h.
            for d in (1,2):
                H=h.copy()
                ratios=[np.ones(shape)]
                for j in range(m):
                    mat=np.moveaxis(h,j,0).reshape(n,-1)
                    a=np.linalg.svd(mat,full_matrices=False)[0][:,:d]
                    marg_j=marg[j].reshape(n)
                    G=np.sum(a*a,axis=1)/np.maximum(marg_j,1.e-200)
                    ratios.append(np.broadcast_to(G.reshape(marg[j].shape),shape))
                    H=np.moveaxis(np.tensordot(a@a.T,H,axes=(1,j)),0,j)
                for y in (1,2,4,8,16,32):
                    cap=4*y**m
                    err=joint[joint>cap*prod0].sum()
                    assert err<=m*d/y+4*np.sum((h-H)**2)+1.e-10
                    assert np.all((abs(H)**2 <= prod0*np.prod(ratios,axis=0)+1.e-10)[pos])
                    totals[5]+=1
    return totals

def boxes_and_bits():
    rng=np.random.default_rng(777263)
    # Common angular bins control a ratio without a lower bound on its denominator.
    test=0
    for r in (1,2,3,4):
        for n in (5,11,19):
            data=rng.uniform(.05,1,(n,r))
            data[0]*=1.e-19
            data[-1]*=0
            A=rng.random((r,r))
            B=rng.uniform(-1,1,(r,r))*A
            x=data@A@data.T
            y=data@B@data.T
            norm=np.linalg.norm(data,axis=1,keepdims=True)
            unit=data/np.maximum(norm,1.e-100)
            for l in (1,2,5,10,25):
                z=np.round(unit*l)/l
                xx=z@A@z.T
                yy=z@B@z.T
                g=np.clip(np.divide(yy,xx,out=np.zeros_like(xx),where=xx!=0),-1,1)
                u=xx*norm*norm.T
                v=yy*norm*norm.T
                err=np.linalg.norm(y-x*g)
                assert err<=2*(np.linalg.norm(y-v)+np.linalg.norm(x-u))+1.e-11
                test+=1
    M=np.ones((1,1),dtype=np.int32)
    for j in range(1,10):
        M=np.block([[M,M],[M,-M]])
        assert np.array_equal(M.T@M,np.eye(2**j,dtype=np.int32)*2**j)
    # Orthogonal projection of an entire disjoint block; the posterior prior
    # on that block need not be uniform.
    checks=0
    for n in range(2,20):
        for _ in range(25):
            a=rng.integers(1,100,size=n)
            tot=int((a*a).sum())
            R=np.outer(a,a)
            assert np.array_equal(R@R,R*tot)
            for j in range(n):
                u=np.eye(n,dtype=np.int64)[:,j]*a[j]*tot-a[j]**2*a
                assert not np.any(R@u)
                checks+=1
    return test,9,checks

if __name__=='__main__':
    for fun in (ordinary,permutations,folded,slant,transcript_tests,boxes_and_bits):
        print('LMM',fun.__name__,fun(),flush=True)
    if '--lean' in sys.argv:
        lean()
        print('LMM Lean OK')
