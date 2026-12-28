"""Offline checks of the INC finite estimates. No production sampling."""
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
    results = re.findall(r"'Incidence258\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Incidence258\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def subtable():
    """Explicit small sets with integer comparison before normalization."""
    count = pairs = paths = 0
    for n in range(4, 12):
        for d in range(2, min(4, n//2) + 1):
            x = np.array([[(i in group) for i in range(n)]
                          for group in combinations(range(n), d)], dtype=np.int64)
            c = math.comb(n-1, d-1)
            k = x @ x.T
            m = x.T @ k @ x
            a = F(d-1, n-1)
            u, v = 1+(n-1)*a*a, 2*a+(n-2)*a*a
            assert u-v == (1-a)**2
            assert u+(n-1)*v == d*d
            assert np.all(m == int(v*c*c) + np.eye(n, dtype=int)*int((u-v)*c*c))
            q = int((m*m).sum())
            assert q == c**4*n*(u*u+(n-1)*v*v)
            assert np.all((x.T @ x).sum(0)==d*c)
            # h=k and unique intersection
            pair = k * (x @ m @ x.T)
            assert int(pair.sum()) == q
            assert np.all(pair.sum(0)*len(x) == q)
            assert np.all(pair[k==1] == int(c*c*(u+(d*d-1)*v)))
            ef = int((k==1).sum())*int(c*c*u)
            assert F(ef,q)==F(n*c**4,q)*u*F(math.comb(n-d,d-1),c)
            p0 = F(ef,q)
            assert p0 >= F(n*c**4,q)*u*(1-(n-1)*a*a)
            assert F(n*n*m[0,0]*c*c,q) == F(n*n*c**4,q)*u
            assert F(int(pair[k==1][0])*len(x)**2,q) == (
                F(n*n*c**4,d*d*q)*(u+(d*d-1)*v))
            # All private outer pairs, not only equal labels
            for h, g in product(range(n), repeat=2):
                acc = x[:,h] @ k @ x[:,g]
                assert acc == m[h,g]
                assert F(n*n*int(acc)*c*c*d,q) <= F(n*n*d,v)
            # Gram eigenvalue identities on the n dimensional side
            gx = x.T @ x
            assert np.array_equal(gx @ gx, m)
            assert np.all(x.T @ k @ k @ x == gx @ gx @ gx)
            assert np.all((gx @ gx @ gx).sum(1)==(d*c)**3)
            pairs += len(x)**2
            paths += n*n*len(x)**2
            count += 1
    return count, pairs, paths


def incidence():
    nrec = 0
    for n in range(4, 260):
        for d in range(2, min(n//2,13)+1):
            a = F(d-1,n-1)
            b = 1+(n-1)*a*a
            c = 2*a+(n-2)*a*a
            q = n*(b*b+(n-1)*c*c)
            r = n*d**4-q
            s = n*n*d**4-2*n*d**4+q
            assert q*s-r*r==n*n*d**4*(n-1)*(1-a)**4
            assert b+(n-1)*c==d*d
            assert q>=n and q<=n*d**4
            assert s<=n*n*d**4
            N=n**10
            assert s/(q*(N-1))<=F(n*d**4,N-1)
            assert (r/q)**2/(N-1) <= F(d**8,N-1)
            assert b*b/(q/n) <= 1
            assert F(math.comb(n-d,d-1),math.comb(n-1,d-1))>=1-(n-1)*a*a
            assert c >= F(1,n)
            theta=(1-a)/d
            assert F((n-1)*d,n-d)*theta==1
            nrec+=1
    rows=[]
    for l in (2,4,8,12,16,40,80,160,320,640,1024):
        d=2**l//l
        n=2**(4*l)
        a=F(d-1,n-1)
        b=1+(n-1)*a*a
        c=2*a+(n-2)*a*a
        q=n*(b*b+(n-1)*c*c)
        loss_cert=1-n*b*(1-(n-1)*a*a)/q
        assert 0<=loss_cert<=1
        def lg(v):
            return (math.log(v.numerator)-math.log(v.denominator))/math.log(n)
        lj=lg(n*n*b/q)
        li=lg(n*n*(b+(d*d-1)*c)/(d*d*q))
        rows.append((l,round(float(loss_cert),8),round(lj,7),round(li,7)))
    assert rows[-1][2]>.999 and rows[-1][3]<.506
    print("INC7 l, defect upper, log ratios",rows[::2])
    return nrec


def opcheck():
    # Explicit injections, both sign sectors. All matrix checks here are numerical.
    from itertools import permutations
    ninj = comp = spec = 0
    for n, d, N in ((4,2,5),(4,2,6),(5,2,6),(5,2,7),(6,3,7)):
        sets = list(combinations(range(n),d))
        x = np.array([[(i in g) for i in range(n)] for g in sets],float)
        k = x @ x.T
        b = x.T / math.comb(n-1,d-1)
        m = b @ k @ b.T
        # V average over all injections
        E = np.zeros((N*N,n*n))
        avg = np.zeros((N*N,len(x)**2))
        for inj in permutations(range(N),n):
            ix = np.array(inj)
            pos = (ix[:,None]*N+ix[None,:]).ravel()
            E[pos,np.arange(n*n)]+=1
            ninj+=1
        E /= math.perm(N,n)
        avg = E @ np.kron(b,b)
        T = E @ np.kron(m,m) @ E.T
        d0 = np.eye(N).ravel()
        R = np.stack((d0/math.sqrt(N),(1-d0)/math.sqrt(N*(N-1))),axis=1)
        q = np.sum(m*m)
        r,s = n*d**4-q,n*n*d**4-2*n*d**4+q
        C = np.array([[q,r/math.sqrt(N-1)],[r/math.sqrt(N-1),s/(N-1)]])/N
        assert np.allclose(R@C@R.T,T,rtol=1e-11,atol=1e-13)
        # Orbit classes = possible intersection sizes
        J = k.ravel()
        P = np.zeros((len(J),len(J)))
        for size in range(d+1):
            v=(J==size).astype(float)
            P+=np.outer(v,v)/np.sum(v)
        G=P@np.kron(k,k)@P
        assert np.allclose(avg @ P,avg,atol=1e-13)
        assert np.allclose(avg@G@avg.T,T,rtol=1e-10,atol=1e-12)
        theta=(n-d)/(d*(n-1))
        zz=np.sqrt(n-1)*(J-d*d/n)/(d-d*d/n)
        zz/=math.sqrt(len(J))
        G/= (d*math.comb(n-1,d-1))**2
        assert np.max(abs(G-1/len(J)-np.outer(zz,zz)*theta**2))<1e-12
        assert np.min(1/len(J)+np.outer(zz,zz)*theta**.5)<0
        for eps in (1e-2,1e-3,1e-5):
            A=(1-eps)*T+eps*np.eye(N*N)
            vals, vec=np.linalg.eigh(A)
            assert vals[0]>0
            H = (vec*np.log(vals))@vec.T
            assert np.min(H[~np.eye(N*N,dtype=bool)])>0
            for s0 in (.03125,.25,.5,1.5,2.5):
                assert np.min((vec*(vals**s0))@vec.T)>0
                spec+=1
        comp+=T.size+G.size
    return ninj,comp,spec

def cycles():
    # Permutation cycle counts, trace powers, lag amplifications.
    from itertools import permutations
    data = [list(t) for t in (
        (F(1),F(1,2)),(F(1),F(2,3),F(1,4)),
        (F(1),F(4,9),F(4,9),F(1,3)))]
    sets=[]
    for m in range(1,9):
        counts = {}
        for a in permutations(range(m)):
            seen=set()
            ns=[0]*m
            for i in range(m):
                j=i
                if j in seen:
                    continue
                length=0
                while j not in seen:
                    length+=1
                    seen.add(j)
                    j=a[j]
                ns[length-1]+=1
            counts[tuple(ns)] = counts.get(tuple(ns),0)+1
        sets.append(counts)
    ctr=0
    for spec,r in product(data, (1,2,3,5,7)):
        z=[sum(q**(l*r) for q in spec) for l in range(1,9)]
        h=[F(1)]+[F(0)]*8
        for q in spec:
            for k in range(1,9):
                h[k]+=h[k-1]*q**r
        assert h[-1]<=1/math.prod(1-q**r for q in spec[1:])
        for m,counts in enumerate(sets,start=1):
            a={ns: F(k,math.factorial(m))*math.prod(z[j]**i for j,i in enumerate(ns)) for ns,k in counts.items()}
            assert sum(a.values())==h[m]
            for i in range(m):
                assert sum(x*ns[i] for ns,x in a.items())==z[i]*h[m-i-1]/(i+1)
                for j in range(m):
                    pred=F(0) if i+j+2>m else z[i]*z[j]*h[m-i-j-2]/((i+1)*(j+1))
                    assert sum(x*ns[i]*(ns[j]-int(i==j)) for ns,x in a.items())==pred
                    ctr+=1
    return sum(math.factorial(i) for i in range(1,9)),ctr


def onebit():
    # Independent high precision estimate for the event with no marks.
    from decimal import Decimal as D, localcontext
    with localcontext() as cnt:
        cnt.prec=70
        t=(D(65).sqrt()-1)/8
        h=D(1)+D(65).sqrt()/4
        psi0=1/(2+2*t*t).sqrt()
        psi1=t*psi0
        assert abs((psi0**2-psi1**2)*2*D(65).sqrt()-1)<D("1E-67")
        def F(k, i, j):
            return (D(k).exp()+(1 if i==j else -1)*D(-k).exp())/2
        psi=lambda i,j: psi0 if i==j else psi1
        L=lambda a,b:sum(psi(a,i)*F(3,i,j)*psi(b,j) for i,j in product(range(2),repeat=2))
        p={(a,x,y,b):F(1,a,x)*F(1,x,y)*F(1,y,b)*L(a,b)
           for a,x,y,b in product(range(2),repeat=4)}
        Z=sum(p.values())
        marks=(-h*3).exp()*Z
        assert marks>1/D(162)
        pin=full=0
        for x,y in product(range(2),repeat=2):
            ps=[[p[a,x,y,b] for b in range(2)] for a in range(2)]
            tot=sum(map(sum,ps))
            det=(ps[0][0]*ps[1][1]-ps[1][0]*ps[0][1])/tot**2
            S=sum(psi(x,i)*psi(i,j)*F(5,j,y) for i,j in product(range(2),repeat=2))
            formula=(F(1,0,0)*F(1,0,1))**2/(260*S*S)
            assert abs(det-formula)<D("1E-65")
            assert det>1/D(260*243**2)
            pin+=tot/Z*8*det**2
            for a,b in product(range(2),repeat=2):
                gain=ps[a][b]*tot/(sum(ps[a])*sum(v[b] for v in ps))
                full+=ps[a][b]/Z*gain.ln()
        assert full>pin and pin*marks>D("2E-12")
        assert D(8)/(162*(260*243**2)**2)>D("1E-16")
        return tuple(float(x) for x in (marks,full,pin*marks))


def sympower(a,m):
    from itertools import permutations
    D=a.shape[0]
    basis=np.array(list(product(range(D),repeat=m)))
    op=np.eye(D**m)
    P=np.zeros_like(op)
    G=np.zeros_like(op)
    ids=np.arange(D**m).reshape([D]*m)
    for p in permutations(range(m)):
        s=ids.transpose(p).ravel()
        P+=op[s]/math.factorial(m)
    for i in range(m-1):
        s=ids.swapaxes(i,i+1).ravel()
        G+=op[s]-op
    powers=a
    for _ in range(m-1):
        powers=np.kron(powers,a)
    assert np.max(abs(powers@G-G@powers))<5.e-13
    assert np.max(abs(powers@P-P@powers))<5.e-13
    assert np.min(np.linalg.eigvalsh(-m**4*G-op+P)) > -1.e-9
    labels=np.sort(basis,axis=1)
    near=np.all(labels[:,None,:]==labels[None,:,:],axis=2)
    expect=near/near.sum(1)[:,None]
    assert np.max(abs(P-expect))<1e-12
    return powers,P,G


def ring():
    # Direct endpoint, cyclic weights and the Radon--Nikodym derivative.
    C=np.array([[0.,1.],[1.,0.]])
    I=np.eye(2)
    Z=np.diag([1.,-1.])
    H=np.kron(C,I)+np.kron(I,C)+np.eye(4)+np.kron(Z,Z)/4
    H0=1+math.sqrt(65)/4
    t=(math.sqrt(65)-1)/8
    psi=np.array([1,t,t,1])/math.sqrt(2+2*t*t)
    assert np.linalg.norm(H@psi-H0*psi)<1e-12
    vals,vec=np.linalg.eigh(H-H0*np.eye(4))
    B=np.array([[3.,1.],[1.,2.]])
    B1=C@B@C
    U=np.kron(B,B)+np.kron(B1,B1)
    assert np.max(abs(np.linalg.eigvalsh(U)-np.sort([11,10,(29+math.sqrt(401))/2,(29-math.sqrt(401))/2])))<1e-10
    nc=0
    for s,m in product((.1,.25,1.,2.5),range(1,5)):
        a=(vec*np.exp(vals*s))@vec.T
        Q,P,G=sympower(a,m)
        prob=psi
        for _ in range(m-1):
            prob=np.kron(prob,psi)
        F0=Q@P
        z0=np.sum(F0*F0)
        h=np.array([1.]+[0.]*m)
        for mu in np.exp(2*s*vals):
            for k in range(1,m+1):
                h[k]+=mu*h[k-1]
        assert abs(z0-h[m])<1.e-9
        e,v=np.linalg.eigh(G)
        active=Q@((v*np.exp(s*m**6*np.where(abs(e)<1e-12,0.,e)))@v.T)
        assert np.min(active)>0
        assert abs(np.linalg.norm(active-F0,ord=2))<math.exp(-s*m*m)+1e-9
        for F1 in (F0,active):
            z=np.sum(F1*F1)
            p=F1*F1/z
            q=F1*np.outer(prob,prob)
            assert np.max(abs(p/p.sum()-p))<1e-11
            assert abs(q.sum()-1)<1e-10
            assert abs((q*q/p).sum()-z)<1e-10
            pa=p.sum(1)
            kld=np.sum(p*np.log(p/q))
            est=math.log(np.trace(F1))+np.sum(pa*np.log(pa/(prob*prob)))
            assert kld<=est+1e-9
            nc+=p.size
    return nc


def main():
    assert __debug__
    assert sys.argv[1:] in ([],["--lean"])
    print("INC3-8 explicit sets, pairs, Cartesian paths",subtable())
    print("INC10-14 rational tables",incidence())
    print("INC9-14 injections, matrix entries, powers",opcheck())
    print("INC18,22 permutation and mixed counts",cycles())
    print("INC25-36 finite endpoints",ring())
    print("INC37 vacuum, CMI, weighted Pinsker",onebit())
    if "--lean" in sys.argv:
        lean()


if __name__=="__main__":
    main()
