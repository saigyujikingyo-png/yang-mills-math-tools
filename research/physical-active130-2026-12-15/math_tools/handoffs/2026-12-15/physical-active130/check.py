"""Deterministic finite checks for AC and R. The continuum inputs are hypotheses."""
import os
for _key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_key] = "1"
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
import math
from pathlib import Path
import subprocess
import sys
import numpy as np

C = Counter()
maximum = 0.

def chk(x, what):
    if not x:
        raise AssertionError(what)
    C[what] += 1

def close(x, y, what, eps=2.e-10):
    global maximum
    err = float(np.max(np.abs(np.asarray(x)-y))) / max(1., float(np.max(np.abs(y))))
    maximum = max(maximum, err)
    chk(err < eps, what)

def transfer():
    # Symmetric continuous-time kernels. Scalar c is not shifted in D.
    r = np.random.default_rng(3027742)
    for m in (3, 5, 9, 14):
        for _ in range(8):
            w = r.integers(1, 5, size=(m,m)).astype(float) / (3*m)
            L = (w+w.T)/2
            L = np.diag(L.sum(axis=0))-L
            L += np.diag(r.random(m)*0.02)
            ev, u = np.linalg.eigh(L)
            E = ev-ev[0]
            c = 0.8
            lam = c-E
            T = 26.
            K = lambda t: (u*np.exp(-t*E)) @ u.T
            Norm = float(np.exp(-T*E).sum())
            f = np.sqrt(np.diag(K(T))/Norm)
            chk(np.all(f>0), 'AC10')
            for t in (.91, 2.4, 5., 13.):
                k = K(t)
                true = k*K(T-t)/Norm
                signed = k*K(T)/Norm
                arm = f[:,None]*k*f
                chk((arm >= signed-2e-14).all(), 'AC11 order')
                B = (np.exp(-(T-t)*E)-np.exp(-T*E)).sum()/Norm
                chk(np.abs(true-signed).sum()<=B+1e-13, 'AC11 cost')
                chk(np.abs(arm-signed).sum()<=1-np.trace(K(T+t))/Norm+1e-13, 'AC11 cost')
            # Thick report on a two-step interval, including integration of its middle state.
            W = K(.14)
            W2 = W@W
            cases = r.integers(0, 5, size=(m,m,m))
            weight = W[:,:,None]*W[None,:,:]
            A = np.array([((cases==i)*weight).sum(axis=1) for i in range(5)])
            close(A.sum(axis=0), W2, 'AC19 integration')
            for mats in (A, A.transpose(0,2,1)):
                V = mats @ f
                g = V@V.T
                close(g.sum(axis=1), V@(W2@f), 'AC19 sums')
                chk(np.linalg.eigvalsh(g)[-1] <= max(g.sum(axis=1))+1e-13, 'AC19 Schur')
                chk(np.linalg.eigvalsh(np.einsum('ijk,ijl->kl',mats,mats))[-1] <= 1+1e-12,'AC20 contraction')
                for i in range(5):
                    base = np.outer(f,W2@f)*mats[i]
                    for j in range(min(m,3)):
                        for s in range(m):
                            x = np.outer(u[:,j],u[:,s])*mats[i]
                            a = np.divide(x*x, base, out=np.zeros_like(x), where=base>0)
                            chk(a.sum()*math.exp(-T*E[j])/Norm<=1+1e-12, 'R6 Cauchy')
            H = r.uniform(-1,1,(5,5))
            a = np.einsum('ij,iba,jab->ab',H,np.array([u.T@v@u for v in A]),np.array([u.T@v@u for v in A]))
            for t in (2,4,7,13):
                x = sum(H[i,j]*np.trace(A[i]@K(t-.28)@A[j]@K(T-t-.28)) for i,j in product(range(5),repeat=2))/Norm
                y = np.exp(-(t-.28)*E)@a@np.exp(-(T-t-.28)*E)/Norm
                close(x,y,'R5 complete joint test')

def diff(poly1,poly2):
    ans = {}
    for k,a in poly1.items():
        for l,b in poly2.items():
            ans[k+l] = ans.get(k+l,Q(0))+a*b
    return ans

def arithmetic():
    # r_j are exp(delta(c-E_j)). x is exp(delta(E_i-E_j)).
    for m in range(1,6):
        for roots in combinations(range(3,10),m):
            op = {0:Q(1)}
            floor = Q(1)
            rr = [Q(k,2) for k in roots]
            for r in rr:
                d = {-1:Q(1),0:-(r+1/r),1:Q(1)}
                op=diff(diff(op,d),d)
                floor *= (r+1/r-2)**2
            chk(sum(op.values())==floor>0,'R7 inverse denominator')
            for r in rr:
                for x in (r,1/r):
                    chk(sum(v*x**k for k,v in op.items())==0,'R7 mass')
                    chk(sum(k*v*x**k for k,v in op.items())==0,'R7 double root')
            for x in (Q(2,5),Q(6,5),Q(13,9)):
                chk(sum(v*x**k for k,v in op.items())==math.prod((x+1/x-r-1/r)**2 for r in rr),'R7 multiplier')
            for N in (3,5,7,16):
                q = np.eye(N)
                for r in rr:
                    d = np.roll(np.eye(N),1,axis=0)+np.roll(np.eye(N),-1,axis=0)-float(r+1/r)*np.eye(N)
                    q=(q@d)@d
                v = np.arange(N,dtype=float)**2+1
                close(q@v,sum(float(w)*np.roll(v,k) for k,w in op.items()),'R7 wrap',3e-9)
        for a in range(12,201):
            x=Q(a,50)
            z=x**8-5*x**4+4*x**3
            chk(0<=z==x**3*(x-1)**2*(x**3+2*x*x+3*x+4)<=10*max(1,x**4)*x*x*(x-1)**2,'R short trace')

def torus():
    # The skew seam of order 2j survives. The two periods have exactly the same cell index.
    for j,a in product(range(1,19),[8,16,32,64,128]):
        T=j*a
        def det(x,y): return x[0]*y[1]-x[1]*y[0]
        X=(a,-a//2)
        Y=(T,T//2)
        chk(det(X,Y)==a*T and tuple(y-j*x for x,y in zip(X,Y))==(0,T),'AC8 ordered periods')
        chk(T//math.gcd(a//2,T)==2*j,'AC8 seam order')
        for b in (a,a//2,a//4):
            p=(b//2,b//2)
            t=(-T,T)
            chk(det(p,t)==b*T and tuple(y+2*T//b*x for x,y in zip(p,t))==(0,2*T),'AC9 cell index')
    # Direct enumeration of an Ising test on the skew quotient, including the twist.
    for b,T in ((2,4),(4,4),(2,6),(4,2)):
        if 2*T%b: continue
        # Z^2 generated by (b/2,b/2) and (-T,T); ordinary coordinates twisted in time.
        a=b//2
        def costs(idx):
            k=np.arange(1<<(b*T),dtype=np.uint32)
            s=0
            for x,y in product(range(a),range(2*T)):
                for v,w in ((x+1,y),(x,y+1)):
                    s+=((k>>idx(x,y))^(k>>idx(v,w)))&1
            return np.bincount(s)
        z=costs(lambda x,y: (x%a)*2*T+(y-(x//a)*a)%(2*T))
        t=costs(lambda x,y: ((x+y)%b)*T+((y-x-((x+y)%b))//2)%T)
        chk(np.array_equal(z,t),'AC9 untwist Ising polynomial')
        if b==4 and T==4:
            plain=costs(lambda x,y:(x%a)*2*T+y%(2*T))
            chk(not np.array_equal(z,plain),'AC9 final translation needed')

def spherical():
    # Positive blocks have real signs on offblock pairs. A rotated projection includes negative entries.
    r = np.random.default_rng(767619)
    for m in range(3,14):
        n=4*m
        basis=np.zeros((n,m))
        for j in range(m):
            x=r.uniform(.2,1,4)
            basis[4*j:4*j+4,j]=x/np.linalg.norm(x)
        C0=basis@basis.T
        for step in (.002, .034, .31):
            w=r.normal(size=(n,m))*step/math.sqrt(n)
            u=np.linalg.qr(basis+w)[0]
            P=u@u.T
            l=np.diag(P)
            w=np.outer(l,l)
            theta=P/np.sqrt(w)
            gamma=(np.arange(n)[:,None]//4==np.arange(n)[None,:]//4)
            close((w*theta**2).sum(),m,'R12 weighted orthogonality')
            chk(np.all(1-theta<=2*(1-theta**2)+theta**2*(1-theta)+1.e-12),'R12 cosine')
            # The masses need not be exactly one in the perturbed case.
            phi=(np.sqrt(l)[:,None]*(np.arange(n)[:,None]//4==np.arange(m)))
            phi/=np.linalg.norm(phi,axis=0)
            close(np.linalg.norm((np.eye(n)-P)@phi)**2,.5*np.linalg.norm(P-phi@phi.T)**2,'R12 trace identity')
            uniform=basis@np.ones(m)/math.sqrt(m)
            z=r.normal(size=n)
            z=abs(z/np.linalg.norm(z))
            for b in (.3,1,2,4):
                y=np.minimum(z,b*uniform)
                tail=y-C0@y
                chk(np.dot(tail,tail)<=np.dot(z,tail)+1e-13,'R14 truncation')
        for c in (.1,.55,2.):
            gen=np.ones((m,m))*c/m
            for eps in (.03,.27,.54):
                W=basis@(np.eye(m)+gen*(math.expm1(eps*c)/c))@basis.T
                W+=(np.eye(n)-C0)*math.exp(-1/eps)
                chk(W.min()>0.,'AC4 positive kernel')
                D=W.copy()
                D[gamma]=0
                close(D@uniform,uniform*math.expm1(c*eps)*(1-1/m),'AC4 off block')
                for k in range(1,7):
                    y=C0@(uniform*r.uniform(-1,1,n))
                    chk(np.linalg.norm(np.linalg.matrix_power(W-np.eye(n),k)@y)<= math.expm1(eps*c)**k+1e-12,'AC6 iteration')
                v=W*math.exp(-eps*c)
                for j in range(m):
                    sl=slice(4*j,4*j+4)
                    R=v[sl,sl]
                    e=basis[sl,j]
                    dev=np.linalg.norm(R-np.outer(e,e),2)
                    chk(1-e@R@e<=c*eps+1e-13,'R16 nonescape')
                    for k in (3,8,15,23):
                        surv=e@np.linalg.matrix_power(R,2*k-1)@e
                        chk(1-surv<=(2*k-1)*(1-e@R@e)+1e-13,'R18 survival')
                        F=r.uniform(0,1,4)
                        F-=np.sum(F*e**2)
                        th=(-1)**k*.47
                        D=np.exp(th*F/2)
                        A=D[:,None]*R*D[None,:]
                        bound=e@(D**2*e)+math.exp(abs(th))*dev
                        chk(np.linalg.eigvalsh(A)[-1]<=bound+1e-13,'R19 Chernoff')
                        upper=math.exp(abs(th))*bound**(k-1)
                        x=e@(D[:,None]*np.linalg.matrix_power(A,k-1)*D[None,:])@np.linalg.matrix_power(R,k)@e
                        chk(x<=upper+1e-12,'R19 chain cost')
    rows=np.array([[a,b,c,12-a-b-c] for a,b,c in product(range(13),repeat=3) if a+b+c<=12])
    F=(rows[:,:,None]>np.arange(12)).reshape(len(rows),-1).astype(int)
    m=F@F.T
    tv=np.abs(rows[:,None,:]-rows[None,:,:]).sum(axis=-1)
    chk(np.all(2*m==24-tv),'AC21 linear TV feature')
    for k in (1,3,7,28,53):
        X=(m/12.)**k
        chk(X.min()>=0 and np.all(1-X<=k*tv/24+1e-13),'AC21 power')
        chk(np.all(X<=np.exp(-k*tv/24)+1e-13),'AC21 upper')

def redteam():
    # Cyclic character aliases, translated with a quarter-period interval.
    for n in (16,32,64,128):
        L=np.arange(3*n//8,5*n//8+1)
        for J in ((0,1,-1,n//2),(0,n//2-1,n//2,n//2+1),(1,2,3,4)):
            V=np.exp(2j*np.pi*np.outer(L,J)/n)
            gram=V.conj().T@V/len(L)
            chk(np.linalg.eigvalsh(gram)[0]>0,'AC14 finite character Gram')
    # Positive time semigroup with an identical full label on both spatial strips.
    # Its limiting right derivative cannot extend evenly.
    for h in (3,8,24,70):
        c=math.log(2)
        K = lambda t: np.eye(h)*2.**(-t)+(1-2.**(-t))*np.ones((h,h))/h
        T=52.
        for t in (.02,.6,1,4):
            z=np.diag(K(t))@np.diag(K(T-t))/np.trace(K(T))
            close(z, (1-1/h)*math.exp(-c*t)+1/h,'time-only obstruction',1e-11)
        chk(2*c*(1-1/h)>.9,'missing even extension')
    for n in range(1,20):
        for i in range(1,21):
            z=Q(i,20)
            v=z**n
            chk((1-v)<=n*(1-z),'R18 integral')

def core():
    transfer()
    arithmetic()
    torus()
    spherical()
    redteam()
    for k in sorted(C):
        print(k,C[k])
    print('AC130 assertions',sum(C.values()),'largest scaled residual',float(maximum))
    subprocess.run([sys.executable,'-I','-B',str(Path(__file__).resolve().with_name('peak.py'))],check=True)
    extra=Path(__file__).resolve().parent.parent/'physical-cuts130'/'neutral.py'
    for case in (extra, extra.parent.parent/'physical-grid130'/'select_grid.py'):
        subprocess.run([sys.executable,'-I','-B',str(case)],check=True)

if __name__=='__main__':
    core()
