"""Offline finite controls for 105. The analytic transfer requires the paper assumptions."""
from fractions import Fraction as F
import json
from hashlib import sha256
from itertools import product
import math
from pathlib import Path
import random
import re

import numpy as np
import split

HERE=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("tests require assertions")


def marks():
    """Exact non-self-adjoint column split. Reverse label differs from label."""
    rng = random.Random(280105)
    count=0
    for n in (2,3,4):
        for j in range(11):
            b = [[rng.randint(1,4) for _ in range(n)] for _ in range(4)]
            # a movable auxiliary positive matrix on two ordered labels, here over 4 nodes
            y = list(product(range(4), repeat=2))
            rng.shuffle(y)
            U = np.array(b,dtype=object)
            p = np.array([[1+(i+j)%3+(5 if j==i else 0) for j in range(4)]
                          for i in range(4)],dtype=object)
            # Ensure a positive semidefinite original step.
            p = p @ p.T
            perm = [y.index((b,a)) for a,b in y]
            C=[np.outer(U[i],U[j])*p[i,j] for i,j in y]
            G=np.array([[int(U[j]@U[r])*p[r,s] for r,s in y] for i,j in y],
                       dtype=object)
            # Use the similarity that divides out the right-end weight.
            Z=np.array([p[i,j] for i,j in y],dtype=object)
            def tr(*ids):
                return int(np.trace(np.linalg.multi_dot([C[i] for i in ids])))
            for i,k in enumerate(perm):
                assert np.array_equal(C[i].T,C[k])
                assert tr(i,k)==G[i,k]*G[k,i]
                for v,w in enumerate(perm):
                    assert G[i,v]*Z[i] == G[w,k]*Z[v]
                    assert tr(i,v,w,k)==G[i,v]*G[v,w]*G[w,k]*G[k,i]
            Q=U.T@p@U
            for L in (2,3,4,5,9,61):
                exact=np.trace(np.linalg.matrix_power(Q,L))
                assert exact==np.trace(np.linalg.matrix_power(G,L))
                weights=[[rng.randrange(3) for _ in y] for _ in range(L)]
                joint=np.linalg.multi_dot([sum(C[i]*row[i] for i in range(len(y)))
                                           for row in weights])
                aux=np.linalg.multi_dot([G*np.array(row,dtype=object)[:,None] for row in weights])
                assert np.trace(joint)==np.trace(aux)
                count+=1
    assert count==198
    print("exact two/four marked densities and weighted cycles",count)


def filter_polynomial():
    rng=random.Random(13207)
    def choose(n,h):
        return math.comb(n,h)
    records=0
    for nu in (1,2,4,8,22):
        for _ in range(3):
            raw=[F(2048-rng.randrange(5)) for _ in range(nu)]
            raw += [F(rng.randrange(12)) for j in range(30)]
            x=sorted((v/sum(raw) for v in raw),reverse=True)
            mean=sum(x[:nu])/nu
            c=[F(1)]
            for z in x[:nu]:
                c=[a-b*(z-mean) for a,b in zip(c+[F(0)],[F(0)]+c)]
            for z in x[:nu]:
                assert sum(a*(z-mean)**(nu-i) for i,a in enumerate(c))==0
            assert c[1]==0 and all(abs(a)<=choose(nu,i)*(x[0]-x[nu-1])**i
                                    for i,a in enumerate(c))
            powers=[sum(t**p for t in x) for p in range(35)]
            th=F(1,2*nu)
            for n in (8,16,31):
                q=[F(0) for _ in range(n+1)]
                for h in range(math.ceil(th*n),n+1):
                    for i in range(n-h+1):
                        q[i+h]+=choose(n,h)*choose(n-h,i)*(-1)**i
                assert sum(abs(u) for u in q)<=3**n
                f=[sum(b*t**j for j,b in enumerate(q)) for t in x]
                assert all(0<=t<=1 for t in f)
                lim=max(1-f[nu-1],f[nu])
                for p in (1,2,3):
                    z=sum(c*powers[j+p] for j,c in enumerate(q))
                    assert z==sum(a**p*v for a,v in zip(x,f))
                    assert abs(z-sum(a**p for a in x[:nu]))<=lim
                    records+=1
    print("cluster moments with separated front and exact root shifts", records)


def gaussian():
    # Move an actual shift in a discrete coloured Gaussian, keep the colour seam.
    from scipy.sparse import csr_matrix
    rng=np.random.default_rng(872661)
    tests=0
    for T,marks,r in ((28,[1,2,25,26],14),(41,[0,1,8,10,34],21),(57,[1,8,14,49],32)):
        for S in (3,5):
            C=np.eye(3)[[2,0,1]]
            I=np.eye(S)
            I3=np.eye(S*3)
            slow=[rng.uniform(0.7,1.4) for t in range(T)]
            def mat(seam,shift):
                W=np.zeros((T,S*3,T,S*3))
                for j in range(T):
                    D=np.kron(np.roll(I,shift,axis=0) if seam==j else I,C if j==T-1 else np.eye(3))
                    W[j,:,j,:]+= (4.5+slow[j])*I3
                    W[j,:,(j+1)%T,:]-=D
                    W[(j+1)%T,:,j,:]-=D.T
                return W.reshape(T*S*3,-1)
            def local(x):
                ix=[i for t in marks for i in range(t*S*3,(t+1)*S*3)]
                return x[np.ix_(ix,ix)]
            A=mat(T-1,0)
            for s in range(1,S):
                B=mat(T-1,s)
                D=np.eye(len(A))
                for t in range(r,T):
                    ids=slice(t*S*3,(t+1)*S*3)
                    D[ids,ids]=np.kron(np.roll(I,-s,axis=0),np.eye(3))
                rot=csr_matrix(D)
                B1=(rot@csr_matrix(B)@rot.T).toarray()
                assert np.allclose(B1,mat(r-1,s))
                M=min(min((t-r)%T,(r-1-t)%T) for t in marks)
                i0,i1=[np.eye(len(A)) for _ in range(2)]
                q0,q1=[csr_matrix(np.eye(len(A))-a/9) for a in (A,B1)]
                for b in range(M+1):
                    assert np.allclose(local(i0),local(i1),atol=1e-13)
                    assert abs(np.trace(i0)-np.trace(i1))<1.e-11
                    i0=q0@i0
                    i1=q1@i1
                assert np.max(np.asarray(abs(q0).sum(axis=1)))<1
                tests+=1
    print("Gaussian time windows, space seam movement with fixed colour seam",tests)


def slope():
    # Quartic potential is exactly differentiated by a simultaneous dilation.
    t=0
    for dim in (3,9,48):
        for ratio in (F(19,21),F(1),F(21,19)):
            b0=F(100)
            b=b0/(ratio*ratio)
            assert b**dim*ratio**(2*dim)==b0**dim
            assert b*ratio**2==b0
            assert b*ratio**4==b0*b0/b
            t+=1
    # A short change of the scale and a cluster averaged with all its weights.
    for h in (1.e-2,1.e-3,1.e-4):
        lp=math.log(2)
        err=abs(((1-h*lp)**(-1/3)-1)/h-lp/3)
        assert err<h
        assert (F(1)-F(1,8)*F(1,2))==F(15,16)
        for beta in (9,160,901):
            e=0.5*math.log(beta)/(1+h)
            w=np.exp(np.array([0.,-h,-h*1.2,-e,-3*e,-12*e]))
            w=w/w.sum()
            approx=w[:3].mean()
            assert abs(math.log(w[0])-math.log(approx))<h
    print("dilation determinant balances and first-order signs",t)


def response():
    # Traces exp(-t H) on finite spectra. Derivative keeps the time ratio fixed.
    rng = np.random.default_rng(9827105)
    h=5e-5
    count=0
    for r in (1,2,4,8):
        for rep in range(12):
            w=np.r_[np.zeros(r),rng.uniform(.1,3.,size=37)] + rng.uniform(.7,1.)
            w=w-w.min()
            for z in (.13,.61,1.,1.5,2.3):
                def lnZ(t,s):
                    return math.log(np.exp(-z*t*math.exp(-s/3)*w).sum())
                def qx(s):
                    a,b,c=[lnZ(t,s) for t in (1,1.5,2)]
                    q=math.exp(2*b-a-c)
                    x=math.exp(2*a-c)
                    return np.array([q*x**(-.25),(4*q-3)/x,q,x])
                def energy(t):
                    p=np.exp(-z*t*w)
                    return w@p/p.sum()
                a,b,c=[energy(t) for t in (1,1.5,2)]
                _,_,q,x=qx(0.)
                eta0=z*q*(a-2*b+c)/(1-q)
                eta1=z*(2*q*(a-b)-a+c)/(1-q)
                # The derivative in CURVATURE is in log u. Here s is log(H/H0).
                dx=-3*(qx(h)-qx(-h))/(2*h)
                assert abs(dx[0]-1.5*x**(-.25)*(1-q)*eta0)<1e-8
                assert abs(dx[1]-6*(1-q)*eta1/x)<1e-8
                count+=1
    for d in (3,8,10,14,24,52,78,248):
        assert 4*(8/9)**(1.5*d)<3
    print("thermal slope and two residuals",count)


def old_budget():
    import statistics
    from scipy.stats import t
    raw=(HERE.parents[1]/'2026-12-10'/'audit51'/'data.json').read_bytes()
    assert sha256(raw).hexdigest()=="ebc9047780c5cc48d4283e76ff6777567641b8966e3e842d8d5b630d2570d87a"
    rows=json.loads(raw)['roots']
    values=[]
    for i,(j,tag,a,b,c,d) in enumerate(rows):
        assert j==i
        values.append((a/2+b/2+c+d)/2)
    assert len(values)==24
    q=statistics.mean(values)+float(t.ppf(.95,23))*statistics.stdev(values)/math.sqrt(24)
    need=(1-math.sqrt(.94636))/(2*12**3+1)
    assert .00016447287008<q<.00016447287009 and 20.91<q/need<20.92
    print("stage 265 old diagnostic only: %.11g vs %.11g, ratio %.5g"%(q,need,q/need))


def labels():
    seen=[]
    for name in "SEGMENTS BANDS TRANSFER PRESSURE SPLIT MOMENTUM SLOPE ROOTS RESPONSE".split():
        data=(HERE/(name+'.md')).read_text()
        for a,b in ((r"\(",r"\)"),(r"\[",r"\]")):
            assert data.count(a)==data.count(b), (name,a)
        seen+=re.findall(r'\\tag\{([0-9]+)\}',data)
    assert list(map(int,seen))==list(range(1,50)), seen
    print("main displayed numbers",len(seen))


if __name__ == '__main__':
    labels()
    old_budget()
    slope()
    response()
    marks()
    filter_polynomial()
    gaussian()
    split.test()
    print("PASS")
