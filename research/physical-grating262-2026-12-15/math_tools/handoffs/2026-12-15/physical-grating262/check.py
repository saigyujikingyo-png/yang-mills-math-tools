"""Offline checks of the GRT finite estimates. No production sampling."""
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
    results = re.findall(r"'Grating262\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Grating262\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 43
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

# Each open kernel is a two-step product. The two occurrences of its record
# use exactly the same product. Unobserved pieces are integrated in pairs.
def kronpair(x,y):
    return np.einsum("ij,kl->ikjl",x,y).reshape(len(x)**2,-1)

def traceK(seq):
    return np.trace(np.linalg.multi_dot(seq))

def split(k,A,I,r):
    x=A@k@A
    u,s,w=np.linalg.svd(x)
    g=float(s@s)
    h=(u[:,:r]*s[:r])@w[:r]
    v=np.array([norm(h)**2,norm(x-h)**2])/g
    t=s[r]*sum(s[:r])/g
    return [I@h@I, k-I@h@I,k],v,t,g

def grating():
    rng=np.random.default_rng(762623)
    samples=atlas=queries=proper=0
    maxcross=0.
    for dim in (2,3,4):
        for trial in range(10):
            K,T=sample(rng,dim,2)
            e,p,s,V,A,I,R=weight(T,1,rng)
            for n in (2,3,4,5):
                bits=np.array(list(product((0,1),repeat=n)))
                order=len(bits)
                w=rng.integers(0,len(K),size=n)
                r=rng.integers(1,dim)
                C=[split(K[j],A,I,r) for j in w]
                Z=np.trace(np.linalg.matrix_power(T,2*n))
                G=np.prod([c[3] for c in C])/Z
                div=max(G,1e-300)
                # Closed paired contraction. No random z integrations.
                both=[np.stack([[kronpair(x,y)@T for y in c[0]] for x in c[0]]) for c in C]
                maps=np.stack([k[bits[:,j,None],bits[None,:,j]] for j,k in enumerate(both)])
                acc=maps[0]
                for t in maps[1:]:
                    acc=acc@t
                gram=np.trace(acc,axis1=-2,axis2=-1)/Z/div
                d=np.diag(gram)
                true=traceK([k[2,2] for k in both])/Z/div
                testclose(gram.sum(),true)
                off=gram-np.diag(d)
                assert np.linalg.eigvalsh(gram).min()>-1e-10
                assert true<1+1e-10 and d.sum()<1+1e-10
                maxcross=max(maxcross,abs(off.sum()))
                for j in range(n):
                    mask=bits[:,j,None]!=bits[None,:,j]
                    assert abs(off[mask]).max() <= C[j][2]+1e-10
                # GRT45: full two-sided PSD check, including off diagonal signs.
                t=np.array([c[1][bits[:,j]] for j,c in enumerate(C)])
                charges=sum(c[2]*np.prod(np.delete(t,j,axis=0),axis=0) for j,c in enumerate(C))
                testclose(charges.sum(),2*sum(c[2] for c in C))
                for sign in (1,-1):
                    assert np.linalg.eigvalsh(np.diag(charges)+sign*off).min()>-1e-9
                assert sum(singular(off))<=sum(charges)+1e-9
                samples+=1
                atlas+=order*order
                # Binary inversion, arbitrary closed linear form on records.
                omega={}
                for subset in range(order):
                    yes=np.all(bits[:,[i for i in range(n) if subset>>i&1]]==0,axis=1)
                    value=d[yes].sum()
                    price=charges[yes].sum()
                    omega[subset]=value
                    testclose(gram[yes][:,yes].sum(),
                              traceK([k[0,0] if subset>>j&1 else k[2,2]
                                      for j,k in enumerate(both)])/Z/div)
                    assert abs(gram[yes][:,yes].sum()-value)<=price+1e-10
                    queries+=1
                    proper+=abs(gram[yes][:,yes].sum()-value)>1e-10
                for idx,b in enumerate(bits):
                    zero=sum(1<<j for j,c in enumerate(b) if c==0)
                    tot=sum(x*(-1)**((sub^zero).bit_count()) for sub,x in omega.items()
                            if sub&zero==zero)
                    testclose(tot,d[idx])
    assert maxcross>1e-6 and proper>10
    return samples,atlas,queries,proper,round(maxcross,8)

def unfold(X,js):
    js=list(js)
    rem=[i for i in range(X.ndim) if i not in js]
    return X.transpose(js+rem).reshape(math.prod(X.shape[i] for i in js),-1)

def parts(n):
    if not n:
        yield ()
        return
    for p in parts(n-1):
        for v in range(max(p,default=-1)+2):
            yield p+(v,)

def edges(b):
    return [j for j in range(len(b)) if b[j]!=b[j-1]]

def regroup(a):
    d={}
    return tuple(d.setdefault(x,len(d)) for x in a)

def linked(n,yes):
    v=list(range(n))
    for i in yes:
        old=v[i]
        new=v[i-1]
        v=[new if j==old else j for j in v]
    return regroup(v)

def factors(rng,n,d,r):
    # Generate actual tensor of open-edge singlets plus node contractions.
    vv=[]
    for j in range(n):
        q,_=np.linalg.qr(rng.standard_normal((d*d,d*d)))
        o,_=np.linalg.qr(rng.standard_normal((d*d,d*d)))
        vv.append(((q*rng.uniform(.35,1,d*d))@o.T).reshape(d*d,d,d))
    hh=[]
    for j in range(n):
        x=rng.standard_normal((d,d))
        u,s,v=np.linalg.svd(x/norm(x))
        lo=(u[:,:r]*s[:r])@v[:r]
        hh.append([lo,x/norm(x)-lo,x/norm(x)])
    # V_i output z_i fed by right D_i and left D_{i+1}.
    def Y(word):
        args=[]
        for i,b in enumerate(word):
            args.extend((hh[i][b],[2*i,2*i+1],vv[i],[2*n+i,2*i+1,2*((i+1)%n)]))
        return np.einsum(*args,list(range(2*n,3*n)),optimize=True)
    return Y,vv,hh

def gap_ticks():
    rng=np.random.default_rng(273492)
    shots=mats=assists=rankcheck=0
    for d,n,nt in ((2,3,15),(3,3,9),(2,4,11),(2,5,4)):
        for j in range(nt):
            r=1+j%(d-1)
            Y,vv,hh=factors(rng,n,d,r)
            allY=Y([2]*n)
            for p in parts(n):
                J=edges(p)
                heads=[0 if i in J else 2 for i in range(n)]
                lo=Y(heads)
                h=0*lo
                for t,i in enumerate(J):
                    w=[2]*n
                    for a in J[:t]:
                        w[a]=0
                    w[i]=1
                    item=Y(w)
                    h+=item
                    cut=[a for a in range(n) if p[a]==p[i]]
                    ss=singular(unfold(item,cut))
                    assert max(ss)<=1/math.sqrt(r+1)+1e-10
                    mats+=1
                testclose(allY,lo+h)
                for group in set(p):
                    A=[a for a in range(n) if p[a]==group]
                    mx=unfold(lo,A)
                    assert np.linalg.matrix_rank(mx,1e-10)<=r**len(J)
                    rankcheck+=1
                    if max(p)==1:
                        M=unfold(allY,A)
                        N=r**len(J)
                        val=sum(singular(M)[:N]**2)
                        assert val+1e-10>=norm(lo)**2+2*np.sum(lo*h)
                        assert val<=norm(lo)**2+2*len(J)*math.sqrt(N/(r+1))*norm(allY)+1e-10
                shots+=1
            # GRT25 and lower construction at edge 1, auxiliary vertex n-1.
            lo=Y([2,0]+[2]*(n-2))
            diff=allY-lo
            u,s,v=np.linalg.svd(vv[-1].reshape(d*d,d*d))
            W=u@v
            z=lo@W
            testclose(norm(z),norm(lo))
            S=(v.T*s)@v
            f=S.reshape(d,d,d,d).transpose(0,2,1,3).reshape(d*d,d*d)
            U,v,V=np.linalg.svd(f)
            for q in (1,2,d*d):
                short=((U[:,:q]*v[:q])@V[:q]).reshape(d,d,d,d).transpose(0,2,1,3).reshape(d*d,d*d)
                eps=singular(S-short)[0]
                z1=lo@W@np.linalg.solve(S,short)
                assert norm(z-z1)<=eps+1e-10
                for i in range(d*d):
                    assert np.linalg.matrix_rank(unfold(z1[...,i],[0]),1e-10)<=q*r
                for count in [1,2,4]:
                    M=rng.uniform(.1,1,(d*d*count,d*d))*rng.choice([-1,1],(d*d*count,d*d))
                    M/=singular(M)[0]
                    res=np.moveaxis(diff@M.T,-1,0)
                    sc=sum(sum(singular(unfold(x,[0]))[:q]**2) for x in res)
                    assert sc<=q/(r+1)+1e-9
                    assists+=1
    return shots,mats,rankcheck,assists

def bridge_tests():
    rng=np.random.default_rng(932211)
    cycled=odd=polys=0
    for n in range(2,6):
        for repeat in range(13):
            K,T=sample(rng,n,1)
            e,p,s,V,A,I,R=weight(T,1,rng)
            C=[split(k,A,I,rng.integers(1,n)) for k in K]
            # Entire signed w record, no product factorisation.
            f=rng.uniform(-1,1,(len(K),len(K)))
            Q=np.zeros_like(T)
            for a,b in product(range(len(K)),repeat=2):
                low=C[a][0][0]
                Q+=f[a,b]*kronpair(low,low)@T@kronpair(K[b],K[b])
            X=T@Q@T
            Z=np.trace(np.linalg.matrix_power(T,5))
            D0=sum(c[3] for c in C)**2
            assert max(singular(X))<=D0+1e-10
            T2=T@T
            a=T2@T2@T
            H=root(a+1e-13*np.eye(len(T)),.5)/np.sqrt(Z)
            rootnorm=singular(H)[0]
            for j in range(1,5):
                d=2*j+1
                word=Q@np.linalg.matrix_power(T2@Q.T@T2@Q,j)@T2
                testclose(np.trace(word),np.trace(X@np.linalg.matrix_power(X.T@X,j)))
                testclose(np.trace(np.linalg.matrix_power(a,d))/Z,
                          np.trace(np.linalg.matrix_power(H,2*d))/rootnorm**(4*j))
                odd+=1
            for j in range(1,8):
                Y=sum((-1)**(t+1)*math.comb(j,t)*(X@np.linalg.matrix_power(X.T@X,t))/D0**(2*t)
                      for t in range(1,j+1))
                testclose(X-Y,X@np.linalg.matrix_power(np.eye(n*n)-X.T@X/D0**2,j))
                assert sum(singular(X-Y))<=D0*sum(e**.25)*(4*j)**(-.25)+1e-10
                polys+=1
            # Noncommutative, nonsymmetric probe away from the small regime.
            B=rng.normal(size=(n,n))
            B/=singular(B)[0]
            for j in range(1,11):
                Y=sum((-1)**(t+1)*math.comb(j,t)*np.trace(B@np.linalg.matrix_power(B.T@B,t))
                      for t in range(1,j+1))
                assert abs(np.trace(B)-Y)<=sum(np.sqrt(singular(B)))*(4*j)**(-.25)+1e-9
                cycled+=1
    return odd,polys,cycled


def likelihood():
    rng=np.random.default_rng(918770)
    tests=cuts=0
    for repeat in range(97):
        n=4
        d=2
        K,T=sample(rng,d,1)
        _,_,_,_,A,I,_=weight(T,1,rng)
        L=[split(K[j],A,I,1)[0] for j in rng.integers(0,len(K),size=n)]
        # Contract open kernels into all true gap observations.
        def gap(word):
            M=[L[j][mode]@K for j,mode in enumerate(word)]
            return np.einsum("iab,jbc,kcd,lda->ijkl",*M,optimize=True)
        pos=gap([2]*n)
        scale=norm(pos)
        pos/=scale
        p=pos**2
        B=list(product([0,1],repeat=n))
        choices=[gap(w)/scale for w in B]
        testclose(pos,sum(choices))
        # Three tests of pairs, all other gaps conditioned. Vary selected tests.
        for c in (.005,.04,.09,.15):
            pairs=[(0,1),(0,2),(1,3)]
            scores=[]
            for i,j in pairs:
                rr=p.sum(axis=i,keepdims=True)
                cc=p.sum(axis=j,keepdims=True)
                m=p.sum(axis=(i,j),keepdims=True)
                s=p*m/(rr*cc)
                scores.append(s>np.exp(c))
                for f,g in zip(np.moveaxis(np.where(s>np.exp(c),pos,0),(i,j),(-2,-1)).reshape(-1,4,4),
                               m.ravel()):
                    assert singular(f)[0] <= np.sqrt(g)*np.exp(-c/2)+1e-11
                    tests+=1
            event=sum((x.astype(int)<<i) for i,x in enumerate(scores))
            mask=[]
            for b in B:
                a=linked(n,[i for i,x in enumerate(b) if x])
                mask.append(sum((int(a[i]==a[j])<<h) for h,(i,j) in enumerate(pairs)))
            gram=np.array([x.ravel() for x in choices])
            gram=gram@gram.T
            mass=[np.sum(p[event==i]) for i in range(8)]
            good=[i for i,x in enumerate(mass) if x>1e-10]
            for a in range(1,1<<len(good)):
                picked=[e for j,e in enumerate(good) if a>>j&1]
                compatible=[any(y&x==x for x in picked) for y in mask]
                need=sum(mass[j] for j in picked)
                hit=np.isin(event,picked)
                allow=gram[compatible][:,compatible].sum()
                bad=0.
                for ok,Y in zip(compatible,choices):
                    if not ok:
                        bad+=abs((pos*Y*hit).sum())
                assert need<=bad+math.sqrt(max(need*allow,0))+1e-10
                assert need<=2*bad+allow+1e-10
                cuts+=1
    return tests,cuts


def refine(p,q):
    return all(len({q[i] for i in range(len(q)) if p[i]==a})==1 for a in set(p))

def join(p,q):
    v=list(p)
    for i in range(len(p)):
        old=v[i]
        new=v[q.index(q[i])]
        v=[new if a==old else a for a in v]
    return regroup(v)

def joint():
    blocks=con=products=compares=0
    for n in range(2,8):
        drawings=list(parts(n))
        seen=set(linked(n,[j for j in range(n) if b>>j&1]) for b in range(1<<n))
        for p in drawings:
            j=edges(p)
            a=linked(n,[r for r in range(n) if r not in j])
            assert edges(a)==j and refine(a,p)
            assert (p in seen)==(p==a)
            blocks+=1
            for b in seen:
                assert refine(b,p)==refine(b,a)
                compares+=1
        for p,q in product(seen,repeat=2):
            assert join(p,q) in seen
            con+=1
    for n in range(2,6):
        for p,q,h in product(parts(n),repeat=3):
            assert refine(join(p,q),h)==(refine(p,h) and refine(q,h))
            pq=regroup(list(zip(p,q)))
            assert refine(h,pq)==(refine(h,p) and refine(h,q))
            products+=1
    return blocks,compares,con,products

def monotone():
    rng=np.random.default_rng(96015)
    zs=con=0
    for n in range(2,11):
        for _ in range(8):
            V,_=np.linalg.qr(rng.normal(size=(n,n)))
            x=np.sort(rng.uniform(.1,1,n))[::-1]
            x[:max(1,n//3)]=1
            v=rng.integers(0,5,size=n)
            cs=[]
            for l in range(1,9):
                S=(V*(x**l))@V.T
                q=np.array([[norm(S[v==a][:,v==b])**2 for b in range(5)] for a in range(5)])
                testclose(q.sum(),sum(x**(2*l)))
                cs.append(q)
                for _ in range(7):
                    f=rng.uniform(-1,1,5)
                    W=V.T@(V*f[v,None])
                    testclose(f@q@f,np.sum((W**2)*np.outer(x**l,x**l)))
                    zs+=1
            while cs:
                for m in cs:
                    assert min(np.linalg.eigvalsh(m))>-1e-10
                    con+=1
                cs=[a-b for a,b in zip(cs,cs[1:])]
    # A crossing vector violates GRT37 on an unrestricted single wall.
    for n in range(2,15):
        X=np.zeros((n,n,n,n))
        X[:,0,:,0]=np.eye(n)/math.sqrt(n)
        testclose(singular(unfold(X,[0,2]))[0],1)
        testclose(singular(unfold(X,[0])),np.ones(n)/math.sqrt(n))
    return zs,con,13


def rational():
    exact=0
    for x in (F(i,87) for i in range(88)):
        for m in range(1,51):
            assert 4*m*x*x*(1-x*x)**(4*m)<=1
            y=sum((-1)**(j+1)*math.comb(m,j)*x**(2*j+1) for j in range(1,m+1))
            assert x-y==x*(1-x*x)**m
            exact+=1
    return exact

if __name__=='__main__':
    for fun in (grating,gap_ticks,bridge_tests,likelihood,joint,monotone,rational):
        print('GRT',fun.__name__,fun(),flush=True)
    if '--lean' in sys.argv:
        lean()
        print('GRT Lean OK')
