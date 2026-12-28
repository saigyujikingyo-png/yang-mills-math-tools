"""Finite tests S4–7, S11, S13, S14, ordinary density ratios and corner assignments."""
import itertools as it
import math
import numpy as np
rng=np.random.default_rng(267)
worst={}
def leq(x,y,k):
    d=float(np.max(np.asarray(x)-np.asarray(y)))
    worst[k]=max(worst.get(k,-np.inf),d)
    assert d<5.e-10,(k,d)
def eq(x,y,k):
    leq(np.abs(np.asarray(x)-np.asarray(y)),0,k)

def check_sampling():
    for _ in range(60):
        c,m,a,b=2,3,11,8
        pi=rng.dirichlet(np.ones(m),c)
        A=rng.lognormal(0,3,(c,m,a))
        B=rng.lognormal(0,3,(c,m,b))
        B/=B.sum(-1,keepdims=True)
        L=A[:,:,:,None]*B[:,:,None,:]
        norm=(L*pi[:,:,None,None]).sum()
        A/=norm
        L/=norm
        p=np.einsum("cz,czab->cab",pi,L)
        R=L/p[:,None]
        h=rng.random(p.shape)
        f=h*np.sqrt(p)
        for n in [1,2,3,4]:
            # The decisions for separate public records c can be coupled arbitrarily.
            # Use the same list of index tuples for each c and its own weights.
            ED=np.zeros_like(p)
            ED2=np.zeros_like(p)
            for ii in it.product(range(m),repeat=n):
                pi_n=pi[:,ii].prod(1)
                d2=L[:,ii].mean(1)
                D=np.sqrt(d2)
                ED+=pi_n[:,None,None]*D
                ED2+=pi_n[:,None,None]*d2
                A0=A[:,ii].sum(1)/n
                lam=A[:,ii]/n/A0[:,None,:]
                raw=np.round(lam*7)
                lam0=raw/raw.sum(1,keepdims=True)
                err=np.max(np.sum(np.abs(lam-lam0),axis=1))
                Dhat=np.sqrt(np.einsum("cia,cib->cab",lam0,B[:,ii])*A0[:,:,None])
                eq((Dhat**2).sum(),d2.sum(),"S7norm")
                leq(np.sum((D-Dhat)**2),err*d2.sum(),"S7net")
            eq(ED2,p,"S6expectation")
            leq(ED,np.sqrt(p),"S6Jensen")
            for C in [.01,.2,.7,1.,2.,3.,10.]:
                G=np.einsum("cz,czab->cab",pi,R*(R<=C))
                leq(np.sqrt(p)*(G-math.sqrt(C/n)),ED,"S6point")
                leq(np.sum(h*p*G),np.sum(f*ED)+math.sqrt(C/n),"S6weighted")
                leq(np.sum(h*p*G),np.sum(f*ED)+math.sqrt(C/n)*np.sum(h*p),"S6sharper")

def log_dict(j):
    total=j.sum()
    j=j/total
    allidx=set(range(j.ndim))
    cache={}
    def lp(s):
        if s not in cache:
            cache[s]=np.log(j.sum(tuple(allidx-set(s)),keepdims=True))
        return cache[s]
    def info(a,b,s):
        a,b,s=map(frozenset,(a,b,s))
        assert not (a&b or a&s or b&s)
        return lp(a|b|s)+lp(s)-lp(a|s)-lp(b|s)
    return info

def check_identity():
    t=np.indices([2]*8)
    # a,c,d,U,Z,V,F0,G0.
    A,C,B=(0,3),(1,4),(2,5)
    Q=(3,5)
    U,Z,V=(3,),(4,),(5,)
    F,G=(0,6),(2,7)
    c=(1,)
    W=c+F+G
    def fact(idx):
        return rng.lognormal(0,2,[2]*len(idx))[tuple(t[i] for i in idx)]
    for _ in range(640):
        j=fact(A+C+(6,))*fact(B+C+(7,))*fact(A+B)
        I=log_dict(j)
        J=I(Z,Q,W)
        left=I(Z,U,c+F)
        right=I(Z,V,c+G)
        eq(I(U+F,V+G,C),I(A,B,C),"S13factor")
        eq(J,left+right+I(A,B,C)-I(F,G,C)-I(U,V,W)-I(U,G,c+F)-I(V,F,c+G),"S13")
        eq(I(U,V,W),J-I(Z,V,W+U)+I(U,V,C+F+G)-I(U,Z,W+V),"S13reverse")
        eq(I(A,B,C),I(F,G,C)+I(U,G,C+F)+I(V,F,C+G)+I(U,V,C+F+G),"S13return")
        # S14. H are two corner lines, X,Y are the private parts.
        H,X,Y,inner,L,R=(0,1),(2,),(3,),(4,),(5,),(6,7)
        j=fact(H+X+Y+inner)*fact(H+X+Y+L+R)
        I=log_dict(j)
        eq(I(X+L,Y+R,H+inner),I(X,Y,H+inner)+I(X+L,Y+R,H)-I(X,Y,H)
           -I(L,inner,H+X)-I(R,inner,H+Y),"S14")

def check_kernel():
    for _ in range(128):
        d=rng.integers(4,30)
        B=rng.exponential(size=(d,d))
        B=B @ B.T
        B/=np.linalg.eigvalsh(B)[-1]
        v,U=np.linalg.eigh(B)
        V=B*rng.random(B.shape)
        g=np.diag(U.T @ V @ U)
        a=np.diag(np.abs(U).T @ V @ np.abs(U))
        leq(g,a,"S11lower")
        leq(a-g,1-v,"S11upper")
        leq(a,1,"S11norm")
        # Profiles at different circumferences and fractional filling.
        z=np.maximum(v,1.e-15)
        m=rng.uniform(.05,.95)*np.sum(z**4)
        for t in [1.,4.,7.]:
            order=np.argsort(-z if t<=4 else z)
            rem=m
            sol=0.
            for i in order:
                pay=min(rem,z[i]**4)
                sol+=pay*z[i]**(t-4)
                rem-=pay
                if rem<=0: break
            # Enumerate a minimizer more stably via the dual supporting slope
            # instead of trusting a solver on tiny powers.
            slope=z[i]**(t-4)
            eq(sol,slope*m+np.minimum(z**t-slope*z**4,0).sum(),"S3dual")


def check_multipoint():
    for _ in range(120):
        d=int(rng.integers(4,15))
        base=rng.exponential(0.04,(d,d))
        base=(base+base.T)/2
        H=np.diag(base.sum(0))-base
        w,Q=np.linalg.eigh(H)
        keep=np.sort(rng.choice(d,int(rng.integers(1,d)),replace=False))
        restrict=np.ix_(keep,keep)
        b=np.linalg.eigvalsh(H[restrict])
        leq(w[:len(keep)],b,'S20minmax')
        def heat(t):
            return ((Q*np.exp(-w*t)) @ Q.T)[restrict]
        m=np.sum(np.exp(-4*b))
        caps=np.exp(-4*w)
        x=np.zeros(d)
        x[:len(b)]=np.exp(-4*b)
        lo,hi=0.,1.
        for i in range(80):
            z=(lo+hi)/2
            if np.minimum(z,caps).sum()<m: lo=z
            else: hi=z
        v=np.minimum(z,caps)
        eq(np.sum(v),m,'S18target')
        for T in (1.,4.,5.,9.):
            lower=np.sum(np.exp(-T*b))
            if T>4:
                p=T/4
                leq(p*z**(p-1)*(x-v),x**p-v**p,'S18tangent')
                leq(np.sum(v**p),lower,'S18cost')
            gaps=T*rng.dirichlet(np.ones(7))
            product=np.eye(len(b))
            for g in gaps: product=product @ heat(g)
            leq(lower,float(np.trace(product)),'S18irregular')
            old=np.inf
            for n in (1,2,4,8,16,32,64):
                actual=float(np.sum(np.linalg.eigvalsh(heat(T/n))**n))
                leq(lower,actual,'S18regular')
                leq(actual,old,'S18nesting')
                old=actual

if __name__=="__main__":
    check_sampling()
    check_identity()
    check_kernel()
    check_multipoint()
    print("60 posterior tables, 1680 truncation tests")
    print("640 two-block identities incl. corner rows, 128 signed-eigenvector arrays")
    print("120 finite semigroups, 480 irregular spacings, 3360 regular subdivisions")
    print("worst discrepancy",max(worst.values()))
    print(worst)
