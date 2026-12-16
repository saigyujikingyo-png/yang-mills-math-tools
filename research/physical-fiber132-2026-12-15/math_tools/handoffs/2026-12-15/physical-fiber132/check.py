"""Independent finite tests of FR1-21.  Reads no production samples."""
import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import itertools as it
import math
from collections import Counter,defaultdict
from fractions import Fraction as Q
from random import Random
import numpy as np

rng=Random(20261216)
counts=Counter()
err=0.0

def chk(tag, b):
    if not b:
        raise AssertionError(tag)
    counts[tag]+=1

def expect(p,f):
    return sum(p[x]*f[x] for x in p)

def dot(p,f,g):
    return sum(p[x]*f[x]*g[x] for x in p)

def sub(f,g):
    return {x:f[x]-g[x] for x in f}

def add(f,g,c):
    return {x:f[x]+c*g[x] for x in f}

def heat(p,f,block):
    mass,obs=defaultdict(int),defaultdict(int)
    def key(x):
        return tuple(a for i,a in enumerate(x) if i not in block)
    for x,v in p.items():
        a=key(x)
        mass[a]+=v
        obs[a]+=f[x]*v
    return {x:obs[key(x)]/mass[key(x)] for x in p}

def witness():
    # Two endpoints can each be resampled at arbitrary speed.
    N=7
    nodes=range(N)
    for j in range(10):
        lam=Q(10000**(j%4),j+1)
        edge=[(i,i+1) for i in range(N-1)]+[(0,2),(4,6)]
        weights=[[rng.randint(1,11) for _ in range(4)] for _ in edge]
        raw={x:math.prod(w[2*x[i]+x[k]] for (i,k),w in zip(edge,weights))
             for x in it.product(range(2),repeat=N) if not j%2 or x[0]==1}
        p={x:Q(v,sum(raw.values())) for x,v in raw.items()}
        f={x:Q(rng.randint(-9,9),10) for x in p}
        blocks=[(0,1),(2,),(3,),(4,),(5,6)]
        w=[1,1,Q(1,2),0,0]
        rates=[lam,1,1,1,lam]
        h=[sub(f,heat(p,f,a)) for a in blocks]
        def L(z):
            return {x:sum(r*t*o[x] for r,t,o in zip(rates,z,h)) for x in p}
        tot=L([1]*len(blocks))
        a=L(w)
        lhs=dot(p,a,a)-dot(p,L([x*x for x in w]),tot)
        rhs=0
        for i,k in it.combinations(range(5),2):
            z=dot(p,h[i],h[k])
            rhs-=rates[i]*rates[k]*(w[i]-w[k])**2*z
            if k-i>1:
                r=sub(h[k],heat(p,h[k],blocks[i]))
                chk("non_neighbor_exact",z==dot(p,r,r))
        chk("FR1_exact",lhs==rhs and rhs<=Q(1,4)*dot(p,f,tot))
        reader={x:Q(sum(x[2:5]),3) for x in p}
        rate=Counter()
        choices=[(0,1,5,6),(0,1),(5,6),(2,4),(3,),(4,),(2,)]
        for n in (1,5,9,25):
            g=reader
            for _ in range(n):
                block=rng.choice(choices)
                g=heat(p,g,block)
                rate.update(block)
            budget=max(rate[i] for i in (2,3,4))
            d=2*dot(p,reader,sub(reader,g))
            E=sum(dot(p,reader,sub(reader,heat(p,reader,(i,)))) for i in (2,3,4))
            chk("FR15_exact",0<=d<=4*budget*E)
            rate.clear()

def spectral():
    global err
    # Pair interactions, pin an outer spin, then sum over one hidden spin.
    for n in (5,6,7,8):
        states=np.array(list(it.product([-1.,1.],repeat=n)))
        outer=[0,n-1]
        for sub in (1,2,3):
            for beta in (.05,.43,1.27):
                s=states
                energy=np.sum(s[:,:-1]*s[:,1:],axis=1)+(.2*sub-1)*s[:,0]
                prob=np.exp(beta*energy)*np.cosh((sub*.17+s[:,-1])*.7)
                prob/=prob.sum()
                root=np.sqrt(prob)
                def embed(inds):
                    code=np.zeros(len(s),dtype=int)
                    for i in inds:
                        code=2*code+(s[:,i]>0)
                    B=np.eye(code.max()+1)[code]*root[:,None]
                    return B/np.linalg.norm(B,axis=0)
                H=[]
                for i in range(n):
                    mask=1<<(n-1-i)
                    other=np.arange(len(s))^mask
                    deg=prob+prob[other]
                    Qm=np.diag(prob[other]/deg)
                    Qm[np.arange(len(s)),other]=-root*root[other]/deg
                    H.append(Qm)
                L=sum(H)
                la,V=np.linalg.eigh(L)
                a=min(2,sub)
                A=embed(range(a))
                B=embed(range(n-a,n))
                U,sig,W=np.linalg.svd(A.T@B)
                d=n-2*a+1
                for i,t in enumerate(sig[1:],start=1):
                    if t<1e-8:
                        continue
                    v=A@U[:,i]+B@W[i]
                    coef=V.T@v
                    ratio=np.sum(coef[1:]**2/la[1:])/(v@v)
                    # In a line there are two neighboring edges per site.
                    test=d*d*t/(2*(1-t))
                    chk("paired_inverse",ratio+1e-8>=test)
                    chk("rank_window",la[i]*test<=1+1e-8)
                F=s[:,0]*root
                G=s[:,-1]*root
                r=1/(n-1)**2
                z=np.linalg.solve(L+r*np.eye(len(s)),F)
                v=r*z
                defect=(F-v)@(F-v)+(v@L@v)/r
                err=max(err,abs(F@(F-v)-defect))
                chk("FR13_mass",defect<=2*np.sum((F-G)**2)+1e-9)
                chk("peak_precision",abs(la[0])<1e-9 and la[1]>0)
    chk("numeric_residual",err<1e-11)

def grids():
    for j in range(1,27):
        r=1<<j
        dist=Q(0)
        for l in range(j+2):
            a=r//(1<<l)
            k=min(a,r-1)
            pair=r*(1+2*k)-k*(k+1)
            # Four-dimensional dyadic shells, ordered pairs, no diagonal.
            mass=Q(pair**4-r**4,r**8)
            chk("FR7_cube",0<=mass<=Q(81,16**l))
            dist+=mass
            if r<=8:
                n=sum(1 for i in range(r) for t in range(r) if abs(i-t)<=a)
                chk("pair_count",n==pair)
        chk("FR8_log",dist<=Q(81*16,15))
        for w in (Q(1,4),Q(1,32),Q(1,128)):
            ell=w/8
            k0=(int(8/ell)).bit_length()
            k=j+k0
            size=Q(1,2*(1<<k))
            chk("frozen_geometry",size<=ell/(8*r))
            for l in range(j+1):
                b=ell/(1<<l)
                t=(int(1/b)).bit_length()-1
                chk("CP5_margin",1<=b*2**t<2 and 2**t*size<=1)

def lists():
    for k in range(50):
        M=rng.randrange(3,13)
        n=rng.randrange(2,9)
        m=rng.randrange(1,M)
        values=[[rng.randrange(1,190) for j in range(n)] for i in range(M)]
        z=sum(map(sum,values))
        joint=[[Q(t,z) for t in v] for v in values]
        p=list(map(sum,joint))
        q=list(map(sum,zip(*joint)))
        eps=Q(k%8+1,10)
        U=range(M)
        A=range(n)
        L=[sorted(U,key=lambda i:-joint[i][a])[:m] for a in A]
        T=[[i for i in L[a] if joint[i][a]*m>=eps*q[a]] for a in A]
        s=sum(joint[i][a] for a in A for i in L[a])
        ss=sum(joint[i][a] for a in A for i in T[a])
        use=[sum(q[a] for a in A if i in T[a]) for i in U]
        power=sum(t*t for t in use)/m
        chk("trimming",0<=s-ss<=eps and all(eps*use[i]<=m*p[i] for i in U))
        chk("FR17_mean",power<=m*max(p)/eps)
        mean=[[sum(joint[i][a] for a in A if t in T[a])/p[i] for t in U]
              for i in U]
        cost=sum(p[i]*sum(v*v for v in mean[i]) for i in U)/m
        chk("FR11_energy",cost>=ss*ss/m)
        Y=sorted(U,key=lambda i:-p[i])
        for l in range(M):
            tail=Y[l:]
            left=sum(p[i]*mean[i][i] for i in tail)
            res=sum(p[i]*sum(mean[i][t]**2 for t in tail) for i in U)
            chk("FR11_projection",left**2<=res and (ss-left)**2<=l*max(p))
        total=Q(0)
        for i in U:
            for a in A:
                for b in A:
                    if not set(T[a]).intersection(T[b]):
                        total+=joint[i][a]*joint[i][b]/p[i]
        chk("FR19_meeting",total<=2*(1-ss))

def main():
    witness()
    spectral()
    grids()
    lists()
    for name,num in sorted(counts.items()):
        print(name,num)
    print("fiber132",sum(counts.values()),"finite checks; float residual",err)

if __name__=="__main__":
    main()
