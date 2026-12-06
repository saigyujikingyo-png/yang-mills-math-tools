"""ETD09: exact finite algebra/geometry controls; selected floating diagnostics.
Not an interacting continuum Wilson entropy estimate or Lean verification.
"""
from fractions import Fraction as F
from itertools import product
from math import prod, log, sqrt, cos, sin, pi
import random

rng=random.Random(20261206)

def parity_distribution(rs):
    e,o=F(1),F(0)
    for r in rs:e,o=e*r+o,e+o*r
    return e,o

def r123():
    c1=c2=c3=0
    for _ in range(256):
        rs=[F(rng.randint(1,30),rng.randint(1,30)) for i in range(rng.randint(1,7))]
        bs=[(r-1)/(r+1) for r in rs]; p=prod(bs)
        e,o=parity_distribution(rs)
        assert (e-o)/(e+o)==p
        actual=[];ref=[]
        for signs in product((1,-1),repeat=len(rs)):
            s=prod(signs);w=prod((1+z*b)/2 for z,b in zip(signs,bs));actual.append(w);ref.append((s,w/(1+s*p)))
        assert sum(actual)==1 and sum(w for _,w in ref)==1 and sum(s*w for s,w in ref)==0
        assert 1-p*p>=max(1-b*b for b in bs)
        c1+=1
        L=F(rng.randint(1,15),1)
        if L==1:L=F(2)
        rs2=[r*F(rng.randint(1,int(L)),rng.randint(1,int(L))) for r in rs]
        e2,o2=parity_distribution(rs2)
        assert 1/L<=(e2/o2)/(e/o)<=L
        a=abs(bs[0]);b=abs(bs[-1]);assert (a+b)/(1+a*b)<=1
        c2+=1
        us=[min(r,1/r) for r in rs];ell=sum(us)
        assert p*p*(1+4*ell)<=1
        assert 1/ell<=sum(1/u for u in us)/(len(us)**2)
        c3+=1
    print('R1 optimal fair parity identities',c1,'R2 rational odds stability',c2,'R3 reserve and inverse-moment checks',c3)

def lattice(N0,N1,n,N3):
    # Open time (2), periodic spatial (0,1,3). Distinct positive links at period two.
    V=list(product(range(N0),range(N1),range(n+1),range(N3)))
    N=[N0,N1,n+1,N3]
    def shift(x,i):y=list(x);y[i]=(y[i]+1)%N[i];return tuple(y)
    edges={(x,i) for x in V for i in range(4) if i!=2 or x[2]<n}
    faces=[]
    for x in V:
        for i in range(4):
            for j in range(i+1,4):
                if 2 in (i,j) and x[2]==n:continue
                es=((x,i),(shift(x,i),j),(shift(x,j),i),(x,j))
                assert all(e in edges for e in es) and len(set(es))==4
                faces.append((x,i,j,es))
    return V,edges,faces,shift

def r4():
    facechecks=relocs=merges=0
    for N0,N1,n,N3,width in [(2,2,2,4,2),(2,3,3,6,3),(3,2,2,6,2)]:
        V,edges,faces,shift=lattice(N0,N1,n,N3)
        # Skeleton includes endpoints, and non-3 links in separator planes.
        def owner(e):
            x,i=e
            if x[2]==n or (x[2]==0 and i!=2):return None
            if i!=3 and x[3]%width==0:return None
            return x[3]//width
        for _,i,j,es in faces:
            own={owner(e) for e in es}-{None}
            assert len(own)<=1;facechecks+=1
        for _ in range(32):
            marks=[rng.randrange(2) for j in range(N3)];canonical=[];g=[0]*N3
            for z in range(0,N3,width):
                target=[sum(marks[z:z+width])%2]+[0]*(width-1)
                canonical+=target
                v=0
                for j in range(width):
                    g[z+j]=v;v^=marks[z+j]^target[j]
                assert v==0
            for x in V:
                if x[2]!=n:continue
                z=x[3];assert marks[z]^g[z]^g[(z+1)%N3]==canonical[z]
                if z%width==0:assert g[z]==0
            # The top gauge also changes incident last temporal links only at internal z.
            relocs+=1
    # Exact abstract hidden-skeleton conditional cancellation and entropy convexity
    for _ in range(128):
        ps=[F(rng.randint(-9,9),10) for j in range(5)]
        ws=[F(rng.randint(1,20)) for _ in ps];ws=[w/sum(ws) for w in ws]
        q=sum(w*p for w,p in zip(ws,ps))
        C=lambda p:-.5*log(1-float(p*p))
        assert C(q)<=sum(float(w)*C(p) for w,p in zip(ws,ps))+1e-12
        merges+=1
    print('R4 actual cylinder separation faces',facechecks,'seam relocations',relocs,'conditional entropy diagnostics',merges)

def r5():
    # Use exact angles in units of pi. Actual abelian subgroup attains the SU2 lower bound.
    checks=angles=0
    for n,w in product(range(1,7),repeat=2):
        for theta in (F(1),F(1,2),F(2,3)):
            for mark in range(w):
                phi=theta/w;g=[F(0)]
                for z in range(w):g.append(g[-1]+phi-(theta if z==mark else 0))
                assert g[-1]==0
                U3={(t,z):theta*t/(n*w) for t in range(n+1) for z in range(w)}
                U2={(t,z):F(0) for t in range(n) for z in range(w+1)}
                for z in range(w):U3[n,z]+=g[z]-g[z+1]
                for z in range(w+1):U2[n-1,z]-=g[z]
                assert all(U3[0,z]==0 and U3[n,z]==(theta if z==mark else 0) for z in range(w))
                assert all(U2[t,0]==U2[t,w]==0 for t in range(n))
                for t,z in product(range(n),range(w)):
                    curv=U2[t,z]+U3[t+1,z]-U2[t,z+1]-U3[t,z]
                    assert curv==theta/(n*w);checks+=1
    for _ in range(256):
        a=[rng.randint(0,50) for j in range(rng.randint(1,30))];s=sum(a)
        if not s:continue
        vals=[pi*x/s for x in a];N=len(a)
        assert sum(1-cos(x) for x in vals)>=N*(1-cos(pi/N))-1e-12;angles+=1
    print('R5 exact uniform-flux plaquettes',checks,'angular minimum diagnostics',angles)

def mul(a,b):
    x,u,v,w=a;y,j,k,l=b
    return (x*y-u*j-v*k-w*l,x*j+y*u+v*l-w*k,x*k+y*v+w*j-u*l,x*l+y*w+u*k-v*j)

def r6():
    n=0
    for s,t in product((-1,1),repeat=2):
        a=(0,s,0,0);b=(0,0,t,0)
        assert mul(mul(mul(a,b),(0,-s,0,0)),(0,0,-t,0))==(-1,0,0,0)
    for _ in range(256):
        x,y=[rng.uniform(-pi,pi) for j in range(2)]
        a=(cos(x),sin(x),0,0);b=(cos(y),0,sin(y),0);ai=(cos(x),-sin(x),0,0);bi=(cos(y),0,-sin(y),0)
        q=mul(mul(mul(a,b),ai),bi)
        assert abs(q[0]-(1-2*sin(x)**2*sin(y)**2))<2e-14;n+=1
    # Exact polynomial mixed symmetric difference identity for monomials.
    # (1/2) integral_-a^a (a-|t|) f''(t)dt = [f(a)+f(-a)]/2 - f(0).
    c=0
    for i,j in product(range(1,10),repeat=2):
        a=F(3,5);b=F(7,11)
        def integral(k,r):
            if k==1 or k%2:return F(0)
            return 2*k*(k-1)*(r*r**(k-1)/(k-1)-r**k/k)
        val=integral(i,a)*integral(j,b)/4
        assert val==(a**i*b**j if i%2==j%2==0 else 0);c+=1
    print('R6 commutator corners 4 exact; scalar checks',n,'mixed polynomial integral identities',c)

def hard_core(xs):
    a,b=F(1),F(1)
    for x in xs:a,b=b,b+x*a
    return b

def r7():
    n=0;w=F(1,40);MA=F(1,10)
    # sigma=a=log2, KP <= 3*.1 < log2. Distinct endpoint mark supports.
    for N in (2,4,8,16,32,64):
        for _ in range(32):
            mid=[F(rng.randint(0,40),1600) for j in range(N)]
            x,y=[F(rng.randint(0,40),1600) for j in range(2)]
            z,t=[F(rng.randint(0,40),1600) for j in range(2)]
            Z=[]
            for a,b in product((0,1),repeat=2):
                v=mid.copy();v[0]=x if a else y;v[-1]=z if b else t;Z.append(hard_core(v))
            R=Z[0]*Z[3]/(Z[1]*Z[2]);bound=4*MA/F(2**((N-1)//2))
            assert abs(R-1)/min(R,1)<=bound;n+=1
    print('R7 exact mixed marked hard-core path checks',n)

def r8():
    n=0
    # Rational cos/sin pairs for an exact Hellinger-affinity reference.
    for _ in range(128):
        ps=[];a=[];weights=[]
        for j in range(rng.randint(1,8)):
            u=F(rng.randint(1,9),10);ps.append((1-u*u)/(1+u*u));a.append(2*u/(1+u*u));weights.append(F(rng.randint(1,20)))
        weights=[w/sum(weights) for w in weights];A=sum(w*s for w,s in zip(weights,a));nu=[w*s/A for w,s in zip(weights,a)]
        assert sum(nu)==1 and all(s*s+p*p==1 for s,p in zip(a,ps))
        b=sum(w*p for w,p in zip(weights,ps));assert b*b+A*A<=1
        KL=sum(float(v)*log(float(v/w/s)) for v,w,s in zip(nu,weights,a))
        assert abs(KL+log(float(A)))<1e-12;n+=1
    print('R8 exact normalized affinity controls',n,'KL logs floating')

def r9():
    # Finite validation only, not a uniform entropy input.
    import numpy as np
    n=0
    for N in (2,3,5,9):
        for _ in range(16):
            g=rng.uniform(.05,.95);r=rng.uniform(.05,.95);m=rng.randint(1,5)
            Q=(1-g)*np.eye(N)+g*np.ones((N,N))/N
            S=r*Q
            # On uniform finite law, entropy <= log N. k=1-r, D=-.5 log(1-r^2).
            C=log(N);D=-.5*log(1-r*r);K=C+D;c=.5*np.exp(-2*K)
            bound=min(1/(4*m),c/(2*(1+sqrt(m))**2))
            assert 1-np.linalg.eigvalsh(S)[-1]+1e-12>=bound;n+=1
    print('R9 finite entropy-smoothed operator diagnostics',n)

def mm(A,B):return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]

def r10():
    n=0
    for _ in range(256):
        p=[F(rng.randint(1,30)) for j in range(5)];p=[w/sum(p) for w in p]
        w=[F(rng.randint(-10,10),10) for j in p];z=sum(a*b for a,b in zip(p,w))
        assert 1-z*z==sum(a*(1-b*b) for a,b in zip(p,w))+sum(a*b*(x-y)**2 for a,x in zip(p,w) for b,y in zip(p,w))/2;n+=1
    Q=[[F(1,3)]*3 for _ in range(3)];S=[[F(3,10) if i==j else -F(2,15) for j in range(3)] for i in range(3)]
    R=[[abs(v) for v in row] for row in S];S2=mm(S,S);R2=mm(R,R)
    assert sum(R[0])==F(17,30) and sum(map(abs,S2[0]))==F(1,4)
    assert S2[0][1]<0 and abs(S2[0][1])<R2[0][1]
    # S eigenvalues 1/30,13/30,13/30; full center lift positive PSD by Fourier decomposition.
    assert all(abs(S[i][j])<Q[i][j] for i in range(3) for j in range(3))
    print('R10 exact signed two-path variance controls',n,'one-step absolute bound',F(17,30),'two-step absolute norm sqrt',F(1,2),'true norm',F(13,30))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    r123();r4();r5();r6();r7();r8();r9();r10()
