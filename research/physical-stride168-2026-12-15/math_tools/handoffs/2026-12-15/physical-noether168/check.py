#!/usr/bin/env python3
"""Round 168. Self-contained standard-library audit. All certificate tests use exact integers or fractions."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, factorial, lcm
from random import Random

rng = Random(168)
counts = {}


def verify(key, cond):
    if not cond:
        raise AssertionError((key, counts.get(key, 0)))
    counts[key] = counts.get(key, 0) + 1


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def scl(t, x):
    return tuple(t*a for a in x)


def add(x, y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x, y):
    return tuple(a-b for a,b in zip(x,y))


def cross(x,y):
    a,b,c=x
    u,v,w=y
    return b*w-c*v,c*u-a*w,a*v-b*u


one = (1,0,0,0)
zero = (0,0,0,0)
axes = [(0,1,0,0),(0,0,1,0),(0,0,0,1)]


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def bar(x):
    return x[0],-x[1],-x[2],-x[3]


def adj(x,u):
    return mul(mul(x,(0,)+u),bar(x))[1:]


def qsample():
    q = list(rng.choice([(4,3,0,0),(4,2,2,1)]))
    rng.shuffle(q)
    return tuple(F(rng.choice((-1,1))*a,5) for a in q)


def rev(C):
    return tuple(-i for i in reversed(C))


def sign(i):
    return 1 if i>0 else -1


def W(U,C):
    q=one
    for t in C:
        q=mul(q,U[t] if t>0 else bar(U[-t]))
    return q


def jet(U,C,dx,dy=None):
    """Mixed jet along x,y in exponential coordinates, including inverse edges."""
    dy=dx if dy is None else dy
    q=one
    r=s=t=zero
    for e in C:
        a=U[abs(e)]
        x=dx.get(abs(e),zero)
        y=dy.get(abs(e),zero)
        b,c,d=mul(x,a),mul(y,a),scl(-dot(x,y),a)
        if e<0:
            a,b,c,d=map(bar,(a,b,c,d))
        q,r,s,t=(mul(q,a),add(mul(r,a),mul(q,b)),add(mul(s,a),mul(q,c)),
                 add(add(mul(t,a),mul(r,c)),add(mul(s,b),mul(q,d))))
    return q[0],r[0],s[0],t[0]


def cuts(C):
    return [(abs(e),sign(e),k+(e<0)) for k,e in enumerate(C)]


def cutdata(U,C):
    return [(e,s,W(U,C[k:]+C[:k])) for e,s,k in cuts(C)]


def gamma(a,b):
    return sum(F(s*t,2)*(mul(A,bar(B))[0]-mul(A,B)[0])
               for e,s,A in a for g,t,B in b if e==g)


def delta_neg(U,C):
    a=W(U,C)[0]
    d=3*len(C)*a
    for (e,s,i),(g,t,j) in combinations(cuts(C),2):
        if g!=e:
            continue
        A=W(U,C[i:j])
        B=W(U,C[j:]+C[:i])
        verify("Mandelstam",2*A[0]*B[0]==a+mul(A,bar(B))[0])
        d+=2*s*t*(4*A[0]*B[0]-a)
    return d


def shifted(x,i,d,L):
    y=list(x)
    y[i]=(y[i]+d)%L
    return tuple(y)


def lattice(L):
    ids={}
    def edge(x,i):
        return ids.setdefault((x,i),len(ids)+1)
    def path(x,*ss):
        out=[]
        for s in ss:
            i=abs(s)-1
            y=shifted(x,i,sign(s),L)
            out.append(sign(s)*edge(x if s>0 else y,i))
            x=y
        return tuple(out)
    def face(x,i,j):
        return path(x,i+1,j+1,-i-1,-j-1)
    return ids,face,path


def test_circuits():
    L=8
    o=(0,)*4
    ids,face,path=lattice(L)
    p=face(o,0,1)
    q=face(o,0,2)
    h=face(o,2,3)
    neg=path(o,-1,2,1,-2)
    rect=path(o,1,1,2,2,-1,-1,-2,-2)
    long=path(o,*([1]*L))
    words=[p,rev(p),p+p,p+q,p+rev(q),rev(p)+q,p+h,neg+p,rect,q+h+rev(q),
           p+rev(p),rev(p)+p,p+q+rev(p)+rev(q),long,long+p,rev(long)+neg,p*3,
           path(o,1,-1,-3,3),()]
    support=set(ids)
    incident=set()
    for x,i in support:
        for j in range(4):
            if i!=j:
                for a in (x,shifted(x,j,-1,L)):
                    incident.add(face(a,min(i,j),max(i,j)))
    for e in (ids[k] for k in support):
        verify("six staples",sum(e in map(abs,P) for P in incident)==6)
    beta=F(13,4)
    for mode in ("su2","circle"):
        U={i:(qsample() if mode=="su2" else (F(rng.choice((3,-3)),5),
              F(rng.choice((-4,4)),5),0,0)) for i in ids.values()}
        coords={(e,j):{e:a} for e in (ids[k] for k in support) for j,a in enumerate(axes)}
        force={k:-sum(jet(U,P,x)[1] for P in incident if k[0] in map(abs,P))
               for k,x in coords.items()}
        pcs={P:cutdata(U,P) for P in incident}
        samples=[]
        for C in words:
            keys=[k for k in coords if k[0] in map(abs,C)]
            j={k:jet(U,C,coords[k]) for k in keys}
            a=W(U,C)[0]
            d=-sum(v[3] for v in j.values())
            z=sum(v[1]*force[k] for k,v in j.items())
            cj=cutdata(U,C)
            verify("N16 kinetic",delta_neg(U,C)==d)
            verify("N16 drift",z==-sum(gamma(cj,b) for b in pcs.values()))
            verify("orientation",all(gamma(cj,b)==gamma(cj,cutdata(U,rev(P)))
                                     for P,b in pcs.items() if gamma(cj,b)))
            f=F(d)/beta+z
            if mode=="circle":
                nc={e:C.count(e)-C.count(-e) for e,_ in keys}
                u1=sum(v*v for v in nc.values())*a
                extra=2*len(C)*a
                for (e,s,l),(g,t,r) in combinations(cuts(C),2):
                    if e==g:
                        A=W(U,C[l:r])
                        B=W(U,C[r:]+C[:l])
                        extra+=4*s*t*mul(A,bar(B))[0]
                verify("U(1) diagonal",u1==-sum(v[3] for k,v in j.items() if k[1]==0))
                verify("U(1) drift",z==sum(v[1]*force[k] for k,v in j.items() if k[1]==0))
                verify("U(1) correction",d-u1==extra)
            samples.append((a,f,j,cj))
        for (a,f,j,c),(b,g,k,d) in combinations(samples,2):
            total=F(0)
            for key in j.keys()|k.keys():
                _,da,_,dda=j.get(key,(a,0,0,0))
                _,db,_,ddb=k.get(key,(b,0,0,0))
                total+=-(dda*b+2*da*db+a*ddb)/beta+(da*b+a*db)*force[key]
            verify("N18 product",total==f*b+a*g-2*gamma(c,d)/beta)
        verify("self-drift",gamma(cutdata(U,p),cutdata(U,p))==4*(1-W(U,p)[0]**2))
    # Four large rectangle holonomies recover one elementary plaquette.
    for i,j in combinations(range(4),2):
        def R(a,b):
            s,t=i+1,j+1
            return path(o,*([s]*a+[t]*b+[-s]*a+[-t]*b))
        for a,b in product([2,3],repeat=2):
            S=lambda n:R(a+1,n)+rev(R(a,n))
            C=S(b+1)+rev(S(b))
            c=face(shifted(shifted(o,i,a,L),j,b,L),i,j)
            U={i:qsample() for i in ids.values()}
            verify("joint rectangle",W(U,C)[0]==W(U,c)[0])


def bareiss_inertia(M, singular=False):
    """Rational symmetric elimination by scaling to an integer matrix first."""
    n=len(M)
    scale=lcm(*(q.denominator for row in M for q in row))
    M=[[int(scale*q) for q in row] for row in M]
    pos=neg=zer=0
    last=1
    for i in range(n):
        pivot=M[i][i]
        if not pivot:
            if singular and all(M[i][k]==0 for k in range(i,n)):
                zer+=1
                continue
            raise ArithmeticError(("Need pivot",i))
        if pivot*last>0:
            pos+=1
        else:
            neg+=1
        for j in range(i+1,n):
            for k in range(j,n):
                t=pivot*M[j][k]-M[j][i]*M[i][k]
                v,r=divmod(t,last)
                if r:
                    raise ArithmeticError("nonintegral division")
                M[j][k]=M[k][j]=v
        last=pivot
    return pos,neg,zer


def near(x,L):
    return {shifted(x,i,d,L) for i in range(4) for d in (-1,1)}


def direction(e):
    return next(i for i in range(4) if e[0][i]!=e[1][i])


def ell(e,h,L):
    links=[(x,y) for x in e for y in h if y in near(x,L)]
    if len(links)!=1:
        return F(1)
    a=direction(links[0])
    if a==direction(e) and a!=direction(h):
        return F(20,23)
    if a!=direction(e) and a==direction(h):
        return F(9,8)
    return F(1)


def test_shell(e,L,full):
    # Dirichlet test with all exterior edges kept.
    S={}
    for c in e:
        for i,t in product(range(4),(-1,1)):
            z=shifted(c,i,t,L)
            if z not in e:
                S[z]=(i==direction(e),shifted(z,i,t,L))
    W={w for _,w in S.values()}
    verify("14+14",len(S)==len(W)==14 and not set(S)&W)
    for z,(ax,w) in S.items():
        ns=near(z,L)-set(e)
        verify("straight",ns&W=={w} and near(w,L)&set(S)=={z})
        verify("match",len(ns&set(S))==int(not ax) and len(near(w,L)&W)<=1)
        rest=ns-{w}
        charge=sum((1+int(v in S))/ell(e,(z,v),L) for v in rest)
        u=F(1,9) if ax else F(1,10)
        charge+=(1-u)**2/ell(e,(z,w),L)+8*u*u
        verify("row cost",charge==(F(701,90) if ax else F(39,5)))
        for t in ns:
            h=(z,t)
            a=ell(e,h,L)
            b=ell(h,e,L)
            verify("transpose pairs",a==b==1 or {a,b}=={F(20,23),F(9,8)})
        verify("free terminal",all(ell(e,(w,t),L)==1 for t in near(w,L)-{z}))
    if not full:
        return
    # Independent 42-colour-coordinate Gram. Unit quaternions include
    # rotations that do not preserve any common colour direction.
    support=set(S)|W
    Fedges={tuple(sorted((z,t))) for z in support for t in near(z,L) if t not in e}
    U={h:qsample() for h in sorted(Fedges)}
    def tr(x,y,u):
        q=U[tuple(sorted((x,y)))]
        return adj(q if x<y else bar(q),u)
    E={}
    for j,(z,(ax,w)) in enumerate(S.items()):
        E[z]=[(3*j+i,a[1:]) for i,a in enumerate(axes)]
        E[w]=[(i,scl(F(1,9 if ax else 10),tr(w,z,u))) for i,u in E[z]]
    n=42
    M=[[F(39,5) if i==j else F(0) for j in range(n)] for i in range(n)]
    for x,y in Fedges:
        t=ell(e,(x,y),L)
        cols=E.get(x,[])+[(i,scl(-1,tr(x,y,u))) for i,u in E.get(y,[])]
        for i,u in cols:
            for j,v in cols:
                M[i][j]-=dot(u,v)/t
    p,q,z=bareiss_inertia(M,True)
    verify("42x42 dual PSD",q==0 and p+z==42)


def test_geometry():
    for L in (6,8,9,15):
        for i in range(4):
            for bits in product((0,1),repeat=3):
                x=bits[:i]+(0,)+bits[i:]
                test_shell((x,shifted(x,i,1,L)),L,bits==(0,0,0))
    # Inverse weights and exact Schur comparison. Search denominators <= 24.
    A={F(p,q) for q in range(1,25) for p in range(1,q)}
    B={F(p,q) for q in range(1,25) for p in range(q+1,2*q)}
    best=(F(0),0,0)
    viable=0
    for a,b in product(sorted(A),sorted(B)):
        if a+b>=2 or (1-a)*(b-1)>3*(2-a-b):
            continue
        viable+=1
        cap=max(6/a+F(8,9),7+8/(1+8*b))
        best=max(best,(1+1/cap,a,b))
    verify("weight search",best[0]>=F(44,39))
    print("rational search:",viable,"feasible. Best (constant, weights)",*[str(i) for i in best])
    for x,y in product(range(-12,13),repeat=2):
        verify("N3 weighted square",x*x+y*y+3*(x-y)**2-F(20,23)*x*x-F(9,8)*y*y
               ==F(1,184)*(24*x-23*y)**2)
    verify("N5 improvements",F(44,39)-F(9,8)==F(1,312)
           and F(361,273)-F(37,28)==F(1,1092))



def test_cube():
    L=8
    ids,face,_=lattice(L)
    cell=list(product((0,1),repeat=4))
    P=[face(x,i,j) for x in cell for i,j in combinations(range(4),2)
       if x[i]==x[j]==0]
    U={i:qsample() for i in ids.values()}
    edges={i:(x,shifted(x,a,1,L)) for (x,a),i in ids.items()}
    verify("2^4 counts",len(edges)==32 and len(P)==24 and len(cell)==16)
    dc={}
    dd={}
    for j,p in enumerate(P):
        a=[(abs(e),c) for e in p for c in range(3)]
        def d(r):
            return {r[0]:axes[r[1]]}
        dc[j]={r:jet(U,p,d(r))[1] for r in a}
        dd[j]={(r,t):jet(U,p,d(r),d(t))[3] for r in a for t in a if r<=t}
    flat=[(e,c) for e in edges for c in range(3)]
    b={r:0 for r in flat}
    H={(r,s):0 for r in flat for s in flat}
    for j,p in enumerate(P):
        # Smooth gauge-invariant scalar on the actual open 2^4 cell.
        c=W(U,p)[0]
        w=F(1+(7*j)%9,5)
        for r,u in dc[j].items():
            b[r]+=2*w*c*u
        for (r,t),v in dd[j].items():
            d=2*w*(c*v+dc[j][r]*dc[j][t])
            H[r,t]+=d
            if r!=t:
                H[t,r]+=d
    face_of={e:next(j for j,p in enumerate(P) if e in map(abs,p)) for e in edges}
    chi={e:(3+F(W(U,P[j])[0]))/4 for e,j in face_of.items()}
    rhs={e:tuple(b[e,c] for c in range(3)) for e in edges}
    chiH={(r,t):chi[r[0]]*u for (r,t),u in H.items()}
    diff={(r,t):F(b[r])*dc[face_of[r[0]]].get(t,0)/4 for r,t in H}
    Hw={k:chiH[k]+diff[k] for k in H}
    a1b=sum(H[k]*diff[k] for k in H)
    verify("mixed derivative retained",a1b!=0 and
           sum(H[k]*Hw[k] for k in H)==sum(H[k]*chiH[k] for k in H)+a1b)
    print("mixed derivative on 2^4:",a1b)
    for iscut,K in enumerate((H,Hw)):
        for x,a in product(cell,axes):
            z=a[1:]
            gauge={}
            Frow={}
            for e,(u,v) in edges.items():
                if x not in (u,v):
                    continue
                out=z if x==u else adj(U[e],z)
                for c in range(3):
                    gauge[e,c]=out[c] if x==u else -out[c]
                Frow[e]=scl(chi[e] if iscut else 1,cross(out,rhs[e]))
            for r in flat:
                q=sum(K[r,t]*d for t,d in gauge.items() if K[r,t])
                verify("N1 raw and cut",q==Frow.get(r[0],(0,0,0))[r[1]])
        J=T=n=skew=0
        for (r,t),h in K.items():
            n+=h*h
            if r[0]==t[0]:
                J+=h*h
            elif set(edges[r[0]])&set(edges[t[0]]):
                T+=h*h
            if r<t:
                skew+=(h-K[t,r])**2
        verify("N2 raw and cut",n+3*skew>=J+F(44,39)*T)
        if not iscut:
            verify("N5 cube",n>=F(44,39)*sum(t*t for t in b.values())+F(361,273)*J)
        else:
            verify("cut not exact",skew>0)


def test_windows():
    for m in range(2,10):
        for _ in range(21):
            spec=sorted(F(i,7) for i in rng.sample(range(1,60),m))
            u=[F(rng.randint(-8,8),5) for _ in spec]
            T=[[F(rng.randint(-5,5),3) for _ in spec] for _ in range(4)]
            def apply(v):
                return [dot(row,v) for row in T]
            a,b=spec[0],spec[-1]
            n=dot(apply(u),apply(u))/2
            mix=nr=nu=left=F(0)
            for j,right in enumerate(spec):
                r=[0]*j+[u[i]/spec[i] for i in range(j,m)]
                w=[0]*j+u[j:]
                y,z=apply(r),apply(w)
                n+=(right*right-left*left)*dot(y,y)/2
                mix+=(right-left)*dot(y,z)
                nr+=(right-left)*dot(y,y)
                nu+=(right-left)*dot(z,z)
                left=right
            verify("N9 mixed identity",n==mix)
            verify("N10 norm comparisons",nr<=2*n/a and nu<=4*b*n)
            # Exact equality at the optimal constant for this discrete spectrum.
            pairs=list(zip([F(0)]+spec,spec))
            w=sum(2*(y-x)/(x+y) for x,y in pairs)
            s=sum((y-x)/(x+y) for x,y in pairs)
            q=sum((y*y-x*x)/(2*(x+y)**2) for x,y in pairs)
            verify("N10 optimal finite constant",s*s==w*q)
    verify("individual window veto",F(-1,2)+3==F(5,2))


# Sparse polynomials in x=Re P, y=Re Q, z=Im P . Im Q.
unit=(0,0,0)
X=(1,0,0)
Y=(0,1,0)
Z=(0,0,1)
XX=(2,0,0)
YY=(0,2,0)
XY=(1,1,0)
ZZ=(0,0,2)
GAMMA=(
    ({unit:4,XX:-4},{Z:1},{(1,0,1):-4,Y:-1,(2,1,0):1}),
    ({Z:1},{unit:4,YY:-4},{(0,1,1):-4,X:-1,(1,2,0):1}),
    ({(1,0,1):-4,Y:-1,(2,1,0):1},{(0,1,1):-4,X:-1,(1,2,0):1},
     {unit:6,XX:-2,YY:-2,ZZ:-6,(1,1,1):2,(2,2,0):-2})
)


def test_gamma():
    # Two faces sharing one positive edge. No tree fixing in this check.
    p=(1,2,-3,-4)
    q=(1,5,-6,-7)
    for _ in range(17):
        U={i:qsample() for i in range(1,8)}
        A,B=W(U,p),W(U,q)
        x,y,z=A[0],B[0],dot(A[1:],B[1:])
        def poly(P):
            return sum(c*x**i*y**j*z**k for (i,j,k),c in P.items())
        D=[]
        K=[0,0,0]
        for i,a in product(U,axes):
            _,dx,_,sx=jet(U,p,{i:a})
            _,dy,_,sy=jet(U,q,{i:a})
            _,dr,_,sr=jet(U,p+rev(q),{i:a})
            D.append((dx,dy,dr-x*dy-y*dx))
            K=add(K,(-sx,-sy,-sr+x*sy+y*sx+2*dx*dy))
        for i,j in product(range(3),repeat=2):
            verify("two-face gradient",sum(d[i]*d[j] for d in D)==poly(GAMMA[i][j]))
        verify("two-face Laplace",K==(12*x,12*y,20*z-6*x*y))


def two_face(beta,J,degree=4):
    # Taylor density prod sum_{r<=J} [beta(1+x)]^r /r!.
    # E[x^(2i)] = Catalan(i)/4^i.  Conditional on x,y the angle is uniform in cosine.
    @cache
    def haar(a):
        if a%2:
            return F(0)
        return F(comb(a,a//2),(a//2+1)*2**a)
    coeff=[sum(F(comb(r,t)*beta**r,factorial(r)) for r in range(t,J+1))
           for t in range(J+1)]
    @cache
    def raw(a):
        return sum(c*haar(i+a) for i,c in enumerate(coeff))
    @cache
    def m(a,k):
        return sum((-1)**i*comb(k,i)*raw(a+2*i) for i in range(k+1))/raw(0)
    @cache
    def mean(idx):
        a,b,c=idx
        if c%2:
            return F(0)
        return m(a,c//2)*m(b,c//2)/(c+1)
    def projected(i,j):
        a,b,c=i
        d,e,f=j
        if c%2 or f%2:
            return F(0)
        return m(a+d,(c+f)//2)*m(b,c//2)*m(e,f//2)/((c+1)*(f+1))
    def der(i):
        return [(s,x,sub(i,a)) for s,(x,a) in enumerate(zip(i,(X,Y,Z))) if x]
    def dirichlet(i,j):
        return sum(x*y*w*mean(add(add(u,v),h))
                   for r,x,u in der(i) for s,y,v in der(j)
                   for h,w in GAMMA[r][s].items())/beta
    basis=[(a,b,c) for a,b,c in product(range(degree+1),repeat=3)
           if 0<a+b+2*c<=degree]
    G=[[mean(add(i,j))-mean(i)*mean(j) for i in basis] for j in basis]
    C=[[mean(add(i,j))-projected(i,j) for i in basis] for j in basis]
    D=[[dirichlet(i,j) for i in basis] for j in basis]
    return basis,G,C,D


def test_pair():
    beta=2
    J=24
    eta=F(1,10**8)
    # e < 11/4 and independent positive relative Taylor bounds for the two plaquettes.
    verify("positive density tail",2*F(11,J+1)**(J+1)<=eta)
    basis,G,C,D=two_face(beta,J)
    d=len(G)
    verify("pair Gram",bareiss_inertia(G)==(d,0,0))
    verify("pair C",bareiss_inertia(C,True)==(d-4,0,4))
    def inertia(x):
        M=[[D[i][j]+C[i][j]-x*G[i][j] for j in range(d)] for i in range(d)]
        return bareiss_inertia(M)
    lo,hi=F(0),F(16)
    for _ in range(16):
        mid=(lo+hi)/2
        if inertia(mid)[1]:
            hi=mid
        else:
            lo=mid
    verify("lower inertia",inertia(lo)==(d,0,0))
    verify("upper inertia",inertia(hi)==(d-1,1,0))
    verify("two-face enclosure",lo*(1-eta)>F(742041,100000)
           and hi/(1-eta)<F(742066,100000))
    print("two-face dimension",d,"truncated first root",lo,hi,
          "Wilson bounds",float(lo*(1-eta)),float(hi/(1-eta)))



def test_graph():
    # All translates and side lengths 2,3 in one plane of an 8^4 torus.
    rect=[]
    L=8
    ids,_,path=lattice(L)
    for x,y,a,b in product(range(L),range(L),(2,3),(2,3)):
        W=path((x,y,0,0),*([1]*a+[2]*b+[-1]*a+[-2]*b))
        spans=[0,a,a+b,2*a+b,2*a+2*b]
        sides=[set(map(abs,W[l:r])) for l,r in zip(spans,spans[1:])]
        rect.append((set(map(abs,W)),sides))
    for (left,sides),(right,other) in combinations(rect,2):
        verify("N24 private side",any(t.isdisjoint(right) for t in sides)
               and any(t.isdisjoint(left) for t in other))
    # Check an explicit logarithmic radius in the elementary packing argument.
    for m in range(2,1001):
        d=12*(2+m).bit_length()
        verify("girth packing",3*2**d-2>(8*m*d+1)**3)
    verify("strong coupling endpoint",F(161,39)/F(11,48)-18==F(2,143))


def test_interpolation():
    # A finite-dimensional version of N7. The translated profiles have different
    # arbitrary coefficients. No distributional independence is used.
    for R in (3,5,7,9):
        n=10*R
        def profile(i):
            i=i%n
            d=min(i,n-i)
            return F(min(R,max(0,2*R-d)),R)
        masks=[]
        for shift in range(n):
            a=F(rng.randrange(31),30)
            b=F(rng.randrange(31),30)
            masks.append([(1-a*profile(i-shift))*(1-b*profile(i-shift-R)) for i in range(n)])
        f=[sum(mask[j] for mask in masks)/n for j in range(n)]
        for i in range(n):
            t,u=f[i-1],f[i]
            verify("N7 spatial test",abs(t+f[(i+1)%n]-2*u)*R**2<=4
                   and (t-u)**2*R**2<=8*max(t,u))
    for j in range(1,10):
        v=[F(rng.randint(0,30),30) for _ in range(j)]
        hit=F(0)
        for i in range(j):
            p=v[i]
            for k in range(j):
                if i!=k:
                    p*=1-v[k]
            hit+=p
        verify("N7 product probability",0<=hit<=1)


def maxwell():
    # Floating-point contrast only, separate from the certificate.
    from math import sin, pi, asinh
    def modes(nt,ratio):
        nx=ratio*nt
        z=sin(pi/nx)
        d=4*z*z
        n=nt
        var=sum((1+(1,0,-1,0)[j%4])/(d+4*sin(pi*j/n)**2) for j in range(n))
        r=2/(d*var)
        return 2*nt*nt*d,4*nt*asinh(z),1-r*r
    for n in (16,64,256,1024):
        old=modes(n,1)
        if not (5/9<old[2]<1):
            raise ArithmeticError(old)
        for ratio in (2,4,8,16,32,64):
            new=modes(n,ratio)
            if not all(x>y>0 for x,y in zip(old,new)):
                raise ArithmeticError((n,old,new))
            old=new
    print("Maxwell floating checks at Nt=1024 (scaled H0, scaled energy, loss)")
    for r in (1,8,64):
        print("x/Y",r,modes(1024,r))


if __name__=="__main__":
    test_circuits()
    test_geometry()
    test_cube()
    test_windows()
    test_gamma()
    test_pair()
    test_graph()
    test_interpolation()
    print("passed",sum(counts.values()),"exact checks")
    print(counts)
    maxwell()

