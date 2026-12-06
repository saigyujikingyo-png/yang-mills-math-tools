"""ETD-06: five finite control families. No production Wilson sampling/Lean run."""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod, sin, pi
import random
import numpy as np


def parity(x): return x.bit_count() & 1

def rank(rows):
    piv={}
    for a in rows:
        while a:
            j=a.bit_length()-1
            if j not in piv: piv[j]=a; break
            a^=piv[j]
    return len(piv)


def posterior_checks():
    rng=random.Random(601); n,k,R=3,3,6; cases=chars=0
    for _ in range(256):
        D=[rng.randrange(1<<n) for _ in range(R)]
        T=[rng.randrange(1<<k) for _ in range(R)]
        z=[rng.randrange(2) for _ in range(R)]
        B=[i for i in range(R) if rng.randrange(2)]
        C=[D[i]|(T[i]<<n) for i in B]
        vals=[sum(all(parity(D[i]&x)^parity(T[i]&h)==z[i] for i in B) for x in range(1<<n)) for h in range(1<<k)]
        cr=rank(C); dr=rank([D[i] for i in B]); ok=rank([c|(z[i]<<(n+k)) for c,i in zip(C,B)])==cr
        assert ok==bool(sum(vals))
        if not ok:continue
        hs=[h for h,v in enumerate(vals) if v]; h0=hs[0]
        assert len(hs)==1<<(k-(cr-dr));assert set(vals)-{0}=={1<<(n-dr)}
        for a in range(1<<k):
            determ=rank(C+[a<<n])==cr
            actual=F(sum((-1)**parity(a&h)*vals[h] for h in hs),sum(vals))
            assert actual==((-1)**parity(a&h0) if determ else 0)
            chars+=1
        cases+=1
    print('C1 posterior compatible systems',cases,'character means',chars)


def code_checks():
    rng=random.Random(602); count=0; positive=0
    n,R=3,7
    for _ in range(64):
        D=[rng.randrange(1<<n) for _ in range(R)];t=rng.randrange(1<<R);w=[rng.randrange(1,6) for _ in range(R)]
        words=[sum(parity(d&x)<<i for i,d in enumerate(D)) for x in range(1<<n)]
        wt=lambda e:sum(w[i] for i in range(R) if e>>i&1)
        d=min(wt(t^v) for v in words)
        if not d:continue
        positive+=1
        for z in range(1<<R):
            scores=[min(wt(z^v^(m*t)) for v in words) for m in (0,1)]
            for m in (0,1):
                if 2*scores[m]<d:
                    assert scores[m]<scores[1-m];count+=1
    # actual 2^4 cubical torus, 23 spatial twist and 3 temporal columns
    N=(2,2,2,2);sites=list(product(*(range(j) for j in N)))
    def plus(x,j):y=list(x);y[j]=(y[j]+1)%N[j];return tuple(y)
    ed={(x,j):i for i,(x,j) in enumerate(product(sites,range(4)))}; E=len(ed)
    faces=[];rows=[];ts=[]
    for x in sites:
        for i,j in combinations(range(4),2):
            r=(1<<ed[x,i])^(1<<ed[plus(x,i),j])^(1<<ed[plus(x,j),i])^(1<<ed[x,j]);seam=(x[i]==N[i]-1 and x[j]==N[j]-1)
            if i==0 and seam:r|=1<<(E+j-1)
            faces.append((x,i,j));rows.append(r);ts.append(int((i,j)==(2,3) and seam))
    yplanes=[]
    for a,b in product(range(N[0]),range(N[1])):
        y=[i for i,(x,j,k) in enumerate(faces) if (j,k)==(2,3) and x[:2]==(a,b)];s=0
        for i in y:s^=rows[i]
        assert s==0 and sum(ts[i] for i in y)%2==1;yplanes.append(set(y))
    assert len(set.union(*yplanes))==sum(map(len,yplanes))
    assert sum(ts)==len(yplanes)==4 # lower certificate + upper t itself
    # disjoint witnesses majority recovers m under one arbitrary flipped face, for all 3 temporal values.
    tests=0
    for x in (0,1,7,(1<<(E+3))-1):
        for m in (0,1):
            for bad in [-1]+list(range(len(rows))):
                z=[parity(r&x)^(m*t)^(i==bad) for i,(r,t) in enumerate(zip(rows,ts))]
                votes=[sum(z[i] for i in y)%2 for y in yplanes];assert votes.count(m)>len(votes)/2;tests+=1
    print('C2 weighted decoder systems',positive,'strict-distance controls',count,'actual torus distance',len(yplanes),'majority controls',tests)


def partial_tests():
    # Exact finite reference invariant under the rank-two swap, not a Haar quadrature.
    # Pair graph cycle with block diagonal signed intertwiners. Integer dot products
    # permit exact exponent base 2, beta=log 2, J=1 in these units.
    rng=random.Random(603);P=np.diag([1,1,0,0]);Q=np.eye(4,dtype=int);Q[:2,:2]=[[0,1],[1,0]]
    states=[tuple(s if i==j else 0 for i in range(4)) for j in range(4) for s in (-1,1)];states=np.array(states,dtype=int)
    ts=[1,1,-1];Rs=[np.diag([1,t,1,t]) for t in ts];xs=list(product(range(8),repeat=3))
    assert all(np.array_equal(P@(Q.T@R@Q-t*R)@P,np.zeros((4,4))) for R,t in zip(Rs,ts))
    def action(u,m,transformed=False):
        if transformed:
            return sum(int(u[i]@(P@R@P+t**m*(np.eye(4,dtype=int)-P)@R@(np.eye(4,dtype=int)-P))@u[(i+1)%3]) for i,(R,t) in enumerate(zip(Rs,ts)))
        return sum(int(t**m*(u[i]@R@u[(i+1)%3])) for i,(R,t) in enumerate(zip(Rs,ts)))
    Z=[F(0),F(0)];overlap=F(0);bound=F(0);count=0
    for v in xs:
        u=states[list(v)];a=[action(u,m) for m in (0,1)];b=[action(u,m,True) for m in (0,1)]
        assert a[0]==b[0] and action(u@Q.T,1)==b[1]
        # residual cost in the exact rank-2 complement; only the wrap is odd
        r=int(np.linalg.norm((np.eye(4)-P)@u[2])*np.linalg.norm((np.eye(4)-P)@u[0]));assert abs(b[0]-b[1])<=2*r
        w=[F(2)**k for k in b];Z[0]+=w[0];Z[1]+=w[1];overlap+=abs(w[0]-w[1]);bound+=(w[0]+w[1])*F(2**(2*r)-1,2**(2*r)+1);count+=1
    assert abs(Z[0]-Z[1])<=overlap<=bound
    print('C3 exact finite invariant-grid partial exchange checks',count,'conditional ratio bound passed')


def graph_checks():
    rng=random.Random(604); n=5
    edges=[(0,1),(1,2),(2,3),(3,4),(4,0),(1,3)]
    ds=[(1<<i)^(1<<j) for i,j in edges];ts=[0,0,0,0,1,0];R=len(edges);cnt=0
    cycles=[]
    for mask in range(1,1<<R):
        ids=[i for i in range(R) if mask>>i&1];bd=0
        for i in ids:bd^=ds[i]
        if bd or sum(ts[i] for i in ids)%2==0:continue
        deg=[sum(v in edges[i] for i in ids) for v in range(n)]
        if all(v in (0,2) for v in deg):cycles.append(ids) # this graph has no disconnected cycles
    assert cycles
    for _ in range(128):
        p=[F(rng.randrange(1,10),10) for _ in edges];z=[rng.randrange(2) for _ in edges];Z=[]
        for m in (0,1):
            Z.append(sum(prod(1 if parity(d&x)^(m*t)==s else 1-q for d,t,s,q in zip(ds,ts,z,p)) for x in range(1<<n))/F(1<<n))
        direct=abs(Z[0]-Z[1])/sum(Z)
        total=det=F(0)
        for mask in range(1<<R):
            I=[i for i in range(R) if mask>>i&1];d=[ds[i] for i in I];c=[ds[i]|(ts[i]<<n) for i in I];r=rank(c)
            if rank([x|(z[i]<<(n+1)) for x,i in zip(c,I)])!=r:continue
            v=prod(p[i] if i in I else 1-p[i] for i in range(R))/F(1<<r);total+=v
            if r>rank(d):
                assert any(set(cy)<=set(I) for cy in cycles);det+=v
        union=sum(prod(p[i] for i in cy) for cy in cycles)
        assert total==sum(Z)/2 and direct<=det/total<=union;cnt+=1
    print('C4 exact residual signed graph controls',cnt,'odd simple circuits',len(cycles))


def so(n,rng):
    Q,R=np.linalg.qr(rng.normal(size=(n,n)));Q=Q@np.diag(np.sign(np.diag(R)));Q[:,-1]*=np.linalg.det(Q);return Q

def frame_checks():
    rng=np.random.default_rng(605);err=0.;bounderr=0.;num=0
    S=np.array([[0,1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]],float)
    # exact form for arbitrary oriented frame pairs and complementary O2 determinant tau
    for _ in range(512):
        X,Y=so(4,rng),so(4,rng);t=1 if rng.random()>.5 else -1;phi=rng.uniform(0,2*pi)
        C=np.array([[np.cos(phi),-np.sin(phi)],[np.sin(phi),np.cos(phi)]])@np.diag([1,t]);M=np.zeros((4,4));M[:2,:2]=np.diag([1,t]);M[2:,2:]=C
        R=X@M@Y.T;Qx=X@S@X.T;Qy=Y@S@Y.T
        err=max(err,np.linalg.norm(Qx.T@R@Qy-t*R,2));assert np.linalg.det(R)>0
        # arbitrary SO4 perturbed transport, check constructive bound using first two unit sections
        R=so(4,rng)@R;d=[np.linalg.norm(R@Y[:,j]-(1 if j==0 else t)*X[:,j]) for j in range(2)]
        lhs=np.linalg.norm(Qx.T@R@Qy-t*R,2);bound=2*min(2*d[0]+d[1],d[0]+2*d[1]);assert lhs<=bound+1e-12;bounderr=max(bounderr,max(0,lhs-bound));num+=1
    # exact rank-two anti-intertwiner on rotated plane, no twisted parallel section.
    H=np.eye(4);H[2:,2:]=[[0,-1],[1,0]];Q=np.diag([0,0,1,-1]);assert np.array_equal(Q@H,-H@Q)
    for L in (2,3,4,8,16):
        A=np.zeros((4*L,4*L))
        for i in range(L):
            j=(i+1)%L;R=-H if i==L-1 else np.eye(4);ix=slice(4*i,4*i+4);jy=slice(4*j,4*j+4)
            A[ix,ix]+=np.eye(4);A[jy,jy]+=np.eye(4);A[ix,jy]-=R;A[jy,ix]-=R.T
        e=np.linalg.eigvalsh(A)[0];assert abs(e-4*sin(pi/(4*L))**2)<1e-12
    print('C5 SO4 completion and approximate frame controls',num,'exact-form max error',err,'bound excess',bounderr,'twisted Laplacian spectral controls',5)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    posterior_checks();code_checks();partial_tests();graph_checks();frame_checks()
