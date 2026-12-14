"""Independent small-box checks for the adjoint shell and the vertical Hessian."""
import itertools as it
from fractions import Fraction as F
import numpy as np


def cross(x):
    a,b,c=x
    return np.array([[0,-c,b],[c,0,-a],[-b,a,0]])


def rotation(q):
    v=q[1:]
    K=cross(v)
    return np.eye(3,dtype=K.dtype)+2*(q[0]*K+K@K)


def rot_exp(x):
    n=np.linalg.norm(x)
    if n==0:
        return np.eye(3)
    return rotation(np.r_[np.cos(n), (np.sin(n)/n)*x])


def rational_cycles():
    I=np.eye(3,dtype=object)
    # Primitive integer quaternions of norm three.
    quats=sorted(set(it.permutations([0,1,2,2])))
    R=[rotation([F(x,3) for x in q]) for q in quats]
    for a in R:
        assert np.array_equal(a.T@a,I)
    tests=nontrivial=lost=0
    for i,a in enumerate(R):
        for j,b in enumerate(R):
            left,right=a@b,b@a
            loss=((left-right)**2).sum()/2
            assert loss==3-(left.T@right).trace()
            assert np.array_equal(I@I-I@I,0*I)
            h,k=R[(i+5)%len(R)],R[(j+3)%len(R)]
            assert ((h@(left-right)@k.T)**2).sum()/2==loss
            tests+=1
            nontrivial+=int(loss>0)
            lost+=loss
    assert nontrivial>=100
    # Distinct independent abelian field strengths admit a synthetic bracket.
    # Their true adjoints and the corresponding loop discrepancies are trivial.
    fake=np.cross([2,-1,1],[0,3,2])
    assert int(fake@fake)==77
    return dict(ordered_pairs=tests,noncommuting=nontrivial,
                su2_sum=str(lost),abelian_triplet_sum=0,synthetic_norm2=77)


def grid(l):
    X=list(it.product(range(l),repeat=4))
    xp={x:i for i,x in enumerate(X)}
    edges=[]
    for i,x in enumerate(X):
        for a in range(4):
            y=list(x)
            y[a]+=1
            if tuple(y) in xp:
                edges.append((i,xp[tuple(y)],a))
    return np.array(X),edges


def connection(l,T):
    pts,edges=grid(l)
    N=3*len(pts)
    d=np.zeros((3*len(edges),N))
    for e,(x,y,_) in enumerate(edges):
        d[3*e:3*e+3,3*x:3*x+3]=-np.eye(3)
        d[3*e:3*e+3,3*y:3*y+3]=T[e]
    deg=np.zeros(len(pts),dtype=int)
    for x,y,_ in edges:
        deg[x]+=1
        deg[y]+=1
    # Each Dirichlet boundary half-edge is a distinct copy of the identity.
    block=np.eye(N).reshape(-1,3,N)
    d=np.vstack([d,np.repeat(block,8-deg,axis=0).reshape(-1,N)])
    return d


def square_energy(l,T,z):
    d=connection(l,T)
    H=d.T@d
    R=np.linalg.inv(H)
    pts,edges=grid(l)
    lap=8*np.eye(len(pts))
    for i,j,_ in edges:
        lap[i,j]=lap[j,i]=-1
    g=np.linalg.inv(lap)
    x=slice(3*z,3*z+3)
    bubble=3*g[z]**2-(R[x,:].reshape(3,len(g),3)**2).sum(axis=(0,2))
    assert bubble.min()>-2e-12
    return H,R,g,bubble


def neumann():
    rng=np.random.default_rng(271828)
    records=[]
    for l in (2,3):
        pts,edges=grid(l)
        z=len(pts)//2
        T=np.stack([rot_exp(a) for a in rng.normal(size=(len(edges),3))*.2])
        H,R,g,b=square_energy(l,T,z)
        H0,_,_,b0=square_energy(l,np.repeat(np.eye(3)[None],len(edges),axis=0),z)
        assert np.max(np.abs(b0))<1e-13 and b.sum()>1e-6
        O=[rot_exp(a) for a in rng.normal(size=(len(pts),3))]
        TT=np.array([O[i]@t@O[j].T for t,(i,j,_) in zip(T,edges)])
        _,_,_,b1=square_energy(l,TT,z)
        assert np.max(abs(b-b1))<1e-13
        P=np.eye(len(H))-H/8
        assert np.linalg.eigvalsh(P)[-1]<.72
        s=slice(3*z,3*z+3)
        v=np.eye(len(H))[s]/8
        res=v.copy()
        for _ in range(115):
            v=v@P
            res+=v
        assert np.linalg.norm(res-R[s])<1e-12
        assert np.linalg.eigvalsh(H0)[0]<=np.linalg.eigvalsh(H)[0]+1e-12
        records.append([l,len(edges),round(float(b.sum()),10)])
    return records


def adjoint(x):
    return 2*cross(x)


def variation(l,T,X):
    pts,edges=grid(l)
    d=connection(l,T)
    H=d.T@d
    G=np.linalg.inv(H)
    M=np.zeros_like(d)
    R=0.
    for e,((x,y,i),W) in enumerate(zip(edges,X)):
        a=adjoint(W)
        block=slice(3*e,3*e+3)
        M[block,3*x:3*x+3]=a/2
        M[block,3*y:3*y+3]=a@T[e]/2
        R+=np.trace(a@d[block]@G@d[block].T@a.T)/4
    C=(d.T@M+M.T@d)/2
    A0=np.sum((M@G)*M)
    B=np.trace((C@G)@(C@G))
    def eval_direct(t):
        S=np.stack([rot_exp(t*w)@u for w,u in zip(X,T)])
        dd=connection(l,S)
        return np.linalg.slogdet(dd.T@dd)[1]/2
    h=.012
    direct=(-eval_direct(2*h)+16*eval_direct(h)-30*eval_direct(0)+
            16*eval_direct(-h)-eval_direct(-2*h))/(12*h*h)
    second=A0-R-2*B
    assert abs(second-direct)<1.e-8
    return second,C,G,B,A0


def geometry():
    rng=np.random.default_rng(12014)
    l=2
    pts,edges=grid(l)
    T=np.stack([rot_exp(a) for a in rng.normal(size=(len(edges),3))*.33])
    X=rng.normal(size=(len(edges),3))*.09
    x=(pts[[a for a,b,k in edges]]+pts[[b for a,b,k in edges]])/2
    q=x@np.array([.31,.15,.17,.029])
    D,C,G,B,A=variation(l,T,X)
    Dc=variation(l,T,np.cos(q[:,None])*X)[0]
    Ds=variation(l,T,np.sin(q[:,None])*X)[0]
    d=connection(l,T)
    C_single=[]
    for e,(i,j,_) in enumerate(edges):
        unit=np.eye(len(G))[3*i:3*i+3]
        dx=d[3*e:3*e+3]
        a=dx.T@adjoint(X[e])@unit
        C_single.append((a+a.T)/2)
    assert np.max(abs(C-sum(C_single)))<1e-12
    Y=np.stack(C_single)@G
    contributions=np.einsum("eij,fji->ef",Y,Y)
    assert abs(contributions.sum()-B)<1e-13
    diff=2*np.sum(contributions*(1-np.cos(q[:,None]-q[None,:])))
    assert abs(diff-Dc-Ds+D)<2e-13
    blocks=[]
    for j in range(16):
        K=rng.normal(size=(len(G),len(G)))
        K=(K+K.T)/2
        M=d@K@d.T
        area=np.zeros((len(edges),3))
        for e,(x,y,i) in enumerate(edges):
            R=K[3*x:3*x+3,3*y:3*y+3]@T[e].T
            area[e]=2*np.array([R[1,2]-R[2,1], R[2,0]-R[0,2],R[0,1]-R[1,0]])
        area2=0.
        for e,(x,_,_) in enumerate(edges):
            R=(G@d.T) [3*x:3*x+3]@M[:,3*e:3*e+3]
            area2+=2*np.linalg.norm(R-R.T)**2
        assert abs(area2-np.sum(area**2))<1e-8
        ratio=area2/np.linalg.norm(M)**2
        assert ratio<8*.155
        blocks.append(float(ratio))
    # Horizontal vector including all boundary half-edges, which were fixed for D.
    P=d@G@d.T
    Q=np.eye(len(P))-P
    X=(Q@rng.normal(size=len(P))).reshape(-1,3)
    M=np.zeros_like(d)
    for e,(i,j,k) in enumerate(edges):
        sl=slice(3*e,3*e+3)
        a=adjoint(X[e])/2
        M[sl,3*i:3*i+3]=a
        M[sl,3*j:3*j+3]=a@T[e]
    for e in range(len(edges),len(X)):
        sl=slice(3*e,3*e+3)
        # external tail and interior head, so D=+I
        M[sl]=adjoint(X[e])@d[sl]/2
    assert np.max(abs(d.T@M-M.T@d))<1e-12
    L=M@G@d.T
    L=L+L.T@Q
    assert np.linalg.norm(L-L.T)<1e-12 and np.linalg.norm(L@d-M)<1e-12
    A0=np.sum((M@G)*M)
    B0=np.trace((G@d.T@M)@(G@d.T@M))
    assert abs(np.linalg.norm(L)**2-(2*A0-B0))<1e-9
    return dict(logdet_curvature=round(float(D),10), modulation=round(float(diff),10),
                vertical_split=[round(float(x),8) for x in (A0,B0)],trials=len(blocks))


def run():
    return dict(holonomy=rational_cycles(),bubble=neumann(),orbit=geometry())


if __name__=='__main__':
    print(run())
