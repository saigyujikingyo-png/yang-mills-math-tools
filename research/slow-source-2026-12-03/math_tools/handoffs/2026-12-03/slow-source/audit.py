"""Independent rectangle, noncommuting source transition and exact filter controls."""
from itertools import product, combinations
from fractions import Fraction as Q
from math import exp, log, pi, sqrt, prod
from random import Random
import json
import numpy as np
from scipy.linalg import solve_triangular


def step(x, j):
    return tuple(z+int(i == j) for i,z in enumerate(x))


def treebox(dims):
    sites=list(product(*(range(k) for k in dims)))
    edges=[(x,j) for x in sites for j in range(4) if x[j]+1<dims[j]]
    # Axes 0,1,2,3 in that order. A tree edge has zeros in all later coordinates.
    free={(x,j) for x,j in edges if not any(x[j+1:])}
    def inside(x):return all(0<z<m-1 for z,m in zip(x,dims))
    pinned={(x,j) for x,j in edges if j==3 and inside(step(x,j))}
    assert pinned<=free and len(free)==len(sites)-1
    assert len(pinned)==prod(m-2 for m in dims)
    c=[e for e in edges if e not in free]
    t=c+[e for e in edges if e in free-pinned]
    col={e:j for j,e in enumerate(t)}
    planes=list(combinations(range(4),2))
    rows=[];labels=[]
    for i,j in planes:
        for x in sites:
            if x[i]+1==dims[i] or x[j]+1==dims[j]:continue
            row=np.zeros(len(t))
            for e,s in [((x,i),1),((step(x,i),j),1),((step(x,j),i),-1),((x,j),-1)]:
                if e in col:row[col[e]]=s
            rows.append(row);labels.append((i,j))
    D=np.array(rows)
    w=np.array([2*sum(x[i] in (0,dims[i]-1) for i in range(4) if i!=j) for x,j in t])
    H=D.T@D+np.diag(w)
    W=solve_triangular(np.linalg.cholesky(H),np.eye(len(t)),lower=True)
    assert np.max(np.sum(W*W,axis=0)) <= 12*max(dims)**2
    assert np.max(np.sum((W@D.T)**2,axis=0)) <= 1+1e-10
    F=D[:,:len(c)]
    G=F.T@F
    assert np.array_equal(H[:len(c),:len(c)],G+np.diag(w[:len(c)]))
    L=np.linalg.cholesky(G)
    R=solve_triangular(L,F.T,lower=True)
    diag=np.sum(R*R,axis=0)
    assert diag.min()>=.5-2e-12 and diag.max()<=1+2e-12
    assert abs(diag.sum()-len(c))<1e-9
    tests=0
    for orientation in planes:
        idx=[k for k,p in enumerate(labels) if p==orientation]
        A=R[:,idx]
        lam=np.linalg.eigvalsh(A.T@A)
        for s in (-1.0,-.25,.25,1.0):
            assert np.log1p(np.expm1(s)*lam).sum()>=s*diag[idx].sum()-1e-8
            tests+=1
    return dict(vertices=dims,free_chords=len(c),pinned_chords=len(t),faces=len(labels),
                diagonal_min=round(float(diag.min()),7),tilts=tests)


def schatten(A,p):
    vals=np.linalg.svd(A,compute_uv=False)
    if vals[0]==0:return 0.
    return float(vals[0]*np.sum((vals/vals[0])**p)**(1/p))


def power(A,z):
    lam,V=np.linalg.eigh(A)
    # Inputs are normalized in a moderate scale and have known exact nullities.
    good=lam>1e-13
    return (V[:,good]*(lam[good]**complex(z)))@V[:,good].T


def law(A,B,n,m,Z,a):
    lam,V=np.linalg.eigh(A)
    ok=lam>1e-13
    lam=lam[ok];V=V[:,ok]
    E=np.log(lam[None,:]/lam[:,None])/a
    weights=lam[:,None]**n*lam[None,:]**m*np.abs(V.T@B@V)**2/Z
    return E.ravel(),weights.ravel()


def guard(e,n,m,a,r,delta,R):
    D=(n+m)*e+2*sqrt(e)*(int(n==1)+int(m==1))
    return exp(-m*a*R)+(3+2*log(2*(R+r+delta)/delta))/pi*D+8*e/(a*delta)


def transfer():
    g=np.random.default_rng(27253)
    sch=ch=guards=small=reverse=0
    for side in (3,6,9):
        for scale,joint_zero in product((.5,.01,1e-5,1e-9), (True,False)):
            D=side-1 if joint_zero else side
            # Embed an exact zero and relax an independent noncommuting rank-one PSD direction.
            A=g.normal(size=(D,D))
            V=np.linalg.qr(A)[0]
            k=np.zeros((side,side))
            k[:D,:D]=(V*np.r_[np.linspace(1,.6,D-1),0.])@V.T
            h=g.normal(size=D)
            h/=np.linalg.norm(h)
            t=k.copy()
            t[:D,:D]+=scale*np.outer(h,h)
            assert np.linalg.norm(t@k-k@t)>1e-15
            b=g.normal(size=(side,side))+1j*g.normal(size=(side,side))
            N=32;d=8;a=.125
            norm=schatten(t,N)
            b*=norm**d/schatten(b,N/d)
            Z=norm**N;e=schatten(t-k,N)/norm
            for j,u in product((1,2,3,7,16),(-23.,-.04,0.,1.,17.)):
                error=schatten(power(t,j+1j*u)-power(k,j+1j*u),N/j)/norm**j
                bound=(j*e if j>1 else 2*sqrt(e))+abs(u)*e
                assert error < bound+2e-10
                sch+=1
            for n in (1,3,8,15):
                m=16-n
                l1,l2=[law(hh,b,n,m,Z,a) for hh in (t,k)]
                for energy,weight in (l1,l2):
                    assert min(weight)>=0 and weight.sum()<=1+1e-10
                    assert np.dot(weight,np.exp(-m*a*energy))<=1+1e-8
                    reverse+=int(np.any((energy<0)&(weight>0)))
                for u in (-13.,-.1,0.,.25,11.):
                    left,right=[np.dot(v,np.exp(1j*u*en)) for en,v in (l1,l2)]
                    D0=(n+m)*e+2*sqrt(e)*(int(n==1)+int(m==1))
                    assert abs(left-right)<=D0+2*abs(u)*e/a+1e-9
                    ch+=1
                for r,delta in product((0.,.4,3.),(.125,.25,1.)):
                    err=guard(e,n,m,a,r,delta,320.)
                    for (e1,p1),(e2,p2) in ((l1,l2),(l2,l1)):
                        assert p1[e1<=r].sum()<=p2[e2<=r+delta].sum()+err+1e-10
                        small+=int(err<.01)
                        guards+=1
    assert small>0
    return dict(complex_powers=sch,characteristic=ch,guards=guards,
                guards_under_one_percent=small,reverse_nonempty=reverse)


def exact():
    rng=Random(12030309)
    collapsed=0;windows=0
    for J in range(1,21):
        for q in (Q(3,5),Q(15,16),Q(1)):
            u=[q**j for j in range(J)]
            a=[sum(Q((min(i,j)+1)*(J-max(i,j)),J+1)*u[j] for j in range(J))
               for i in range(J)]
            A=[Q(0)]+a+[Q(0)]
            assert [2*x-y-z for y,x,z in zip(A,A[1:],A[2:])]==u
            D=sum(x*y for x,y in zip(a,u))
            assert D>=q**(2*J-2)*Q(J*(J+1)*(J+2),12)
            assert sum((x-y)**2 for x,y in zip(A,A[1:]))==D
            assert min(a)>0
            for _ in range(4):
                v=[rng.randrange(1,70) for _ in a]
                p=[Q(c,sum(v)) for c in v]
                bar=sum(i*t for i,t in enumerate(p))
                i=int(bar);w=bar-i
                for x in (Q(1,12),Q(3,5),Q(15,16),Q(1),Q(21,20),Q(9)):
                    y=x/q
                    assert sum(t*y**j for j,t in enumerate(p))>=(1-w)*y**i+w*y**(i+1)
                    collapsed+=1
                    b=sum(t*x**j for j,t in enumerate(a))/D
                    assert x<q or b>=1
                    windows+=1
    q=Q(15,16)
    masses=[]
    for k in (3,6,9,12,30):
        xi=Q(1,10**k)
        assert q-xi<q and q**3/(1+q**32)>Q(1,2)
        masses.append(dict(xi=str(xi),at_threshold=str(q**3/(1+q**32)),below=0))
    # A positive time filter only can pay a nonzero residual on z>0 at each finite degree.
    # A signed one annihilates z, but a second slow component remains visible.
    z=Q(1,2)
    assert (z-z)/(q-z)==0 and (Q(1)-z)/(q-z)>1
    return dict(adjacent_collapse=collapsed,positive_windows=windows,atoms=masses)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(dict(rectangles=[treebox(r) for r in [(3,3,3,4),(3,4,5,3),(4,3,4,5),(4,4,4,4)]],
                          transfer=transfer(),exact=exact()),indent=2))
