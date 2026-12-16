"""Heat144 checks. Python 3 / NumPy, no inputs, no files written."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

from itertools import combinations, product
from fractions import Fraction
import math
import numpy as np

rng = np.random.default_rng(14420261216)
checks = 0


def verify(test, label):
    global checks
    checks += 1
    if not test:
        raise ArithmeticError(label)


def close(a, b, label, tol=3.e-9):
    err = np.max(np.abs(np.asarray(a)-b))
    verify(err <= tol, (label, err))
    return float(err)


def powers():
    # Exponents of b=beta**.001. Constants/logarithms assessed separately.
    eps = -500
    e, h = eps+2, eps+50
    s = 240
    d_old = eps+s+6
    d = eps+60
    mu, nu, n, delta = -27, -54, 111, -50
    verify(s+d_old == -14 and 2*d_old < e, "old chart")
    verify(e+d_old+3*s == -32, "old XY")
    verify(6+Fraction(3*262, 2)+eps+46 <= -55, "open gauge")
    for R in range(249, 262):
        r = R+1
        verify(r+d <= -178 and 2*d+3*r <= -94, "new chart")
        verify(R+3*r-4*s <= 87 < 90, "screening")
        verify(r-s >= 10 and r+h < 0, "separation and angle")
        verify(-R-3*r+4*R == -3, "rank budget")
        verify(1000+r-3000+4*R < -2, "tail period")
        verify(2*eps-48+4*R <= -4, "pressure error")
        for u,H in ((s,1), (r,62)):
            verify(2*eps+2*u+2*H < 2*delta, "entropy")
            verify(eps+u+3*H <= -52 and eps+5*H < -48, "Taylor")
            verify(2*eps-delta+6*H+2*u < -48, "quartic shift")
        terms = (d+r, 2*mu+1, -R-3*r-2*mu, -2*r-4*mu,
                 h+r-4*mu, 2*nu-2*mu)
        verify(max(terms) <= -53, "covariance trace norm")
        verify(max(2*(d+r), -R-3*r-2*nu, 2*nu+1) <= -104, "ghost")
        verify(2*n+h-2*mu <= -174 and n+2*nu>0 and n < R, "locality")
    verify(4*260 - 4*261 == -4, "vacuum removal")
    verify(2*260+e == 22, "old sup no longer applies")
    verify(delta+1<=-48 and -52+1<=-49, "second-order contribution")
    short=Fraction(1,20)
    u=249+short
    ew,dw=eps+2*short,eps+u+10*short
    verify(eps+2*u==Fraction(-19,10),"short lift")
    verify(u+dw==Fraction(-14,10) and 2*dw-ew==-1,"short chart")
    verify(ew+dw+3*u==Fraction(-32,10),"short XY")
    print("powers    s=.240, R=.249..261, heat gamma<.261, old e R^2 grows")


def skew(x):
    i,j,k = x
    return np.array([[0.,-k,j],[k,0.,-i],[-j,i,0.]])


def expq(x):
    t = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate([np.cos(t),np.sinc(t/np.pi)*x],axis=-1)


def mul(a,b):
    r = a[...,0:1]*b[...,0:1]-(a[...,1:]*b[...,1:]).sum(axis=-1,keepdims=True)
    w = a[...,0:1]*b[...,1:]+b[...,0:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])
    return np.concatenate([r,w],axis=-1)


def inv(q):
    return q*np.array([1.,-1.,-1.,-1.])


def ad(q):
    w=q[1:]
    return (2*q[0]**2-1)*np.eye(3)+2*np.outer(w,w)+2*q[0]*skew(w)


def dexp(x):
    t=np.linalg.norm(x)
    if t<1.e-8:
        return np.eye(3)+skew(x)+2./3*skew(x)@skew(x)
    W=skew(x/t)
    return np.eye(3)+np.sin(t)**2/t*W+(1-np.sinc(2*t/np.pi))*W@W


def block(mats):
    ret=np.zeros((3*len(mats),3*len(mats)))
    for j,A in enumerate(mats):
        ret[3*j:3*j+3,3*j:3*j+3]=A
    return ret


def sl(j):
    return slice(3*j,3*j+3)


def logvol(M):
    return np.log(np.linalg.svd(M,compute_uv=False)).sum()


def shifted(U,x):
    return mul(expq(x.reshape(-1,3)),U)


def lattice():
    # One positive edge per step, including both temporal edges at length 2.
    dims=(2,2,2,2)
    sites=list(product(*map(range,dims)))
    ix={x:k for k,x in enumerate(sites)}
    edges={}
    for x in sites:
        for i in range(4):
            if i and x[i]==dims[i]-1:
                continue
            y=list(x)
            y[i]=(y[i]+1)%dims[i]
            edges[x,i]=(len(edges),tuple(y))
    faces=[]
    for x in sites:
        for i,j in combinations(range(4),2):
            if (x,i) in edges and (x,j) in edges:
                a,u=edges[x,i]
                c,v=edges[x,j]
                faces.append((a,edges[u,j][0],c,edges[v,i][0]))
    def point(U):
        D=np.zeros((3*len(edges),3*len(sites)))
        for (x,i),(a,y) in edges.items():
            D[sl(a),sl(ix[x])]=np.eye(3)
            D[sl(a),sl(ix[y])]=-ad(U[a])
        return D
    def F(U):
        a,b,c,d=np.asarray(faces).T
        return (mul(U[a],U[b])-mul(U[c],U[d])).ravel()
    def B(U):
        J=np.zeros((4*len(faces),3*len(edges)))
        basis=np.eye(4)[1:]
        for k,(a,b,c,d) in enumerate(faces):
            rows=slice(4*k,4*k+4)
            for i,j,sign in ((a,b,1.),(c,d,-1.)):
                frame=mul(basis,mul(U[i],U[j])).T
                J[rows,sl(i)]=sign*frame
                J[rows,sl(j)]=sign*frame@ad(U[i])
        return J
    Uflat=expq(np.array([[0.,0.,.65 if (i==0 and x[0]==1) else 0.]
                         for x,i in edges]))
    return Uflat,point,F,B,faces


def chart():
    Uflat,Dop,F,Bop,faces=lattice()
    close(F(Uflat),0.,"flat seam")
    close(Bop(Uflat)@Dop(Uflat),0.,"flat gauge")
    E=len(Uflat)
    U0=shifted(Uflat,.015*rng.normal(size=3*E))
    D0,B0=Dop(U0),Bop(U0)
    lam,p=np.linalg.eigh(D0.T@D0)
    mask=lam>=.4
    P=p[:,mask]
    H=(D0@P)/np.sqrt(lam[mask])
    S=np.linalg.svd(H.T,full_matrices=True)[2].T[:,H.shape[1]:]
    _,sing,vh=np.linalg.svd(B0@S,full_matrices=False)
    T=S@vh.T[:,sing>=.5]
    low=S@vh.T[:,sing<.5]
    a=S@(.008*rng.normal(size=S.shape[1]))
    U=shifted(U0,a)
    D,B=Dop(U),Bop(U)
    def V_w(y):
        W=block([dexp(v) for v in y.reshape(-1,3)])
        V=np.linalg.solve(W,Dop(shifted(U0,y)))
        return V,W
    V,W=V_w(a)
    N=H.T@V@P
    Z=P@np.linalg.solve(N,H.T)
    A=B@W@T
    spec,p=np.linalg.eigh(A.T@A)
    K=(p*np.sqrt(spec))@p.T
    L=T@np.linalg.inv(K)
    C=P.T@D.T@D@P
    X=B@D@P@np.linalg.inv(C)
    Y=P.T@D.T@W@L
    J=np.column_stack((W@T,D@P))
    stacked=np.vstack((B,P.T@D.T))
    reduced=np.block([[B@W@L,X],[Y,np.eye(len(C))]])
    left=logvol(stacked@J)-logvol(K)-logvol(C)
    close(left,logvol(reduced),"H15")
    close(logvol(np.column_stack((J,W@low))),
          logvol(N)+logvol(W),"H14 volume")
    first=(B@W@L-X@Y)
    verify(left <= logvol(first)+.5*np.linalg.norm(X)**2+1.e-8,"H16")
    verify(np.linalg.norm(B@D)>1.e-4,"nonflat BD retained")
    verify(np.linalg.norm(X,2)*np.linalg.norm(Y,2)<.3,"column elimination")
    for _ in range(4):
        v=L@rng.normal(size=L.shape[1])
        t=2.e-4
        Vp,Wp=V_w(a+t*v)
        Vm,Wm=V_w(a-t*v)
        v1=(Vp-Vm)/(2*t)
        v2=(Vp+Vm-2*V)/t**2
        rhs=np.trace(v2@Z)-np.trace((v1@Z)@(v1@Z))
        lhs=(logvol(H.T@Vp@P)+logvol(H.T@Vm@P)-2*logvol(N))/t**2
        close(lhs,rhs,"H36",4.e-5)
        f1=(F(shifted(U0,a+t*v))-F(shifted(U0,a-t*v)))/(2*t)
        close(f1,B@W@v,"actual F'",1.e-6)
    print("chart     physical",T.shape[1],"low",low.shape[1],
          "||BD|| %.5f, X/Y product %.6g"%(np.linalg.norm(B@D),
          np.linalg.norm(X,2)*np.linalg.norm(Y,2)))
    return Uflat,Dop,Bop,F,faces


def evaluate_plaquette(w):
    dot=lambda i,j:(w[...,i,:]*w[...,j,:]).sum(axis=-1)
    cubic=sum((w[...,i,:]*np.cross(w[...,j,:],w[...,k,:])).sum(axis=-1)
              for i,j,k in combinations(range(4),3))
    fourth=-sum(dot(i,i)**2 for i in range(4))/24
    fourth-=sum(dot(i,i)*dot(i,j) for i,j in product(range(4),repeat=2) if i!=j)/6
    fourth-=sum(dot(i,i)*dot(j,j) for i,j in combinations(range(4),2))/4
    fourth-=sum(dot(i,i)*dot(j,k)
                for i in range(4) for j,k in combinations(range(4),2)
                if i!=j and i!=k)/2
    fourth-=dot(0,1)*dot(2,3)-dot(0,2)*dot(1,3)+dot(0,3)*dot(1,2)
    return cubic,fourth


def quadrature():
    # One genuine SU(2) plaquette, tested on four independent Gaussian modes.
    m=4
    L=rng.normal(size=(4,3,m))*.12
    z,p=np.polynomial.hermite_e.hermegauss(5)
    p/=np.sqrt(2*np.pi)
    tuples=np.array(list(product(range(len(z)),repeat=m)))
    g=z[tuples]
    weights=p[tuples].prod(axis=1)
    w=np.einsum("eai,ni->nea",L,g)
    c4,q4=evaluate_plaquette(w)
    tri=np.zeros((m,m,m))
    for a,b,c in combinations(range(4),3):
        tri+=np.einsum("ai,jka->ijk",L[a],
                       np.cross(L[b].T[:,None,:],L[c].T[None,:,:]))
    from itertools import permutations
    tri=sum(tri.transpose(j) for j in permutations(range(3)))/6
    close(np.einsum("ijk,ni,nj,nk->n",tri,g,g,g),c4,"cubic tensor")
    tad=np.einsum("ijj->i",tri)
    grad=np.einsum("ijk,nj,nk->ni",tri,g,g)*3
    B=grad/3-tad
    deriv=2*np.einsum("ijk,nk->nij",tri,g)
    close(weights@B,0.,"centered transport")
    e1=weights@np.sum(B**2,axis=1)
    e2=weights@np.sum(deriv**2,axis=(1,2))
    close(e2,2*e1,"H23")
    close(.5*(e1+e2),3*np.sum(tri**2),"H35")
    close(weights@np.sum(grad*B,axis=1)-.5*(e1+e2),
          .5*(e1+e2),"H27")
    close(.5*weights@((c4-3*g@tad)**2),.5*(e1+e2),"normal ordering")
    verify(.5*weights@(c4**2)>.5*(e1+e2)+1.e-7,"tadpole countercheck")
    # True four edge product. Real part may lose digits, so use path norm.
    def act(t):
        p=expq(t*w)
        q=mul(mul(p[:,0],p[:,1]),mul(p[:,2],p[:,3]))
        q[:,0]-=1
        return (q*q).sum(axis=1)/2
    t=1.e-3
    v2=(w.sum(axis=1)**2).sum(axis=1)/2
    def derivatives(h):
        pos,neg=act(h),act(-h)
        return np.stack([(pos-neg)/(2*h**3),((pos+neg)/2-v2*h*h)/h**4])
    ctest,qtest=(4*derivatives(t)-derivatives(2*t))/3
    close(ctest,c4,"four-edge cubic",3.e-8)
    close(qtest,q4,"four-edge quartic",1.e-7)
    # Reconstruct exact truncated tilt integral at three small t.
    predicted=.5*(e1+e2)-weights@q4
    residuals=[]
    for t in (.10,.05,.025):
        val=math.log(weights@np.exp(-t*(c4-3*g@tad)-t*t*q4))/t**2
        residuals.append(abs(val-predicted))
    for u,v in zip(residuals,residuals[1:]):
        verify(3.6<u/v<4.4,"quadrature scaling")
    print("transport corrected %.9g, uncentered %.9g, errors"%
          (.5*(e1+e2),.5*weights@(c4**2)),np.array(residuals))


def row_bound():
    for m in (9,19,33):
        for _ in range(12):
            U=np.linalg.qr(rng.normal(size=(m,m)))[0]
            R=(U*np.geomspace(.4,70.,m))@U.T
            V=np.linalg.qr(rng.normal(size=(m,m)))[0]
            S=(U*np.sqrt(np.geomspace(.4,70.,m)))@U.T
            C=S@(V*rng.random(m))@V.T@S
            verify(np.linalg.eigvalsh(R-C).min()>-1.e-9,"C <= R")
            rhs=np.sqrt(np.diag(R@R).max())*np.linalg.norm(R)
            verify(np.linalg.norm(np.diag(C@C))<=rhs+1.e-8,"H12")
            M=rng.normal(size=(m,m))
            M=(M+M.T)/2
            verify(np.trace(C@M@C@M)<=np.trace(R@R@M@M)+1.e-7,"H13")
            # H14. Drop the large relative eigenvalues, preserving their rank fee.
            Z=.13*M
            z,P=np.linalg.eigh(Z)
            big=np.abs(z)>.5
            verify(big.sum()<=4*np.linalg.norm(Z)**2+1.e-10,"outliers")
            verify(abs(z[big]).sum()<=2*np.linalg.norm(Z)**2+1.e-10,"trace")
            small=z[~big]
            verify(np.log1p(small).sum() >= (small-small**2).sum()-1.e-10,
                   "log remainder")
    # Loewner domination does not imply domination after squaring.
    R=np.diag([1.,100.])
    C=np.array([[.5,5.],[5.,50.]])
    verify(np.linalg.eigvalsh(R-C).min()>-1.e-10,"countercheck order")
    verify((C@C)[0,0] > 25*(R@R)[0,0],"countercheck square")
    print("row       (C^2)00/(R^2)00 =",(C@C)[0,0], "although C <= R")


def pair_bound():
    # Pair projection keeps all entries on the same local supports.
    for n in (6,10,14):
        for _ in range(4):
            q=np.linalg.qr(rng.normal(size=(n,n)))[0]
            S=(q*np.geomspace(.3,4.,n))@q.T
            R=S@S
            def cov():
                u=np.linalg.qr(rng.normal(size=(n,n)))[0]
                return S@(u*rng.random(n))@u.T@S
            C,A,B=cov(),cov(),cov()
            T=np.zeros((n,n,n))
            for i in range(n):
                a,b=rng.normal(size=2)
                v=np.zeros(n)
                v[i]=a
                v[(i+1)%n]=b
                T+=np.einsum("i,j,k->ijk",v,v,v)
            U=T.reshape(n*n,n)
            ids=np.nonzero(np.linalg.norm(U,axis=1))[0]
            U=U[ids]
            def compress(X,Y):
                return np.kron(X,Y)[np.ix_(ids,ids)]
            P=compress(R,R)
            Q=compress(A,B)
            bound=3*np.max(np.diag(R@R))
            verify(np.linalg.eigvalsh(P-Q).min()>=-1.e-8,"pair Loewner")
            verify(np.max(np.abs(P).sum(axis=1)) <= bound+1.e-9,"pair row")
            val=np.trace((C-A)@U.T@Q@U)
            alt=np.einsum("abc,def,ad,be,cf",T,T,A,B,C-A,optimize=True)
            close(val,alt,"pair contraction",2.e-7)
            verify(abs(val)<=np.linalg.norm(C-A,ord="nuc")*
                   np.linalg.norm(U,2)**2*bound+1.e-7,"pair nuclear")
    print("pair      tensor-product compression and trace duality")


def seam():
    # A periodic temporal seam can be removed on the lift, retaining endpoints.
    for R in (2,3,9):
        for theta in (.13,.7,1.4,2.34):
            a=np.array([.0,.0,theta])
            seam=expq(a)
            P=np.array([1.,0.,0.,0.])
            gx=expq(rng.normal(size=3))
            first=gx.copy()
            for t in range(R):
                U=seam if t==R-1 else expq(np.zeros(3))
                gn=mul(gx,U)
                close(mul(mul(gx,U),inv(gn)),[1,0,0,0],"lifted field")
                P=mul(P,U)
                gx=gn
            close(mul(first,inv(gx))[0],P[0],"endpoint angle")
            close(np.trace(ad(P)),1+2*np.cos(2*theta),"adjoint twist")
            close(ad(-P),ad(P),"center ambiguity")
    theta=np.linspace(0.,np.pi,401)
    fee=4*theta**2*(np.pi-theta)**2/(3*np.pi**2)
    series=sum((1-np.cos(2*j*theta))/j**4 for j in range(1,1001))*4/np.pi**2
    close(fee,series,"Fourier",3.e-10)
    close(fee.max(),np.pi**2/12,"middle")
    for u in (-1.,.3,.8,1.,4.):
        close(max(u*np.sin(theta)**2-fee),max(u-np.pi**2/12,0.),"threshold")
    abelian=np.arange(128)*2*np.pi/128
    close(np.sin(abelian).var(),.5,"continuous phase")
    close(np.mean(np.cos(abelian)),0.,"phase mean")
    print("seam      endpoint angles, 2phi twist, midpoint %.12g, U(1) mean sin^2=.5"%
          fee.max())


def fourth_moment(C):
    # Isotropic three-color covariance C_ab delta_uv.
    def dots(i,j,k,l):
        return 9*C[i,j]*C[k,l]+3*(C[i,k]*C[j,l]+C[i,l]*C[j,k])
    v=sum(dots(i,i,i,i) for i in range(4))/24
    v+=sum(dots(i,i,i,j) for i,j in product(range(4),repeat=2) if i!=j)/6
    v+=sum(dots(i,i,j,j) for i,j in combinations(range(4),2))/4
    v+=sum(dots(i,i,j,k) for i in range(4) for j,k in combinations(range(4),2)
           if i!=j and i!=k)/2
    return -(v+dots(0,1,2,3)-dots(0,2,1,3)+dots(0,3,1,2))


def flat_terms(N):
    # Flat periodic N^4; omit the constant physical and gauge vectors.
    dim=(N,)*4
    axis=tuple(range(4))
    e=np.eye(4,dtype=int)
    origin=np.zeros(4,dtype=int)
    z=np.exp(2j*np.pi*np.arange(N)/N)
    d=np.array(np.broadcast_arrays(*[(1-z).reshape(tuple(N if i==j else 1
              for j in axis)) for i in axis]))
    lam=np.sum(np.abs(d)**2,axis=0)
    f=np.zeros_like(lam)
    np.divide(1.,lam,out=f,where=lam>0)
    C=np.empty((4,4)+dim)
    Z=np.empty((4,)+dim)
    for i in axis:
        Z[i]=np.fft.ifftn(d[i].conj()*f).real
        for j in axis:
            C[i,j]=np.fft.ifftn(((i==j)-d[i]*d[j].conj()*f)*f).real
    def shift(A,t):
        return np.roll(A,tuple(-t),axis=axis)
    def reverse(A):
        return np.roll(A[::-1,::-1,::-1,::-1],(1,)*4,axis=axis)
    for i in axis:
        for j in axis:
            close(C[i,j],reverse(C[j,i]),"exchange")
    c=C[0,0][(0,)*4]
    longitudinal=(1-1/N**4)/4
    close(4*c,3*f.mean(),"transverse trace")
    close(2*(Z[0][(0,)*4]-Z[0][tuple(e[0])]),2*longitudinal,
          "longitudinal projector")
    haar=-4*c
    ghost0=-8*c*longitudinal
    ghost1=0.
    for i,j in product(axis,repeat=2):
        A=Z[j]+shift(Z[j],e[i])
        B=Z[i]+shift(Z[i],e[j])
        ghost1+=3*np.sum(C[i,j]*A*reverse(B))
    faces=[[(i,origin,1),(j,e[i],1),(i,e[j],-1),(j,origin,-1)]
           for i,j in combinations(axis,2)]
    W=np.array([[1,0,0,1],[0,1,0,-1],[0,0,1,1]])
    for sel in combinations(range(4),3):
        close(np.linalg.det(W[:,sel]),1.,"triple minors")
    quartic,cubic=0.,0.
    for pi,p in enumerate(faces):
        S=np.array([[a*b*C[i,j][tuple(x-y)] for j,y,b in p] for i,x,a in p])
        close(S.sum(),2*(1-1/N**4)/4,"unit face stiffness")
        quartic-=fourth_moment(S)
        for qi,q in enumerate(faces[:pi+1]):
            A=np.array([[a*b*shift(C[i,j],x-y) for j,y,b in q] for i,x,a in p])
            T=np.einsum("ia,ab...,jb->ij...",W,A,W,optimize=True)
            det=(T[0,0]*(T[1,1]*T[2,2]-T[1,2]*T[2,1])
                -T[0,1]*(T[1,0]*T[2,2]-T[1,2]*T[2,0])
                +T[0,2]*(T[1,0]*T[2,1]-T[1,1]*T[2,0]))
            if N<=4:
                sample=A[:,:,1,0,0,0]
                ind=list(combinations(range(4),3))
                total=sum(np.linalg.det(sample[np.ix_(i,j)]) for i,j in product(ind,repeat=2))
                close(total,det[1,0,0,0],"cubic all ordered minors")
            cubic+=(1 if pi==qi else 2)*3*det.sum()
    return np.array([haar,ghost0,ghost1,quartic,cubic])


def flat_dense():
    # An independent calculation on the 2^4 torus, using the full plaquette
    # incidence matrix and actual three-color cross-product generators.
    from itertools import permutations
    sites=list(product(range(2),repeat=4))
    idx={x:i for i,x in enumerate(sites)}
    E,M=4*len(sites),len(sites)
    D=np.zeros((E,M))
    curl=[]
    triples=[]
    for k,x in enumerate(sites):
        def jump(i):
            y=list(x)
            y[i]=1-y[i]
            return idx[tuple(y)]
        for i in range(4):
            D[4*k+i,k]=1.
            D[4*k+i,jump(i)]=-1.
        for i,j in combinations(range(4),2):
            ids=[4*k+i,4*jump(i)+j,4*jump(j)+i,4*k+j]
            row=np.zeros(E)
            row[ids]=[1,1,-1,-1]
            triples.append(ids)
            curl.append(row)
    curl=np.array(curl)
    close(curl@D,0.,"flat chain")
    spec,V=np.linalg.eigh(curl.T@curl)
    L=V[:,spec>1.e-8]/np.sqrt(spec[spec>1.e-8])
    C=L@L.T
    close(C@D,0.,"dense gauge")
    Z=np.linalg.pinv(D)
    Haar=-np.trace(C)
    G2,G11=0.,0.
    for w in L.T:
        for direction in np.eye(3):
            A=skew(direction)
            step=np.kron((w[:,None]*np.abs(D))@Z,-A)
            step2=np.kron(((w*w)[:,None]*D)@Z,A@A/3.)
            G2+=np.trace(step2)
            G11-=.5*np.sum(step*step.T)
    T=np.zeros((E,E,E))
    Q=0.
    for ids in triples:
        signs=np.array([1,1,-1,-1])
        for ijk in combinations(range(4),3):
            for perm in permutations(ijk):
                det=(-1)**sum(i>j for i,j in combinations(perm,2))
                T[tuple(ids[i] for i in perm)]+=det*np.prod(signs[list(perm)])
        # Exact fourth-degree cubature by polarization in 12 variables.
        W=C[np.ix_(ids,ids)]*np.outer(signs,signs)
        eig,U=np.linalg.eigh(W)
        basis=np.kron(U*np.sqrt(np.maximum(0.,eig)),np.eye(3)).T
        unit=evaluate_plaquette(basis.reshape(-1,4,3))[1]
        a,b=np.array(list(combinations(range(12),2))).T
        pos=evaluate_plaquette((basis[a]+basis[b]).reshape(-1,4,3))[1]
        neg=evaluate_plaquette((basis[a]-basis[b]).reshape(-1,4,3))[1]
        Q-=3*unit.sum()+np.sum(.5*(pos+neg)-unit[a]-unit[b])
    Tk=np.einsum("abc,ai,bj,ck->ijk",T,L,L,L,optimize=True)
    dense=np.array([Haar,G2,G11,Q,.5*np.sum(Tk**2)])/M
    fft=flat_terms(2)
    err=close(dense,fft,"dense vs Fourier",2.e-11)
    print("dense     N=2 all five terms vs Fourier, max %.3g"%err)


if __name__=="__main__":
    powers()
    chart()
    quadrature()
    row_bound()
    pair_bound()
    seam()
    flat_dense()
    print("N       Haar        FP(2)      FP(1,1)      -S4          cubic       total")
    vals=[]
    for n in (3,4,6,8,12,16):
        terms=flat_terms(n)
        vals.append(terms.sum())
        print("%2d"%n,*(f"{v:11.7f}" for v in (*terms,terms.sum())))
    verify(np.all(np.isfinite(vals)),"finite flat checks")
    print("passed",checks,"checks")

