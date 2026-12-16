#!/usr/bin/env python3
"""Finite checks for the comparison in MS1--57. No claim on physical uniformity."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from itertools import product, combinations
from fractions import Fraction as Q
from math import cos,sqrt,pi,log
import numpy as np
from numpy import linalg as la

rng=np.random.default_rng(160149)


def le(a,b,tol=5e-9):
    assert np.all(np.asarray(a)<=np.asarray(b)+tol*(1+np.abs(b))), (a,b)


def close(a,b,tol=5e-9):
    assert np.allclose(a,b,rtol=tol,atol=tol), (a,b)


def psd(A):
    close(A,A.T)
    le(0.,la.eigvalsh(A)[0],1e-8)


def original_ring(n,beta,h):
    words=np.array(list(product([-1,1],repeat=n)))
    f=words* (np.roll(words,-1,axis=1)*beta + h)
    p=np.exp(f.sum(axis=1))
    p/=p.sum()
    return words,p


def freeze(words,p,U):
    # Symmetric form after conjugating by sqrt(p)
    ext=sorted(set(range(words.shape[1]))-set(U))
    q=words[:,ext]@(1<<np.arange(len(ext)))
    _,j=np.unique(q,return_inverse=True)
    H=np.eye(j.max()+1)[j]*np.sqrt(p)[:,None]
    H/=la.norm(H,axis=0)[None,:]
    return H@H.T


def mix(w,p,P):
    scale=np.sqrt(p)
    return P*scale[None,:]/scale[:,None]


def ring_test():
    checks=0
    for n in (4,6,8):
        for beta in (.07,.65,1.25,1.9):
            w,p=original_ring(n,beta,rng.uniform(-.25,.25,size=n))
            d=len(p)
            s=n//2
            f=np.sqrt(p)*w[:,0]
            g=np.sqrt(p)*w[:,s]
            I=np.eye(d)
            ds=[tuple((i+j)%n for j in range(r))
                for i in range(n) for r in range(1,s+1)]
            Ps=[freeze(w,p,U) for U in ds]
            ns=len(ds)
            A=np.array([I-P for P in Ps])
            inc=np.zeros((ns,ns),dtype=bool)
            angles=np.array([sum((min(k,n-k)/s) for k in U)/len(U)
                             if not (0 in U or s in U) else float(s in U)
                             for U in ds])*pi
            for i,U in enumerate(ds):
                for j in range(i):
                    V=ds[j]
                    edge=(not (set(U)<=set(V) or set(V)<=set(U))
                           and any((x-y)%n in [0,1,n-1] for x in U for y in V))
                    # independent product if disjoint, tower law if nested
                    inc[i,j]=inc[j,i]=edge
                    if not edge and n<8:
                        close(A[i]@A[j],A[j]@A[i])
            U=(f+g)/2
            V=(f-g)/2
            for _ in range(4):
                weights=np.exp(rng.uniform(-2.,2.,size=ns))
                H=np.einsum("i,ijk->jk",weights,A)
                C=np.einsum("i,ijk->jk",weights*np.cos(angles),A)
                S=np.einsum("i,ijk->jk",weights*np.sin(angles),A)
                W=1-np.cos(angles[:,None]-angles[None,:])
                M=np.sqrt(np.outer(weights,weights))*inc*W
                kappa=la.eigvalsh(M)[-1]
                psd(H@H+kappa*H-C@C-S@S)
                close(C@V,H@U)
                close(S@U,np.zeros(d))
                close(S@V,np.zeros(d))
                z=kappa*la.solve(H+kappa*I,U)
                le(la.norm(U-z)**2+z@H@z/kappa,V@V)
                le(f@g,U@z)
                rank=np.array([len(c)*ns+i for i,c in enumerate(ds)])
                G=inc&(rank[:,None]>rank[None,:])
                d0=(weights@G).max()
                d2=(weights@(G*W**2)).max()
                for eta in (.125,.5,1.,1.4):
                    k=4*sqrt(d0*d2)+d2/eta
                    psd((1+eta)*H@H+k*H-C@C-S@S)
                    checks+=1
                for _ in range(10):
                    q=rng.normal(size=d)
                    t=(A@q)*weights[:,None]
                    gram=t@t.T
                    E=q@H@q
                    pos=np.maximum(gram,0.).sum()
                    neg=np.minimum(gram,0.)
                    le(-neg.sum(),2*sqrt(E*d0*pos))
                    le(-(W*neg).sum(),2*sqrt(E*d2*pos))
                    le(la.norm(C@q)**2+la.norm(S@q)**2,
                       la.norm(H@q)**2+2*sqrt(E*d2*pos))
    print("MS1--10 overlapping interval estimates",checks)


def variational():
    # Two scales and actual rare full-path events
    count=0
    for n in (4,6,8):
        for beta in (.1,.7,1.2,2.):
            w,p=original_ring(n,beta,0.)
            d=len(p)
            s=n//2
            D=np.eye(d)
            f,g=np.sqrt(p)*(w[:,0]+1)/2,np.sqrt(p)*(w[:,s]+1)/2
            u=(f+g)/2
            G=[]
            for r in (1,2):
                Qs=np.stack([D-freeze(w,p,[(i+j)%n for j in range(r)])
                             for i in range(n)])
                G.append(np.sum(Qs,axis=0)/r**3)
            for k in (.001,.08,1.,10.):
                def calc(r):
                    H=G[0]*r+G[1]*(1-r)
                    v=k*la.solve(H+k*D,u)
                    term=(u@u-v@u)
                    grad=(v@(G[0]-G[1])@v)/k
                    return term,grad,v
                lo,hi=0.,1.
                for _ in range(48):
                    t=.5*(lo+hi)
                    if calc(t)[1]>0: lo=t
                    else: hi=t
                a,h,v=calc((lo+hi)/2)
                close(a,la.norm(v-u)**2+
                      max([v@b@v/k for b in G]))
                le(0.,v)
                le(v,np.sqrt(p))
                close(v@np.sqrt(p),.5)
                close((calc(.350001)[0]-calc(.349999)[0])/2e-6,
                      calc(.35)[1],1e-6)
                for t in np.arange(11)/10:
                    le(calc(t)[0],a)
                count+=1
    print("MS22--24 simultaneous objective and directional derivatives",count)

def tilted_paths():
    # P,Q,M along a shared sample. Matrix product and a direct enumeration
    # of all paths agree even at zero density.
    nc=0
    count=0
    for n in (2,3):
        for beta in (.1,.7,1.8):
            w,p=original_ring(n,beta,rng.uniform(-.1,.1,size=n))
            d=len(p)
            I=np.eye(d)
            levels=[(0,),(1,),((n-1)%n,0)]
            levels.append((n-1,))
            Ps=[freeze(w,p,x) for x in levels]
            Ks=[mix(w,p,T) for T in Ps]
            ix=np.indices((d,)*5).reshape(5,-1)
            rlaw=p[ix[0]].copy()
            for j,K in enumerate(Ks):
                rlaw*=K[ix[j],ix[j+1]]
            close(rlaw.sum(),1.)
            for i in range(12):
                f=(rng.uniform(0.,1.,size=d)>.6).astype(float)
                f[0]=1.
                if i%2:
                    f+=10**(-i)
                a=p@f**2
                pr=p*f**2/a
                state=f*np.sqrt(p)
                Pi=rlaw*f[ix[0]]**2/a
                mid=rlaw*f[ix[0]]*f[ix[-1]]/a
                Qi=pr[ix[0]].copy()
                B=I
                V=I
                e=0.
                ex=0.
                for j,(K,T) in enumerate(zip(Ks,Ps)):
                    ss=K@(f*f)
                    ratio=(K*f[None,:]**2)/np.where(ss[:,None]>0.,ss[:,None],1.)
                    close(pr@ratio,pr)
                    Qi*=ratio[ix[j],ix[j+1]]
                    bm=(np.sqrt(f[:,None]*f[None,:])*T
                          /np.sqrt(np.where(ss[:,None]>0.,ss[:,None],1.)))
                    psd(bm)
                    psd(I-bm)
                    loss=state@(I-T)@state
                    e+=loss
                    le(state@(I-bm)@state,1.5*loss)
                    ex+=pr@((np.sqrt(K)-np.sqrt(ratio))**2).sum(axis=1)
                    B=B@bm
                    V=V@T
                close(Pi.sum(),1.)
                close(Qi.sum(),1.)
                close(mid.sum(),state@V@state/a)
                close(np.sum(np.sqrt(mid*Qi)),state@B@state/a)
                le(np.sum((np.sqrt(Pi)-np.sqrt(mid))**2),4*e/a)
                le(np.sum((np.sqrt(Qi)-np.sqrt(mid))**2),6*e/a)
                le(np.sum((np.sqrt(Pi)-np.sqrt(Qi))**2),min(20*e/a,10*ex))
                le(ex,2*e/a)
                vals=f[ix]
                mv=np.abs(vals-vals[0]).max(axis=0)
                diff=rlaw@np.square(mv)
                le(diff,40*e)
                close(rlaw@(np.diff(vals,axis=0)**2).sum(axis=0),2*e)
                count+=len(Pi)
                nc+=1
    print("MS33,37,39--45 complete trajectories",nc,count)


def rational_tree():
    # Root likelihoods and an exact stopped identity on two binary trees.
    # Use conditional squares of rational pairs (p,1-p).
    grid=[(Q(1),Q(0)),(Q(0),Q(1)),(Q(3,5),Q(4,5)),(Q(4,5),Q(3,5)),
          (Q(5,13),Q(12,13)),(Q(12,13),Q(5,13))]
    count=0
    thresholds=set()
    for i,j in product(range(6),repeat=2):
        for a,b in product(range(6),repeat=2):
            level=[(Q(1),Q(1),False)]
            bill=Q(0)
            loss=Q(0)
            for depth in range(4):
                new=[]
                for k,(x,y,halt) in enumerate(level):
                    left=grid[(i+k*a+depth*b)%6]
                    right=grid[(j+k*b+depth*a)%6]
                    der=1-sum([s*t for s,t in zip(left,right)])
                    bill+=y*y*2*der
                    if not halt:
                        loss+=x*y*der
                    for c,d in zip(left,right):
                        if halt:
                            new.append((x*c,y*d,True))
                        elif d==0:
                            new.append((x*c,Q(0),True))
                        else:
                            hit=x*c>=2*y*d
                            if hit:
                                thresholds.add(depth+1)
                            new.append((x*c,y*d,hit))
                level=new
            aff=sum(x*y for x,y,_ in level)
            assert 2*(1-aff)<=10*bill
            assert 0<=loss<=bill
            assert 1-aff<=5*loss
            count+=1
    assert len(thresholds)==4
    print("MS43 rational path laws, including singular branches",count)

def local_sum():
    # Independent construction in the first chaos of a Gaussian path.
    # The precision is tridiagonal with periodic boundary conditions.
    # The projection Q_D has range span of the precision columns in D.
    cnt=pairs=0
    for n in (21,48,96,159):
        j=np.arange(n)
        circ=lambda x:np.minimum(x%n,(-x)%n)
        d=circ(j[:,None]-j)
        for mass in (.01,.2,1.):
            L=(mass**2+2)*np.eye(n)-(d==1).astype(float)
            R=la.cholesky(L).T
            cols,cent,rad,rate=[],[],[],[]
            for k in range(n):
                cols.append(R[:,k])
                cent.append(k)
                rad.append(0)
                rate.append(1.)
            # Layer zero is diffusion. Set increments at the identical centre.
            for w in [1,2,4,8,16,32]:
                if 3*w>n:continue
                for i in range(0,n,max(1,w//2)):
                    T=la.qr(R[:,(j[i]+np.arange(-w,w+1))%n])[0]
                    cols.append(T)
                    cent.append(i)
                    rad.append(w)
                    rate.append(rng.uniform(.2,1.)/w**2)
            cent=np.array(cent)
            rad=np.array(rad)
            rate=np.array(rate)
            d1=circ(cent[:,None]-cent[None,:])
            for freq in (1,2,4):
                phi=np.c_[np.cos(2*pi*freq*cent/n),np.sin(2*pi*freq*cent/n)]
                w=np.maximum(0.,1-phi@phi.T)
                for phase in (0,1):
                    z=rng.normal(size=n)
                    if phase==0:
                        z=la.solve(R,z)
                    f=np.stack([c*T@(T.T@z) if T.ndim>1 else c*T*(T@z)
                                for c,T in zip(rate,cols)])
                    gram=f@f.T
                    graph=d1<=3*np.maximum(1,np.maximum(rad[:,None],rad[None,:]))
                    close(gram[~graph],np.zeros_like(gram[~graph]))
                    le(-np.sum(w*gram),-np.sum(w*gram*graph))
                    total=np.square(phi.T@f).sum()-np.square(f.sum(axis=0)).sum()
                    close(total,-np.sum(w*gram))
                    charged=0.
                    for r in sorted(set(rad)):
                        i=np.where(rad==r)[0]
                        j=np.where(rad<r)[0]
                        d0=d1[i][:,i]
                        charged-=np.sum((d0<=3*max(1,r))*w[i][:,i]*gram[i][:,i])
                        if r==0:continue
                        net=[]
                        for a in range(n):
                            if not net or min(circ(np.array(net)-a))>=r:
                                net.append(a)
                        net=np.array(net)
                        dist=circ(cent[:,None]-net)
                        cuts=np.maximum(0.,2-dist/r)
                        cuts/=cuts.sum(axis=1)[:,None]
                        other=np.clip(6-dist/r,0.,1.)
                        pair_weight=cuts[i]@other[j].T
                        close(pair_weight[d1[i][:,j]<=3*r],1.)
                        le(pair_weight,1.)
                        chunk=0.
                        for k,t in enumerate(net):
                            point=np.array([cos(2*pi*freq*t/n),np.sin(2*pi*freq*t/n)])
                            u=phi[i]-point
                            v=phi[j]-point
                            aa,bb=cuts[i,k,None]*f[i],other[j,k,None]*f[j]
                            t0=np.square(u).sum(axis=1)@aa@bb.sum(axis=0)
                            t1=np.square(v).sum(axis=1)@bb@aa.sum(axis=0)
                            t2=((u.T@aa)*(v.T@bb)).sum()
                            chunk+=.5*(t0+t1-2*t2)
                            s=other[:,k]
                            close(s[j]@f[j],s@f-s[rad>=r]@f[rad>=r])
                        close(chunk,np.sum(w[i][:,j]*gram[i][:,j]*pair_weight))
                        charged-=2*chunk
                        pairs+=len(i)*len(j)
                    le(total,charged)
                    cnt+=1
    print("MS12--19 mixed levels, signed expansions and pairs",cnt,pairs)


def red_team():
    # Products of changing deterministic reflections.
    # Each matrix has a negative eigenvalue -1. Under a standard Gaussian
    # the two-coordinate maps preserve the law and are reversible.
    for m in (32,256,2048):
        s=pi/m
        T=np.array([[cos(s),-np.sin(s)],[np.sin(s),cos(s)]])
        U=np.diag([1.,-1.])
        P=U
        Q0=T@U
        close(P,P.T)
        close(Q0,Q0.T)
        close(Q0@Q0,np.eye(2))
        f=np.array([1.,0.])
        tot=m*(la.norm(f-P@f)**2+la.norm(f-Q0@f)**2)
        loss=la.norm(f-la.matrix_power(Q0@P,m)@f)**2
        le(tot,pi**2/m)
        close(loss,4.)
    # fixed and postselected increments of an independent product
    for n in (4,8,12):
        p=Q(1,2*n)
        # iid Bernoulli p, indicator of all zeros
        fixed=(1-p)**(n-1)*p*(1-p)
        post=2*(1-p)**(n-1)*p*n
        assert post>=n*fixed and p*n<=1-p
        assert post>Q(1,2)
    print("negative spectra and adaptive location examples OK")


def quotient_fibres():
    # Exact finite analogue of MS49. Binary lifts of three plaquettes.
    # A shared outside report keeps noisy representatives in two separated
    # cells. Flip both far components, but use V unchanged in the difference.
    cases=0
    for a in range(2,8):
        for n in (1,2,3):
            states=list(product(range(2),repeat=n))
            for left,right in product(range(2),repeat=2):
                D=Q(0)
                D2=Q(0)
                cross=Q(0)
                for s,t in product(states,repeat=2):
                    def weight(v,x):
                        return (1+a*(v[0]==x))*int(np.prod([a+int(e) for e in v[1:]]))
                    def label(v,x):
                        return (sum(v)+2*x+sum(j*e for j,e in enumerate(v)))**2
                    w=weight(s,left)*weight(t,right)
                    # Exterior plaquettes fill by swapping opposite signs.
                    s1,t1=(s[0],)+t[1:],(t[0],)+s[1:]
                    assert w==weight(s1,left)*weight(t1,right)
                    D+=w*(label(s,left)-label(t,right))
                    D2+=w*(label(s1,left)-label(t,right))
                    cross+=w*(label(s1,left)*label(t,right)-label(s,left)*label(t,right))
                    cases+=1
                assert D==D2
                if n>1:
                    assert cross!=0
    print("lift conditional means, the one-sided pair need not have the old law",cases)


def face_swaps():
    # 4D cubical geometry with sparse exact sign fillings. Distinct fillings
    # need not be disjoint as edge chains. Quaternions stay near their reports.
    dims=4
    length=9
    def step(x,j,d=1):
        t=list(x)
        t[j]=(t[j]+d)%length
        return tuple(t)
    def incident(x,i):
        for j in range(dims):
            if i==j: continue
            for a in (x,step(x,j,-1)):
                yield a,min(i,j),max(i,j)
    def edges(p):
        x,i,j=p
        return ((x,i),(step(x,i),j),(step(x,j),i),(x,j))
    def faces(x,i,j,k):
        for a,b,c in ((i,j,k),(i,k,j),(j,k,i)):
            yield x,a,b
            yield step(x,c),a,b
    def cobdry(A):
        S=set()
        for e in A: S.symmetric_difference_update(incident(*e))
        return S
    def boundary(S):
        T=set()
        for x,i,j in S:
            for k in range(dims):
                if k==i or k==j: continue
                ids=tuple(sorted((i,j,k)))
                for y in x,step(x,k,-1):
                    T.symmetric_difference_update({(y,)+ids})
        return T
    def quat(x,y):
        a,b,c,d=x
        i,j,k,l=y
        return (a*i-b*j-c*k-d*l,a*j+b*i+c*l-d*k,
                a*k-b*l+c*i+d*j,a*l+b*k-c*j+d*i)
    def value(p,q):
        a,b,c,d=[q[e] for e in edges(p)]
        return float(np.dot(quat(a,b),quat(d,c)))
    def sign(p,S):
        return -1 if sum(e in S for e in edges(p))%2 else 1
    def unit():
        q=rng.normal(size=4)
        return q/la.norm(q)
    cnt=checks=0
    for it in range(64):
        a=(1,1,1,1)
        b=(6,6,6,6)
        cut={(a,0),(step(a,0),1)} if it%2 else {(a,1)}
        cut2={(b,2),(step(b,1),0)}
        A=cobdry(cut)
        B=cobdry(cut2)
        assert A.isdisjoint(B) and not boundary(A|B)
        for x,i,j in A:
            for k in set(range(dims))-{i,j}:
                for v in (x,step(x,k,-1)):
                    cube=tuple(faces(v,*sorted((i,j,k))))
                    assert not B.intersection(cube) and len(A.intersection(cube))%2==0
                    checks+=1
        touched=set().union(*(set(edges(p)) for p in A))
        neigh=set().union(*(set(incident(*e)) for e in touched))
        assert B.isdisjoint(neigh)
        region=set().union(*(set(edges(p)) for p in neigh))
        signed=set(e for e in sorted(region) if rng.integers(2))
        signed2=signed^cut^cut2
        # Optional noncontractible closed sign and vertex gauge transformations.
        vert=step(a,0)
        signed2^=set(e for e in region if e[0][0]==1 and e[1]==0)
        signed2^=set((x,i) for x,i in region if x==vert or step(x,i)==vert)
        U={e:unit() for e in sorted(region)}
        sig=.015
        V={e:np.array(U[e])+sig*unit() for e in sorted(region)}
        V={e:q/la.norm(q) for e,q in V.items()}
        U1={e:V[e] if e in touched else U[e] for e in region}
        V1={e:U[e] if e in touched else V[e] for e in region}
        for p in sorted(neigh):
            q=edges(p)
            f,g=sign(p,signed),sign(p,signed2)
            assert (f!=g)==(p in A)
            if p in A:
                close(f*value(p,U),sign(p,signed2^cut)*value(p,V1))
                close(g*value(p,V),sign(p,signed^cut)*value(p,U1))
            else:
                # All 16 swaps have the same lower envelope. Quadratic size.
                assert sign(p,signed^cut)==f and sign(p,signed2^cut)==g
                def orbit(X,Y):
                    vals=[]
                    for root in product((0,1),repeat=3):
                        mask=(0,)+root  # complement gives the same sum
                        W=[X,Y]
                        vals.append(f*sum(value(p,{e:W[j^flip][e] for e,j in zip(q,mask)})
                                          for flip in (0,1)))
                    return np.array(vals)
                x,y=orbit(U,V),orbit(U1,V1)
                close(np.sort(x),np.sort(y))
                le(np.ptp(x),32*sig**2)
            cnt+=1
    print("4D cube closures and two-replica quaternion factor checks",checks,cnt)


if __name__=="__main__":
    ring_test()
    variational()
    local_sum()
    tilted_paths()
    rational_tree()
    red_team()
    quotient_fibres()
    face_swaps()
