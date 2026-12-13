"""Independent exact checks of (80)-(85) with asymmetric deletion and charge masks."""
from fractions import Fraction as F
from itertools import product
import json

import numpy as np


def trans(r,n):
    # Laziness, two-way steps, and full-support uniform refresh.
    shift=np.roll(np.eye(n,dtype=int),1,axis=0)
    K=r*(2*np.eye(n,dtype=int)+shift+shift.T)+np.ones((n,n),dtype=int)
    H=K.astype(object)/F(4*r+n)
    assert (H.sum(1)==1).all()
    return H


def samples(n,r0,s,d):
    H=trans(r0,n)
    D0,C0=[np.linalg.matrix_power(H,v//2) for v in (d,s-d)]
    D,C=D0@D0,C0@C0
    W=D@C
    z,k,L=map(np.trace,[W,D,C])
    ell=np.trace(C@C)
    assert k>=L>=z>=ell>=1 and (L/z)**(s-d)<=(k/z)**d
    B=16*k*L/z
    mu=F(1,n)
    assert (W.diagonal()==z*mu).all()
    M=C/(z*mu)
    N=D0@C0
    nu=(N**2/z).ravel()
    f=((D0[:,:,None]*C0[:,None,:])/N[None,:,:]/mu).reshape(n,-1)
    assert (f@nu==1).all() and (f.sum(0)==n).all()
    P=D*C/z
    joint=(f*nu[None,:])@f.T
    assert (joint*mu**2==P).all()
    assert np.sum(joint/M)*mu**2<=1
    assert np.sum(M*M)*mu**2==ell/z**2 and M.trace()*mu==L/z
    inner=0
    # Aggregate each ordered pair (i,j) with hold-out partner (u,v).
    end=np.empty((n,n,n,n),dtype=object)
    both=np.empty_like(end)
    for i,j,u,v in np.ndindex(end.shape):
        a,b=D[i,j]*D[u,v],D[u,j]*D[i,v]
        c,h=C[i,j]*C[u,v],C[u,j]*C[i,v]
        end[i,j,u,v]=a*c*b/((a+b)*z**2)
        both[i,j,u,v]=2*a*c*b*h/((a*c+b*h)*z**2)
        assert 4*(end[i,j,u,v]+b*h*a/((a+b)*z**2))>=2*both[i,j,u,v]
    switches=end.sum((2,3))/P
    assert (switches**2*P).sum()<=k/z**3
    assert 2*end.sum()<=np.trace(W@W)/z**2
    assert 2*end.sum()>=z**4/(k**4*L)
    blocked=(P<=F(1,32))
    holes=list(zip(*np.where(blocked),strict=True))
    # Include the full array and non-symmetric cuts, without large state enumeration.
    cuts=[()]
    cuts += [(rank,) for rank in holes]
    cuts += [(p,q) for ix,p in enumerate(holes) for q in holes[ix+1:ix+3]]
    counts=[0]*4
    for cut in cuts:
        A=np.ones((n,n),dtype=object)
        for x,y in cut: A[x,y]=0
        if (A*P).sum()<F(31,32): continue
        grid=A[:,:,None,None]*A[None,None,:,:]
        all4=grid*grid.transpose(0,3,2,1)
        t=(end*grid).sum()
        T=(both*all4).sum()
        r=joint*A
        o=np.minimum(r[:,None,:],r[None,:,:]).sum(2)*mu
        assert (o**2).sum()*mu**2<=T<=4*t
        g=np.minimum(f,B)*((A@f)*mu>=F(3,4))
        if n>=2:
            assert ((f*nu).sum(1)==1).all()
        assert (g*nu).sum()*mu>=F(5,8)
        Lg=(g*nu)@g.T
        assert (Lg<=2*B*o).all()
        Dg=Lg*A
        pp=Dg.sum()*mu**2
        diff=(M*Dg).sum()*mu**2
        loss=(M*Dg**2).sum()*mu**2
        assert pp>=F(23,64) and diff>=pp**2
        assert loss<=32*B*B*(L/z)*T
        jp=(M*o).sum()*mu**2
        assert jp*jp<=T*ell/z**2
        assert jp*L/z>=F(8,9)*diff**3/loss
        levels=sorted({F(0)}|set(Dg.flat))
        v2=F(0)
        for low,high in zip(levels,levels[1:]):
            band=(Dg>=high)
            v=(M*band).sum()*mu**2
            u=(M*(band.astype(object)@band.T)).sum()*mu**3
            assert u*L/z>=v*v
            v2+=(high-low)*v*v
            inner+=1
        assert jp*L/z>=v2>=F(8,9)*diff**3/loss
        assert T**3*ell/z**2 >= pp**12 / (36*(L/z)**2*B**2)**2
        assert (2**17*t)**3>=z**2/ell/(k*(L/z)**2)**4
        counts[0]+=1
        counts[1]+=int(not np.array_equal(A,A.T))
        counts[2]+=int((g==0).any())
        counts[3]+=int((g<f).any())
    return counts+[inner]


def graph():
    # Exact success, testing both degree branches on every graph on four vertices.
    loops=[(i,j) for i in range(4) for j in range(i,4)]
    weights=[(1,1,1,1),(1,1,1,29),(1,2,5,24),(1,16,16,1)]
    ns=5
    classes=[]
    for a,b,c in product(range(ns+1),repeat=3):
        d=ns-a-b-c
        if d<0: continue
        v=(a,b,c,d)
        from math import factorial
        w=factorial(ns)
        need=0
        for x in v: w//=factorial(x)
        for l,(i,j) in enumerate(loops):
            if v[i] and v[j] and (i!=j or v[i]>=2):
                need|=1<<l
        classes.append((need,v,w))
    cases=[0,0,0]
    for m in weights:
        total=sum(m)
        masks=[i for i in range(16) if 32*sum(m[j] for j in range(4)
                if not i>>j&1)<=total]
        for adj in range(1<<len(loops)):
            degree=[0]*4
            tau=total**2
            val=0
            for mask in masks:
                s=0
                for l,(i,j) in enumerate(loops):
                    if adj>>l&1 and mask>>i&1 and mask>>j&1:
                        s+=m[i]*m[j]*(1+(i!=j))
                        if mask==15:
                            degree[i]+=m[j]
                            if i!=j: degree[j]+=m[i]
                tau=min(tau,s)
            if not tau:
                cases[0]+=1
                continue
            for need,v,w in classes:
                if need&adj:
                    for j,k in enumerate(v): w*=m[j]**k
                    val+=w
            if 32*sum(a for a,b in zip(m,degree) if b*b>tau)>=total:
                cases[1]+=1
                t=sum(a*b for a,b in zip(m,degree))
                assert t*t*32**2>=tau*total**2
                assert (total**ns-val)*total**(2*(ns//2))<=total**ns*(total**2-t)**(ns//2)
            else:
                cases[2]+=1
                # Move the radical in (84) to the right before squaring.
                diff=(total**ns-val)*tau*ns*ns-4*total**2*val
                assert diff<=0 or diff**2<=16*total**2*ns*ns*tau*val**2
    assert sum(cases)==len(weights)*1024 and min(cases)>0
    return cases


def recurrence():
    assert F((2**17)**3,4**3)*(F(23,64)**6/9216)**2>1
    count=0
    for h in range(1,41):
        x=F(0)
        for j in range(1,81):
            x=(5*x+5*h+2-h*j)/4
            assert x==2*(F(5,4)**j-1)+h*j
            count+=1
    return count


def audit():
    tuples=[(n,r,s,d) for n in (3,4,5,6) for r in (1,9,80,800)
            for s,d in ((4,2),(8,2),(8,4),(12,2),(20,4))]
    summary=[sum(v) for v in zip(*(samples(*args) for args in tuples),strict=True)]
    return {'chains':len(tuples),'cuts_asymmetric_rejected_changed_levels':summary,
            'graphs_inactive_high_low':graph(),'recurrence':recurrence()}


if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions must be enabled')
    print(json.dumps(audit(),sort_keys=True))
