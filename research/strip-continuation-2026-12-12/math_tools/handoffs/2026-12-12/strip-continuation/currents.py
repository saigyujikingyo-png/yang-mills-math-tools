"""Exact full-circle Z2 plaquette and the stopped and two-feature tests."""
import itertools as it
from fractions import Fraction as Q
from math import log,exp,atanh
import numpy as np

def det(a):
    if len(a)==1:return a[0][0]
    return sum((-1)**j*v*det([r[:j]+r[j+1:] for r in a[1:]]) for j,v in enumerate(a[0]))

def rank(rows):
    rows=[[Q(y) for y in row] for row in rows]
    dim=len(rows[0])
    j=0
    for k in range(dim):
        i=next((i for i in range(j,len(rows)) if rows[i][k]),None)
        if i is None:continue
        rows[j],rows[i]=rows[i],rows[j]
        for i in range(j+1,len(rows)):
            if rows[i][k]:
                s=rows[i][k]/rows[j][k]
                rows[i]=[a-s*b for a,b in zip(rows[i],rows[j])]
        j+=1
    return j

def z2():
    # Single spatial square. beta_e=beta_m=log(2), N=4. All factors integer-scaled.
    x=np.array(list(it.product((-1,1),repeat=4)),dtype=np.int64)
    B=np.prod(x,axis=1)
    W=2**(1+B)
    K=2**(4+x@x.T)
    Kg=sum(2**(4+(x*g)@x.T) for g in x[B==1])
    # Leave both internal gauge sums unnormalized, two fewer than in Tr(T^4).
    X=np.repeat(x,len(x),axis=0)
    Y=np.tile(x,(len(x),1))
    a,b=np.prod(X,axis=1),np.prod(Y,axis=1)
    U=np.stack([np.ones_like(a),a,b,a*b],axis=1)
    arm=(W[:,None]*Kg*W[None,:]).reshape(-1)
    frontier=np.kron(K,K)
    # Bound total by positivity of all terms. Use exact Python int for the check.
    bound=(int(arm.max())*len(X))**2*int(frontier.max())
    assert bound<2**63
    p=frontier*arm[:,None]*arm[None,:]
    T=(W[:,None]*Kg).astype(object)
    Z=int(np.trace(np.linalg.matrix_power(T,4)))//64
    assert Z==int(p.sum())
    H=np.concatenate([X,Y],axis=1)
    C=(H[:,None,:]+H[None,:,:])//2
    D=(H[:,None,:]-H[None,:,:])//2
    basis=[]
    for j in (0,4):
        # All arbitrary functions of the single cut noiseless sum, all four directions.
        idx=(C[:,:,j:j+4]+1)@np.array([1,3,9,27])
        out=np.zeros((81,4,4),dtype=np.int64)
        for k in range(4):
            G=p*D[:,:,j+k]
            for t in range(4):
                np.add.at(out[:,k,t],idx,(G*U[:,t,None]))
        assert np.all(out[:,:,0]==0)
        basis.append(out.reshape(-1,4).tolist())
    A=D[:,:,0]*np.prod(C[:,:,1:4],axis=2)
    Bp=D[:,:,4]*np.prod(C[:,:,5:8],axis=2)
    A3=A*np.prod(C[:,:,4:8],axis=2)
    tab=[[int(((p*h).sum(axis=1)@u)) for u in U.T] for h in (A,Bp,A3)]
    assert all(z[0]==0 for z in tab)
    rows=[row[1:] for row in tab]
    r=[rank(basis[0]),rank(basis[1]),rank(basis[0]+basis[1]),rank(tab)]
    assert r==[1,1,2,3] and det(rows)!=0
    Qg=(U.T@p@U).tolist()
    assert all(det([r[:k] for r in Qg[:k]])>0 for k in range(1,5))
    # A bounded independent-Gaussian probe. Under conditional integration,
    # the mean of sign(G_i) is erf(sqrt(2*theta*beta)) times C_i.
    from math import erf,sqrt
    theta=.5
    c0=erf(sqrt(2*theta*log(2)))
    mat=np.asarray(rows)/Z*(2*sqrt((1-theta)*log(2)))
    mat=mat*np.array([c0**3,c0**3,c0**7])[:,None]/sqrt(2)
    assert np.linalg.svd(mat,compute_uv=False)[-1]>0
    return dict(partition_scaled=Z,ranks=r,signed_table=rows,signed_det=str(det(rows)),
                original_reflection=Qg,feature_singular_values=np.linalg.svd(mat,compute_uv=False).tolist())

def tilt():
    # Cover the endpoint choices including opposite signs and zero.
    ulist=[-.25,-.125,-.0125,0,.05,.15,.25]
    stop=[0,0,0]
    slack=0.
    for u,x,y,d,e,z in it.product(ulist,(-1,-.25,.5,1),(-1,.3,1),
                                  (0.,1.,10.,31.,1200.),(0.,2.,18.,151.,2500.),(-1.,-.4,.2,1.)):
        b=2*atanh(abs(u))
        def select(t):
            c=.5*log(1+2*t*u**2/(1-abs(u))**2)
            active=(c<=2*b)
            if u:
                assert active==(t<=4*(1+u*u)/(abs(u)*(1-abs(u))**2))
            return (u if active else 0),(c if active else b),min(c,2*b),int(not active)
        ux,rx,cx,m=select(d)
        uy,ry,cy,n=select(e)
        stop[m+n]+=1
        g=z*(d*e)**.5
        K=exp(-rx-ry)
        cross=K*(1+uy*x)*(1-ux*y)/((1-ux*x)*(1+uy*y))
        rhs=exp(2*atanh(u*x)-2*atanh(u*y)-cx-cy)
        assert cross+2e-14>=rhs
        for sign in (-1,1):
            ss=K*((1+sign*ux*y)*(1+sign*uy*x)+2*ux*uy*g)/((1+sign*ux*x)*(1+sign*uy*y))
            assert abs(ss)<1+2e-14
        slack=max(slack,cross-rhs)
    return dict(stopping_cases=stop,largest_cross_slack=slack)

def verify():
    return dict(fold=z2(),stopped=tilt())
