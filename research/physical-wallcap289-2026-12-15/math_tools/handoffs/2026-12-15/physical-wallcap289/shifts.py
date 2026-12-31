"""Deterministic checks of the angular map in WD1–5. No Wilson probability input."""
from math import atan2, pi, hypot, log
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
rng = np.random.default_rng(289818)

def prod(a, b):
    return np.concatenate(((a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(axis=-1))[...,None],
                      a[...,0:1]*b[...,1:]+a[...,1:]*b[...,0:1]+np.cross(a[...,1:],b[...,1:])),axis=-1)

def inv(x):
    return x*np.array([1.,-1.,-1.,-1.])

def exp(v):
    t = np.linalg.norm(v,axis=-1,keepdims=True)
    return np.concatenate((np.cos(t),np.sinc(t/pi)*v),axis=-1)

def star(w):
    a,b,c=w
    return np.array([[0,-c,b],[c,0,-a],[-b,a,0]])

def rot(q):
    c=q[...,0]
    a,b,d=np.moveaxis(q[...,1:],-1,0)
    return np.stack((1-2*b*b-2*d*d,2*(a*b-c*d),2*(a*d+c*b),
                     2*(a*b+c*d),1-2*a*a-2*d*d,2*(b*d-c*a),
                     2*(a*d-c*b),2*(b*d+c*a),1-2*(a*a+b*b)),axis=-1).reshape((*c.shape,3,3))

def model(D):
    # Horizontal j=0 includes both sides of a retrace. All non-wall arcs are unfrozen.
    edges=[]; data=[]; reads=[]
    for j in range(D//2+1):
        for t in range(-D//2,D//2+1):
            r=max(1.,hypot(j,t-.5))
            if r>=D/2:continue
            s=2**int(log(r,2))
            for typ in [1,0]:
                if typ==1 and j==0:continue
                row=len(edges)
                edges.append((j,t,typ))
                eta=min(1.,3.-6*r/D)*(atan2(t-.5+typ,j+(1-typ))-atan2(t-.5,j))/pi
                for u,h in ((s,2-r/s),(2*s,r/s-1)):
                    if not h:continue
                    for a in range(u,2*u):
                        for b in range(4*u,5*u):
                            rise=1 if t>=-a else -1
                            path=[((q,-a,0),1,False) for q in range(b)]
                            path += [((b,q,1),rise,False) for q in range(min(t,-a),max(t,-a))]
                            path += [((q,t,0),-1,True) for q in reversed(range(j,b))]
                            data.append((row,eta,h/(u*u),a))
                            reads.append(path)
    keys=edges+sorted({e for p in reads for e,_,_ in p}.difference(edges))
    ix={x:i for i,x in enumerate(keys)}
    steps=max(map(len,reads)); m=len(reads)
    ref=np.full((m,steps),len(keys),int)
    sign=np.ones((m,steps))
    last=np.zeros((m,steps),bool)
    for r,path in enumerate(reads):
        for i,(e,o,l) in enumerate(path):
            ref[r,i]=ix[e];sign[r,i]=o;last[r,i]=l
    indices,eta,w,t=np.array(data).T
    n=len(edges)
    E=np.empty(n)
    indices=indices.astype(int);E[indices]=eta
    X=rng.normal(size=(1+int(max(t)),3))
    X*=.088/np.linalg.norm(X,axis=1).max()
    X[1:4]*=.08
    X=X[t.astype(int)]
    U=rng.normal(size=(len(keys)+1,4))
    U/=np.linalg.norm(U,axis=1)[:,None];U[-1]=[1.,0.,0.,0.]
    def angles(q):
        u=q[...,ref,:].copy()
        u[...,1:]*=sign[...,None]
        v=u[...,0,:]
        for k in range(1,steps):
            v=prod(v,u[...,k,:])
        vx=np.einsum('...rij,rj->...ri',rot(inv(v)),X)
        a=np.zeros((*q.shape[:-2],n,3))
        np.add.at(a,(...,indices,slice(None)),vx*w[:,None])
        return a
    def outputs(q,z,psi):
        v=angles(q)
        r=np.linalg.norm(v,axis=-1,keepdims=True)
        if psi: v=v*np.arcsin(r)/r
        return prod(exp(z*E[:,None]*v),q[...,:n,:])
    def matrix(psi):
        # Independent route derivative using right factors of each prefix.
        row=np.zeros((2,n,3,n,3))
        u=U[ref,:].copy();u[...,1:]*=sign[...,None]
        products=rot(u)
        v=X.copy()
        Z=np.broadcast_to(np.eye(3),(m,3,3))
        for j in range(steps):
            Z=Z@products[:,j]
        v=np.einsum('rij,rj->ri',Z.transpose(0,2,1),v)
        for k in range(m):
            Z=np.eye(3)
            for j in reversed(range(steps)):
                y=ref[k,j]
                right=products[k,j]@Z
                if y<n:
                    op = right if sign[k,j]==1 else Z
                    row[int(last[k,j]),indices[k],:,y,:]+=2*w[k]*sign[k,j]*star(v[k])@op.T
                Z=right
        z=angles(U)
        if psi:
            for i in range(n):
                d=z[i];r=np.linalg.norm(d)
                psi_r=np.arcsin(r)/r
                dpsi=np.eye(3)*psi_r+(1/np.sqrt(1-r*r)-psi_r)*np.outer(d,d)/(r*r)
                row[:,i]=np.einsum('ab,zbcd->zacd',dpsi,row[:,i])
                z[i]*=psi_r
        return row*E[None,:,None,None,None],z*E[:,None]
    n3=3*n
    eps=1.e-5
    changes=eps*np.eye(n3).reshape((n3,n,3))
    err=diag=ld=maxcycle=0.
    for psi in [True,False]:
        Dv,V=matrix(psi)
        diag=max(diag,max(abs(np.trace(Dv.sum(axis=0)[i,:,i,:])) for i in range(n)))
        for x in [-.85,.55]:
            M=np.zeros((n3,n3));tail=np.zeros_like(M)
            for i,d in enumerate(V):
                B=-2*star(x*d)
                angle=2*np.linalg.norm(x*d)
                jac=np.eye(3)+B*(1-np.cos(angle))/angle**2+B@B*(angle-np.sin(angle))/angle**3
                M[3*i:3*i+3]=x*jac@Dv.sum(axis=0)[i].reshape((3,n3))
                tail[3*i:3*i+3]=x*jac@Dv[1,i].reshape((3,n3))
                assert not (abs(tail[3*i:3*i+3,:3*i])>1e-13).any()
            base=outputs(U,x,psi)
            central=[]
            # Along each incoming left velocity remove the output conjugation.
            for j in range(0,n3,8):
                vel=changes[j:j+8]
                q=np.broadcast_to(U,(len(vel),len(U),4)).copy()
                q[:,:n]=prod(exp(vel),U[:n])
                a=outputs(q,x,psi)
                q[:,:n]=prod(exp(-vel),U[:n])
                b=outputs(q,x,psi)
                diff=prod((a-b)/(2*eps),inv(base))[...,1:]
                central.extend(np.einsum('eij,bej->bei',rot(exp(-x*V)),diff).reshape((len(vel),n3)))
            central=np.asarray(central).T
            signJ,logJ=np.linalg.slogdet(central)
            assert signJ==1
            err=max(err,np.max(abs(central-M-np.eye(n3))),abs(logJ-np.linalg.slogdet(M+np.eye(n3))[1]))
            ld=max(ld,abs(logJ/x**2))
            maxcycle=max(maxcycle,abs(np.trace(M@M)-np.trace(tail@tail)))
    assert diag<2e-14 and err<3e-8 and ld>1e-9
    return n,m,err,diag,ld,maxcycle

if __name__=="__main__":
    for d in [4,6,8]:
        print("WD",d,model(d))
