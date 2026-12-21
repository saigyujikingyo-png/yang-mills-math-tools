"""VS tests on the real SU(2) plaquette, the exact symbol, and its angular sums.

These checks do not sample the posterior or assume a finite-temperature closure.
"""
from itertools import combinations, product
import numpy as np


def quat(v):
    """Two by two representation: i*j=k, [u,v]=2 u cross v."""
    a,b,c=v
    return np.array([[1j*a,b+1j*c],[-b+1j*c,-1j*a]])


def group(v):
    r=np.linalg.norm(v)
    return np.cos(r)*np.eye(2)+np.sinc(r/np.pi)*quat(v)


def face_hessian(i,j,h,t):
    # Path +i,+j,-i,-j. Vectors are parallel transported on each S^3.
    # U(t,epsilon)=exp(t h/2) exp(epsilon u) exp(t h/2).
    axis=[i,j,i,j]
    signs=[1,1,-1,-1]
    half=[group(.5*t*s*h[a]) for a,s in zip(axis,signs)]
    edges=[v@v for v in half]
    first=[[s*v@quat(u)@v for u in np.eye(3)] for v,s in zip(half,signs)]

    def ring(row):
        return np.trace(row[0]@row[1]@row[2]@row[3]).real*.5

    ans=-np.eye(12)*ring(edges)
    for a,b in combinations(range(4),2):
        for u,v in product(range(3),repeat=2):
            row=edges.copy()
            row[a]=first[a][u]
            row[b]=first[b][v]
            ans[3*a+u,3*b+v]=ans[3*b+v,3*a+u]=ring(row)
    return ans


def faces(h,t):
    return {(i,j):face_hessian(i,j,h,t) for i,j in combinations(range(4),2)}


def as_symbol(data,k):
    # Use negative phases at each of the four edge midpoints. One positive
    # plaquette of every orientation per site. No use of the VS formulas here.
    result=np.zeros((12,12),complex)
    for (i,j),mat in data.items():
        phases=np.array([k[i]/2,k[i]+k[j]/2,k[i]/2+k[j],k[j]/2])
        vec=np.exp(-1j*phases[:,None])*np.eye(4)[[i,j,i,j]]
        vec=np.kron(vec,np.eye(3))
        result+=vec.T.conj()@mat@vec
    return result


def sym(h,k):
    p=2*np.sin(k/2)
    d=p@p
    qq=np.array([2*np.cross(np.eye(3),v).T for v in h])
    q=np.cos(k[:,None,None]/2)*qq
    s=np.einsum('i,ijk->jk',p,q)
    r=q[:,None]*p[None,:,None,None]
    u=r+r.swapaxes(0,1)
    w=np.eye(4)[:,:,None,None]*s

    def blocks(x):
        return x.transpose((0,2,1,3)).reshape(12,12)

    k0=np.kron(np.eye(4)*d-np.outer(p,p),np.eye(3))
    b=blocks(1j*(2*w-u))
    z=blocks(-1j*(u-w)/d)
    z_hs=blocks(-1j*(u-(2/3)*np.outer(p,p)[:,:,None,None]*s/d-w/3)/d)
    return k0,b,z,z_hs,q.reshape(12,3),np.kron(1j*p[:,None],np.eye(3)),d


def maxerr(x):
    return np.max(np.abs(x))


def tests():
    rng=np.random.default_rng(9234782)
    worst=np.zeros(8)
    n=0
    for _ in range(24):
        h=rng.normal(size=(4,3))
        h/=np.linalg.norm(h)
        eps=1e-5
        hf=faces(h,0.)
        plus,minus=faces(h,eps),faces(h,-eps)
        diff={idx:(plus[idx]-minus[idx])/(2*eps) for idx in plus}
        for k in [*rng.uniform(-np.pi,np.pi,(9,4)),[np.pi]*4,[0.,np.pi,0.,0.]]:
            k=np.array(k)
            k0,b,z,z_hs,q,grad,d=sym(h,k)
            proj=k0/d
            errs=[maxerr(k0+as_symbol(hf,k)),maxerr(b-as_symbol(diff,k)),
                  maxerr(k0@z+z@k0-b),maxerr(z@grad-q),
                  maxerr(z-z.T.conj()),maxerr(z_hs@grad-q),
                  maxerr(proj@(z-3*z_hs)@proj),
                  maxerr(z-z_hs-proj@(z-z_hs)@proj)]
            worst=np.maximum(worst,errs)
            n+=1
    assert np.all(worst<np.array([1e-11,2e-9]+[1e-11]*6)),worst
    print("momenta",n,"max errors K, vertex, Sylvester, Ward, adjoint, HS Ward, TT, difference",worst)


def angles():
    # 24-cell vertices. Their uniform moments through degree four agree
    # with the sphere, checked directly against pairings.
    omega=np.vstack((np.eye(4),-np.eye(4),np.array(list(product([-.5,.5],repeat=4)))))
    fourth=np.einsum("ai,aj,ak,al->ijkl",omega,omega,omega,omega)/len(omega)
    pair=np.einsum("ij,kl->ijkl",np.eye(4),np.eye(4))
    assert maxerr(fourth-(pair+pair.swapaxes(1,2)+pair.swapaxes(1,3))/24)<1e-15
    rng=np.random.default_rng(874531)
    worst=0.
    for _ in range(128):
        h=rng.normal(size=(4,3))
        h/=np.linalg.norm(h)
        v=omega@h
        t=np.einsum('ai,jb->aijb',omega,h)
        z=t+t.swapaxes(1,2)-np.einsum('ij,ab->aijb',np.eye(4),v)
        # color factor 8, sphere area 2*pi^2, radial coefficient (2*pi^2)^-2.
        rho=4*np.sum(z*z,axis=(1,2,3))/np.pi**2
        expected=(7+2*np.sum(h*h,axis=1))/(3*np.pi**2)
        worst=max(worst,abs(np.mean(rho)-10/np.pi**2),
                  maxerr(np.mean(rho[:,None]*omega**2,axis=0)-expected))
    assert worst<1e-13
    print("angular tensors 128, max error",worst)


if __name__=="__main__":
    tests()
    angles()
