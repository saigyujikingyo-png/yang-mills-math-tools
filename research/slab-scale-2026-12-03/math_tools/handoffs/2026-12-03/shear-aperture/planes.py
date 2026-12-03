"""Finite-dimensional Gaussian check of the optimal (all orders) slab predictor.
Continuous Euclidean time, spatial lattice regulator. No Wilson input.
"""
import numpy as np
import json

def predict(n,m,t,widths):
    # Half shifts in x,y avoid a massless zero mode and preserve reflection symmetry.
    k=2*np.pi*(np.arange(n)+.5)/n
    p=2*np.pi*np.arange(n)/n
    x,y=np.meshgrid(k[:n//2],k[:n//2],indexing='ij')
    x,y=x.ravel(),y.ravel()
    E=np.sqrt(m*m+4*(np.sin(x[:,None]/2)**2+np.sin(y[:,None]/2)**2+np.sin(p[None,:]/2)**2))
    D=1/(2*E)
    W=np.exp(-t*(E-m)/2)
    # Every leg factors into a transverse weight and a common even or odd z part.
    h=[W,W*(1j*np.sin(p))]
    cost=np.stack([np.mean(D*abs(u)**2,axis=1) for u in h],axis=1)
    b=np.stack([np.fft.ifft(D*u,axis=-1).real for u in h],axis=2)
    G=np.fft.ifft(D,axis=-1).real
    X,Y=np.sin(x)**2,np.sin(y)**2
    def norm(A):
        e,o=A.T
        return np.array([o.sum(),(X*Y*e).sum(),(Y*e).sum(),(X*o).sum()])
    total=norm(cost)
    den=total[0]*total[1]+total[2]*total[3]
    rows=[]
    for w in widths:
        loc=np.arange(-w,w+1)
        raw=G[:,loc[:,None]-loc[None,:]]
        a=b[:,loc,:]
        coeff=np.linalg.solve(raw,a)
        local=(coeff*a).sum(axis=1)
        j=norm(local)
        alpha=(j[0]*j[1]+j[2]*j[3])/den
        assert 0<alpha<1 and np.all(j<=total*(1+1e-9))
        assert np.max(abs(raw@coeff-a))<2e-13
        rows.append([w,float('%.8g'%alpha)])
    return rows

def dense_check():
    # All spatial sites, dense covariance, independent of the layer solver.
    n=6
    for m in (0.,1.):
        x,y,z=np.indices((n,n,n)).reshape(3,-1)
        p=2*np.pi/n*np.array([x+.5,y+.5,z])
        E=np.sqrt(m*m+4*(np.sin(p/2)**2).sum(axis=0))
        U=np.exp(1j*np.array([x,y,z]).T@p)/np.sqrt(n**3)
        for t in (2,7):
            T=U/np.sqrt(2*E)
            G=(T@T.conj().T).real
            r=1j*np.sin(p)
            f=np.array([r[2],r[0]*r[1],r[1],r[0]*r[2]])*np.exp(-t*(E-m)/2)/np.sqrt(2*E)
            a=(T@f.T).real
            basis=f@f.conj().T
            assert np.max(abs(basis-np.diag(basis.diagonal())))<1e-10
            M=np.zeros((4,4))
            M[0,1]=M[1,0]=1
            M[2,3]=M[3,2]=-1
            for w,v in predict(n,m,t,(1,2)):
                I=np.minimum(z,n-z)<=w
                C=a[I].T@np.linalg.solve(G[I][:,I],a[I])
                val=np.trace(M@C@M@C)/np.trace(M@basis@M@basis).real
                assert abs(val-v)<1e-8
    return 8

def run():
    out=dict(dense=dense_check(),cases=[])
    for m,t in [(1,16),(1,64),(1,144),(0,4),(0,8),(0,16)]:
        j=round(t**.5)
        out['cases'].append(dict(m=m,t=t,radius_and_alpha=predict(128,m,t,sorted(set((1,j,round(1.5*j)))))))
    return out
if __name__=='__main__':print(json.dumps(run(),indent=2))
