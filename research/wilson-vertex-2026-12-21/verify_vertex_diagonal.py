"""VD. Real finite moments and discrete Dirichlet checks, not posterior sampling."""
import numpy as np


def color(v):
    return 2*np.cross(np.eye(3),v).T


def source_symbol(k,c,v):
    p=2*np.sin(k/2)
    m=np.cos(k/2)
    q=m[:,None,None]*np.array([color(u) for u in v])
    s=np.einsum('i,iab->ab',p,q)
    u=q[:,None]*p[None,:,None,None]
    b=-2j*(u+u.swapaxes(0,1)-np.eye(4)[:,:,None,None]*s)
    phase=np.exp(.5j*(k[None,:]-k[:,None]))
    return np.einsum('i,j,ij,ijab->ab',c,c,phase,b)


def source_tests():
    rng=np.random.default_rng(16256)
    worst=0.
    # The degree in each coordinate is at most 1. Recover the entire stencil.
    freq=np.arange(3)*2*np.pi/3
    d=3*np.fft.fftfreq(3)
    points=np.array(np.meshgrid(d,d,d,d,indexing='ij')).reshape((4,-1)).T
    k=points*freq[1]
    for t in range(48):
        c=np.eye(4)[t] if t<4 else rng.normal(size=4)
        c=c/np.linalg.norm(c)
        v,u=rng.normal(size=(2,4,3))
        v/=np.linalg.norm(v)
        u/=np.linalg.norm(u)
        vs=np.array([source_symbol(y,c,v) for y in k])
        stencil=np.fft.ifftn(vs.reshape((3,3,3,3,3,3)),axes=(0,1,2,3)).reshape((81,3,3))
        phase=rng.normal(size=4)
        back=np.einsum('n,nab->ab',np.exp(-1j*(points@phase)),stencil)
        w=(2*np.outer(c,c)-np.eye(4))
        moment=np.einsum('ni,nab->iab',points,stencil)
        expected=2*np.array([color(x) for x in w@v])
        F=np.array([color(x) for x in points@w@u])/(64*np.pi**2)
        worst=max(worst,np.max(abs(stencil.imag)),np.max(abs(moment-expected)),
                  np.max(abs(back-source_symbol(phase,c,v))),
                  abs(np.sum(stencil*F)-np.sum(u*v)/(4*np.pi**2)))
    assert worst<1e-13
    print('VD1-4: 48 directions; stencil, moment, pairing max error',worst)


def cutoff(R):
    # One unit color and coordinate. Hyperoctahedral symmetry and the color
    # inner product then give the scalar diagonal coefficient for every c,v.
    n=int(.75*R)+6
    ix=np.arange(n)
    q=ix*ix
    r2=q[:,None,None,None]+q[None,:,None,None]+q[None,None,:,None]+q[None,None,None,:]
    r=np.sqrt(np.arange(r2.max()+1))
    def smooth(t):
        u=np.clip(t,0.,1.)
        return u**4*(35+u*(-84+u*(70-20*u)))
    ell=(np.log(R)-smooth((r-2)/2)*np.log(np.maximum(1,r)))*(1-smooth((r/R-.5)*4))
    f=ell[r2]*ix[:,None,None,None]/(64*np.pi**2)

    def lap(x):
        y=8*x
        for i in range(4):
            a,b=y.swapaxes(0,i),x.swapaxes(0,i)
            a[1:]-=b[:-1]
            a[:-1]-=b[1:]
            a[0]-=b[1]*(-1 if i==0 else 1)
        return y
    w=np.where(ix==0,1.,2.)
    def total(x):
        for _ in range(4):
            x=np.tensordot(w,x,axes=1)
        return float(x)
    g=2*lap(f)
    density=8*g*lap(g)
    E=total(density)
    if R==64:
        expected=np.log(2)/(4*np.pi**2)
        for inner in (8,14):
            ann=total(density*((r2>=inner*inner)&(r2<4*inner*inner)))
            print('VD6: inner shell',inner,2*inner,'ratio to leading logarithm',ann/expected)
            assert abs(ann/expected-1)<.07
    # Check summation by parts against the exact homogeneous plane wave
    # cos for even coordinates and sin for the odd coordinate.
    test=np.sin(.34*ix)[:,None,None,None]*np.cos(.29*ix)[None,:,None,None]
    eig=4*(np.sin(.34/2)**2+np.sin(.29/2)**2)
    assert abs(total(test*g)-2*eig*total(test*f))<1e-10
    return E


def anisotropic_tests():
    """Independent finite differences for VD10-11 and quadrature for VD13-15."""
    rng=np.random.default_rng(2901)
    worst=0.
    for j in range(48):
        c,z=rng.normal(size=(2,4))
        c/=np.linalg.norm(c)
        z/=np.linalg.norm(z)
        v=rng.normal(size=(4,3))
        v/=np.linalg.norm(v)
        w=(2*np.outer(c,c)-np.eye(4))@v
        lam=rng.uniform(0.,.99)
        t=rng.uniform(.1,.9)
        def kernels(t,z):
            a=np.linalg.inv(np.eye(4)-t*lam*np.outer(c,c))
            q=z@a@z
            y=z@a@w
            return np.outer([np.log(64/np.sqrt(q))/32,1/(8*q),1/(2*q*q)],y)*np.sqrt(np.linalg.det(a))/np.pi**2
        k=kernels(t,z)
        def second(d,h=.001):
            return (-kernels(t,z+2*h*d)+16*kernels(t,z+h*d)-30*k
                    +16*kernels(t,z-h*d)-kernels(t,z-2*h*d))/(12*h*h)
        dc=second(c)
        Dt=t*lam*dc-sum(second(d) for d in np.eye(4))
        dt=(kernels(t+1e-5,z)-kernels(t-1e-5,z))/2e-5
        worst=max(worst,np.max(abs(Dt[:2]-k[1:])),np.max(abs(dt[1:]+lam*np.array([[2],[1]])*dc[:2])))
    assert worst<2e-7
    print('VD10-11: 48 directional and time derivative checks, max error',worst)
    u,weights=np.polynomial.legendre.leggauss(96)
    # Substitute t=1-u^2. At delta=0 the integrands reduce to polynomials.
    u=(u+1)/2
    worst=0.
    for delta in [0.,.001,.05,.3,1.]:
        p=np.sqrt(delta)
        det=delta+(1-delta)*u*u
        val=(weights*u**3)@np.stack([det**(-.5),det**(-1.5)],axis=1)
        expected=2/(1+p)**2*np.array([(1+2*p)/3,1])
        worst=max(worst,np.max(abs(val-expected)))
    assert worst<1e-12
    print('VD13-15: parallel and transverse integrals, max error',worst)


if __name__=="__main__":
    source_tests()
    anisotropic_tests()
    radii=[32,48,64]
    energies=np.array([cutoff(r) for r in radii])
    print('VD6: R, energy, residual after subtracting the logarithm')
    for r,e in zip(radii,energies):
        print(r,e,e-np.log(r)/(4*np.pi**2))
    print('The full energy contains a large cutoff contribution. Only the interior annuli test the asymptotic coefficient here.')
