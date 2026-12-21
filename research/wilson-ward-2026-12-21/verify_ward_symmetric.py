"""HS checks. Fourier symbol and angular factors only, not the Wilson posterior."""
import numpy as np

def check_symbol():
    rng=np.random.default_rng(543988)
    worst=0.
    eye=np.eye(4)
    for _ in range(256):
        h=rng.normal(size=(4,3))
        v=2*np.cross(np.eye(3)[None,:,:],h[:,None,:]).transpose((0,2,1))
        k=rng.uniform(-np.pi,np.pi,4)
        def symbol(k):
            p=2*np.sin(k/2)
            q=np.cos(k/2)[:,None,None]*v
            s=np.einsum('i,iab->ab',p,q)
            d=p@p
            t=q[:,None]*p[None,:,None,None]
            z=np.outer(p,p)[:,:,None,None]/d
            b=-1j*(t+t.swapaxes(0,1)-z*s-(eye[:,:,None,None]-z)*s/3)/d
            return p,q,b
        p,q,b=symbol(k)
        residual=np.einsum('ijab,j->iab',b,1j*p)-q
        tr=b-symbol(-k)[2].transpose((1,0,3,2))
        phase=np.exp(.5j*(k[None,:]-k[:,None]))
        j=rng.integers(4)
        z=k+2*np.pi*eye[j]
        phase2=np.exp(.5j*(z[None,:]-z[:,None]))
        periodic=phase[:,:,None,None]*b-phase2[:,:,None,None]*symbol(z)[2]
        worst=max(worst,*[np.max(np.abs(t)) for t in (tr,periodic,residual)])
        assert np.isclose(np.sum(v*v),8*np.sum(h*h))
    assert worst<1e-11
    return worst

def test_angular():
    # Axis pairs form an exact design for the degree-two angular averages
    # after summing over i,j.  Also test the unsummed formula at random n.
    rng=np.random.default_rng(26395)
    worst=0.
    eye=np.eye(4)
    for _ in range(128):
        h=rng.normal(size=(4,3))
        v=rng.normal(size=4)
        v/=np.linalg.norm(v)
        for b in (0,1/3,1):
            norms=[]
            for n in [*eye,*(-eye),v]:
                p=n@h
                t=n[:,None,None]*h[None,:,:]
                u=(1-b)/2*(t+t.transpose((1,0,2)))+b*(2*np.outer(n,n)-eye)[:,:,None]*p
                norm=(u*u).sum()
                check=(1+3*b*b)*(p@p)+(1-b)**2/2*((h*h).sum()-p@p)
                worst=max(worst,abs(norm-check))
                norms.append(norm)
            cf=(1+3*b*b)/4+3*(1-b)**2/8
            worst=max(worst,abs(np.mean(norms[:8])/(h*h).sum()-cf))
            if b==1/3:
                assert abs(cf-.5)<1e-14
    assert worst<1e-11
    return worst

def check_far_field():
    # Trapezoidal quadrature on the 4-torus for h_1=1,
    # B_11 observed at a displacement along the first axis.
    n=160
    k=2*np.pi*np.fft.fftfreq(n)
    sq=4*np.sin(k/2)**2
    # The remaining symbols are even in the three transverse frequencies.
    sq_half=sq[:n//2+1]
    w=np.full(n//2+1,2.)
    w[0]=w[-1]=1.
    rest=sq_half[:,None,None]+sq_half[None,:,None]+sq_half[None,None,:]
    weight=w[:,None,None]*w[None,:,None]*w[None,None,:]/n**3
    vals=[]
    for a,s in zip(k,sq):
        d=s+rest
        if s==0:
            vals.append(0.)
        else:
            vals.append(np.sin(a)*np.sum(weight*(5/3-2*s/(3*d))/d))
    x=np.fft.ifft(vals).imag
    r=np.array([8,12,16,20,24])
    ratios=np.pi**2*r**3*x[r]
    # On this ray T_11=1. Quadrature check, not an error bound on HS9.
    assert np.max(abs(ratios-1))<.15
    assert np.max(abs(ratios[-3:]-1))<.04
    return ratios

if __name__=='__main__':
    print('HS5: 128 angular/color tests, max error',test_angular())
    print('HS8: 256 matrix symbol tests, max error',check_symbol())
    print('HS9: n=160 direction ratios r=8,12,16,20,24',check_far_field())
