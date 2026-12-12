"""Gaussian seams with two unequal real priors and a genuinely adaptive reveal."""
import numpy as np
from scipy.special import logsumexp, log_ndtr, expit, ndtr
from scipy.integrate import quad_vec


def arms(beta):
    x=np.array([-1.,-.3,.7,1.])
    f=np.sin(4*x)+.3*x
    g=np.cos(2*x)-.17*x
    L=np.array([11.,2.,6.,1.])
    R=np.array([2.,4.,7.,9.])
    joint=L[:,None]*R[None,:]*np.exp(beta*x[:,None]*x[None,:])
    joint/=joint.sum()
    target=(joint*(f[:,None]-g[None,:])**2).sum()
    def at(z):
        a=L*np.exp(beta*(z*x-x*x/2))
        b=R*np.exp(beta*(z*x-x*x/2))
        a/=a.sum()
        b/=b.sum()
        am,bm=a@f,b@g
        ma,mb=a@x,b@x
        v=.73*np.sin(1.3*z)+.05*z*z
        dv=.73*1.3*np.cos(1.3*z)+.1*z
        score=beta*(ma+mb-z)
        ms=a@((x-ma)**2)+b@((x-mb)**2)
        va=a@((f-am)**2)
        vb=b@((g-bm)**2)
        gf=a@((x-ma)*(f-am))
        gg=b@((x-mb)*(g-bm))
        gm=gf+gg
        den=(joint*np.exp(-beta*(z-x[:,None]-x[None,:])**2/2)).sum()*np.sqrt(beta/(2*np.pi))
        d=x[:,None]-x[None,:]-ma+mb
        ab=a[:,None]*b[None,:]
        product=(ab*d*(f[:,None]*g[None,:]-am*bm)).sum()
        assert abs(product-(bm*gf-am*gg))<1e-13
        return den*np.array([1.,(am-bm)**2,va+vb,gm**2/ms,
                  v**2*ms,v**2/beta+dv**2/beta**2-(dv+score*v)**2/beta**2,
                  v*gm,(ab*v*d*(f[:,None]-g[None,:])).sum()])
    a,err=quad_vec(at,-2-13/np.sqrt(beta),2+13/np.sqrt(beta),
                   epsabs=3e-13,epsrel=3e-13)
    assert err<1e-9 and abs(a[0]-1)<1e-12 and abs(a[1]+a[2]-target)<1e-11
    assert a[2]>a[3] and abs(a[5]-a[4])+abs(a[6]-a[7])<1e-11
    assert a[6]**2<=a[4]*a[3]+1e-12
    return [round(float(v),11) for v in (target,a[1],a[2],a[3],a[4],a[6])]


def adaptive():
    # Conditional integration over the sign of the first Gaussian and the
    # remaining two full Gaussians. z1 and theta2 are dependent.
    rng=np.random.default_rng(5960)
    A=np.diag([.36,.08])
    u=np.array([.12,-.41])
    beta=2.
    def sqrt(a):
        d,v=np.linalg.eigh(a)
        assert d.min()>0
        return (v*np.sqrt(d))@v.T
    count=0
    for _ in range(40):
        x,y=rng.normal(size=(2,2))
        total=x+y
        for direction in (-1,1):
            vals=0.
            cf=0j
            t=rng.normal(size=2)
            for sign in (-1,1):
                B=np.array([[.52,.23*sign],[.23*sign,.65]])
                C=beta*np.eye(2)-A-B
                assert np.linalg.norm(A@B-B@A)>.05
                assert np.max(abs(A+B+C-beta*np.eye(2)))<1e-14
                # Under the same-side exponential weighting, all subsequent
                # increments integrate to one at either value of sign.
                z=sqrt(A)@total-direction*u
                vals+=ndtr(sign*z[0])
                for q in (B,C):
                    th=sign*rng.normal(size=2)+q@u
                    mean=sqrt(q)@total
                    assert abs(np.log(np.exp(direction*mean@th-th@th/2))+
                               (-direction*mean@th+th@th/2))<1.e-11
                # Characteristic function of sum sqrt(Q_i) z_i after the
                # decision. The half-Gaussian uses the shifted complex argument.
                phase=np.exp(1j*t@(A+B+C)@total-.5*t@(A+B+C)@t)
                cf+=phase*ndtr(sign*((sqrt(A)@total)[0]+1j*(sqrt(A)@t)[0]))
            assert abs(vals-1)<2e-14
            assert abs(cf-np.exp(1j*beta*t@total-.5*beta*t@t))<1e-12
            count+=1
    return count


def parity(n):
    # No exponential-sized list. m=floor(exp(n/2)/n). Use m>=exp(n/2)/(2n).
    b=1+8*np.log(n)/n
    logmp=n/2-np.log(2*n)+log_ndtr(-np.sqrt(n/b))
    bound=1-1/b+np.exp(-2*np.exp(logmp))/b
    grad=np.exp(n/2+log_ndtr((1-n)/np.sqrt(n)))
    corr=1-2*grad/n
    assert corr>0
    return [n,round(float(corr),9),round(float(grad),9),round(float(bound),9),
            round(float(corr*corr/bound),8)]


def verify():
    example=[parity(x) for x in (500,2000,10000,50000)]
    assert example[-1][-1]>500
    return dict(columns=['loss','means','residual','projected','signed_cost','coupling'],
                equalities=[arms(b) for b in (.41,2.299188,2.510363,9.)],
                adaptive=adaptive(),parity=example)
