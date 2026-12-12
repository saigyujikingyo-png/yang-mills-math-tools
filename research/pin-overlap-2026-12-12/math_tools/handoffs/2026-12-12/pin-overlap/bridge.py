"""Independent S3 seam quadrature for the signed joint-score and drift isometry.

One electric bond has two Haar ends and density exp(beta x.y)/Z.
The score fields at the two ends are gradients of the same first coordinate.
No Monte Carlo or endpoint deletion. The quadrature is a diagnostic.
"""
import numpy as np
from scipy.special import ive, roots_legendre
from scipy.linalg import eigvalsh


def axial(s):
    # Nonnegative s.  Z*exp(-s), r=E[x1], u=E[x2^2], w=E[x1*x2^2].
    s=np.asarray(s,dtype=float)
    i1=ive(1,s)
    norm=2*i1/s
    r=ive(2,s)/i1
    q=r/s
    w=ive(3,s)/(s*i1)
    p=1-3*q-r*r
    b=w-r*q
    return norm,r,q,w,p,b


def integrals(beta,order):
    nodes,weights=roots_legendre(order)
    t=(1+nodes[:,None])/2
    sigma=np.sqrt(t*(1-t)/beta)
    bottom=np.maximum(-11.,-1/sigma)
    y=bottom+(11-bottom)*(1+nodes[None,:])/2
    rad=1+sigma*y
    vol=weights[:,None]*weights[None,:]*(11-bottom)/4
    a=beta*rad/(1-t)
    ax,r,q,c,p,b=axial(a)
    ay,R,Q,C,_,_=axial(beta*rad/t)
    norm=rad**3*np.exp(-y*y/2)*ax*ay/(2*sigma**3*axial(beta)[0])
    # T(Y) = E[(X-E X) X^T (X.Y) | Z]. In coordinates along Z,
    # T00 = -3b Y0, T0k=b Yk, Tk0=c Yk, Tkl=c Y0 delta_kl.
    # Compare the raw score covariance and the tilt derivative.
    h=-3*b
    e0=np.max(abs(1-(1-3*q)-a*h-3*p))
    e1=np.max(abs(1-q-a*c-3*q))
    assert e0<2e-10 and e1<2e-10
    # Conditional means over Y. Columns are s, O_in, -I_out.
    ro=3*p+beta*h*R
    to=3*q+beta*c*R
    ri=beta*p*(3*Q)
    ti=beta*q*(1-Q)
    rr=np.stack((np.sqrt(beta)*p,ro,ri))
    tt=np.stack((np.sqrt(beta)*q,to,ti))
    dm=vol*norm/(4*(1-t)**2)
    obs=np.einsum('iab,jab,ab->ij',rr,rr,dm)+3*np.einsum('iab,jab,ab->ij',tt,tt,dm)
    raw=obs.copy()
    # All Y cross moments are at the same sampled Y.
    u=1-3*Q
    oo=9*(p*p+3*q*q)+6*beta*(p*h+3*q*c)*R
    oo+=beta**2*((h*h+3*c*c)*u+(b*b+c*c)*(1-u))
    ii=beta**2*(p*p*(1-u)+q*q*(2+u))
    oi=beta*p*(3*p*(1-u)+3*beta*(h-b)*C)
    oi+=beta*q*(3*q*(2+u)+beta*c*(3*R-6*C))
    raw[1,1]=np.sum(oo*dm)
    raw[1,2]=raw[2,1]=np.sum(oi*dm)
    raw[2,2]=np.sum(ii*dm)
    return raw,obs,abs(float(np.sum(vol*norm))-1.)


def haar_gram(beta):
    _,r,q,_,_,_=axial(beta)
    d=(1-r*r)/4
    a=3/(4*np.sqrt(beta))
    e=(3-3*q)/4
    return np.array([[d,a,r*a],[a,(3/beta+r)*.75,e],[r*a,e,.75*r]])


def capture(gram):
    y=gram[1:,0]
    return float(y@np.linalg.solve(gram[1:,1:],y)/gram[0,0])


def verify():
    records=[]
    for beta in (1.,2.299188,2.510363,6.,20.):
        reference=haar_gram(beta)
        lo,low,err=integrals(beta,100)
        hi,high,err2=integrals(beta,160)
        error=max(err,err2,np.max(abs(lo-reference)),np.max(abs(hi-reference)),
                  np.max(abs(low-high)))
        assert error<2e-8,(beta,error,lo,hi,reference)
        drop=eigvalsh((hi-high)[1:,1:],hi[1:,1:])
        before,after=capture(hi),capture(high)
        assert 0<drop[0]<drop[1]<1 and 0<before<after<1+2e-11
        assert abs(hi[1,2])>.5
        records.append({'beta':beta,'direct_and_conditioned':[round(x,7) for x in (before,after)],
                        'cost_drop_range':[round(float(x),7) for x in drop],
                        'full_signed_cost_cross':round(float(hi[1,2]),7)})
    return records


if __name__=='__main__':
    for item in verify():print(item)
