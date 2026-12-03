"""Massive scalar stress curl. Independent equal-slice Gaussian projections and Wick derivatives."""
from math import erf, exp, pi, sqrt
import numpy as np
from scipy.special import kve
from scipy.linalg import solve_toeplitz
from scipy.integrate import quad
from scipy.optimize import brentq
import json


def fraction(rho):
    x=rho/sqrt(2)
    return erf(x)*(erf(x)-2*x*exp(-x*x)/sqrt(pi))


def cuts(j,aspect=8,maxmode=20):
    # m=h=1, continuous time, cubic spatial lattice, central differences.
    # All transverse positions observed. Subtract the common mass in each leg.
    n=aspect*j
    t=j*j
    p=2*pi*np.arange(n)/n
    lap=4*np.sin(p/2)**2
    s=np.sin(p)
    m=min(n//2,maxmode)
    widths=[1,j//2,j]
    out=np.zeros((4,len(widths)+1))
    err=0.
    for a in range(m+1):
        for b in range(a+1):
            mult=(1 if a in (0,n//2) else 2)*(1 if b in (0,n//2) else 2)*(1 if a==b else 2)
            ell=lap[a]+lap[b]+lap
            en=np.sqrt(1+ell)
            w=1/(2*en)
            damp=np.exp(-t/2*(ell/(en+1)))
            phi=np.stack([np.ones(n),s],axis=1)
            norm=(w[:,None]*(phi*damp[:,None])**2).mean(0)
            v=np.fft.ifft(w[:,None]*damp[:,None]*phi,axis=0)
            toe=np.fft.ifft(w).real
            # Project the even and odd longitudinal functions independently.
            vals=[norm]
            for l in widths:
                ind=np.arange(-l,l+1)
                h=v[ind]
                assert np.max(abs(h[:,0].imag))+np.max(abs(h[:,1].real))<1e-12
                h=np.stack([h[:,0].real,h[:,1].imag],axis=1)
                e=solve_toeplitz(toe[:2*l+1],h)
                r=(h*e).sum(0)
                if a==1 and b==0:
                    d0=toe[abs(ind[:,None]-ind[None,:])]
                    err=max(err,np.max(abs(d0@e-h)))
                    assert np.max(abs(d0@e-h))<1e-12
                assert np.min(r)>-1e-20 and np.all(r<=norm*(1+1e-10)+1e-35)
                vals.append(r)
            z0,z1=np.array(vals).T
            c=(s[a]**2+s[b]**2)/2
            out+=mult*np.array([c*z1,c*z0,s[a]**2*s[b]**2*z0,z1])/(n*n)
    if m==n//2:tail=0.
    else:
        d=lap[m+1]
        tail=exp(-t*d/(sqrt(1+d)+1))/2
    # Each product in the Wick norm has two separate one-body terms.
    def norm(a):return a[0]*a[1]+a[2]*a[3]
    w=norm(out)
    shares=w[1:]/w[0]
    assert np.all(np.diff(shares)>0) and np.max(shares)<1
    tail_error=(norm(out+tail)-w+2*tail*out.max()+2*tail**2).max()/w[0]*2
    assert tail_error<1e-10
    return dict(j=j,n=n,half_width=widths,alpha=shares.round(12).tolist(),
                fixed_times_j4=round(j**4*shares[0],8),mode_error_below_1em10=True,
                toeplitz_residual_below_1em12=bool(err<1e-12))


def wick(t,z,m):
    r=np.hypot(t,z)
    # Common constants (4 pi^2)^(-2) suppressed. Use scaled K to avoid underflow.
    a,b,c=[(-1)**k*(m/r)**(k+1)*kve(k+1,m*r) for k in [1,2,3]]
    return (-2*a*b-z*z*(a*c+b*b)),r


def wick_rows():
    checks=0
    for mass in [.35,1.,1.7]:
        for t in [1.,3.,9.]:
            for z in [.4,1.,2.]:
                v,r=wick(t,z,mass)
                # Differentiate the radial two-point function without z by a symmetric stencil.
                def g(u):return wick(u,0,mass)[0]*exp(-2*mass*(u-r))
                step=1e-4
                der=(g(r-2*step)-8*g(r-step)+8*g(r+step)-g(r+2*step))/(12*step)
                assert abs(v-(g(r)+z*z*der/(2*r)))<1e-9*g(r)
                checks+=1
    rows=[]
    for j in [4,8,16,32,64,128,256]:
        t=j*j
        def ratio(z):
            w,r=wick(t,z,1)
            return w/wick(t,0,1)[0]*exp(-2*z*z/(r+t))
        rows.append([j,round(t*(1-ratio(1)),9),round(ratio(j),9),round(ratio(2*j),9)])
    assert abs(rows[-1][1]-2)<.001
    assert abs(rows[-1][2])<.001 and abs(rows[-1][3]+3*exp(-4))<.001
    return dict(derivative_checks=checks,columns=['j','j2_loss_R1','ratio_Rj','ratio_R2j'],values=rows)


def main():
    rows=[cuts(j) for j in [4,8,16,32,64]]
    wide=cuts(32,aspect=12,maxmode=30)
    for i in [1,2]:
        assert abs(rows[-1]['alpha'][i]-fraction(i))<.025
    assert abs(rows[-1]['fixed_times_j4']/rows[-2]['fixed_times_j4']-1)<.02
    assert max(abs(u-v) for u,v in zip(wide['alpha'],rows[-2]['alpha']))<1e-8
    for rho in [.05,.2,1.,2.,4.]:
        a=quad(lambda x:exp(-2*x*x),-rho/2,rho/2)[0]
        b=quad(lambda x:x*x*exp(-2*x*x),-rho/2,rho/2)[0]
        assert abs(fraction(rho)-a*b*8/pi)<1e-12
    return dict(wick=wick_rows(),lattice=rows,wider_box=wide,
                continuum_alpha=[round(fraction(x),12) for x in [1,2,3]],
                threshold_60pct=round(brentq(lambda x:fraction(x)-.6,1,3),10),
                small_width_slope=round(2/(3*pi),12))


if __name__=='__main__':print(json.dumps(main(),indent=2))
