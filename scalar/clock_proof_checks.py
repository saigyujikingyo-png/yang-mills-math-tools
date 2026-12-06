"""Root-flow identities and independent radial integration; finite diagnostics."""
import numpy as np
import sympy as s
from scipy.special import ive
from numpy.polynomial.legendre import leggauss
x,l=s.symbols('x l', positive=True)
u=1/(x+l)
h=8*u+4*x*s.diff(u,x)
assert s.simplify(2*h+2*x*s.diff(h,x)-16*l*l/(x+l)**3)==0
y=s.symbols('y0:3',positive=True)
pol=s.prod(x+a for a in y)
L=2*x*s.diff(pol,x,2)+4*s.diff(pol,x)
vel=[4+4*a*sum(1/(a-b) for b in y if b!=a) for a in y]
for a,v in zip(y,vel):
    assert s.factor((L-v*s.diff(pol,x)).subs(x,-a))==0
assert s.simplify(sum((vel[i]-vel[j])/(y[i]-y[j]) for i in range(3) for j in range(i+1,3))-4*sum(a*(sum(1/(a-b) for b in y if b!=a))**2 for a in y))==0
print('Exact root and trace identities verified.')

def check(beta,t,n=160):
    q,w=leggauss(n); th=(q+1)*np.pi/2
    R=2*np.cos(th/2); rw=w*np.pi/2*np.sin(th)**2
    upper=2*t+12*np.sqrt(t); r=(q+1)*upper/2; zw=w*upper/2
    lam=r[:,None]*R[None,:]; A=ive(2,lam)/ive(1,lam)
    weights=rw[None,:]*np.exp((beta-t)*(np.cos(th)[None,:]-1)+lam-2*r[:,None])*2*ive(1,lam)/lam
    norm=weights.sum(1); p=weights/norm[:,None]
    m=np.sum(p*R*A,1); cperp=m/r
    e2=np.sum(p*R**2*(1-3*A/lam),1); cparallel=e2-m*m
    eR2=np.sum(p*R**2,1); h=eR2-m*m
    dh=np.sum(p*R**3*A,1)-eR2*m-2*m*cparallel
    mark=zw*r**3*np.exp(-(r-2*t)**2/(2*t))*norm; mark/=mark.sum()
    left=np.dot(mark,h)-t*np.dot(mark,cparallel*cparallel+3*cperp*cperp)
    right=t*np.dot(mark,2*h/r**2+dh/r+cparallel*(cperp-cparallel))
    return t*np.dot(mark,cparallel*cparallel+3*cperp*cperp)/np.dot(mark,h),abs(left-right),float(np.min(2*h+r*dh)),float(np.min(cperp-cparallel))
if __name__=='__main__':
    for b in (.25,1,2.299188,2.510363,4,8,16,32,64):
        checks=[check(b,b*f) for f in np.unique(np.r_[np.geomspace(.002,1,28),np.linspace(.1,1,24)])]
        a=np.array(checks);print(f'beta={b:.6g} max ratio={a[:,0].max():.9f} identity err={a[:,1].max():.2g} min radial trace test={a[:,2].min():.2g} min anisotropy={a[:,3].min():.2g}')
        assert a[:,0].max()<1 and a[:,1].max()<1e-10 and a[:,2].min()>-1e-10 and a[:,3].min()>-1e-10
