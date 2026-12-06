"""Exploratory quadrature check of FC; not an interval certificate."""
import json
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import roots_jacobi

def calculate(beta,t,n):
 q,w=leggauss(n); th=(q+1)*np.pi/2
 rw=w*np.pi/2*np.sin(th)**2; R=2*np.cos(th/2)
 u,uw=roots_jacobi(n,.5,.5)
 v=R[:,None]*u[None,:]; w0=rw[:,None]*uw[None,:]
 upper=2*t+12*np.sqrt(t); rs=(q+1)*upper/2; rws=w*upper/2
 rows=[]
 for r,ww in zip(rs,rws):
  ex=(beta-t)*(np.cos(th)[:,None]-1)+r*v
  shift=ex.max(); raw=w0*np.exp(ex-shift); norm=raw.sum(); p=raw/norm
  a=np.sum(p*v); dev=v-a
  b=np.sum(p*dev**2); d=np.sum(p*dev**3); e=np.sum(p*dev**4)-3*b*b
  trace=b+3*a/r; norm2=b*b+3*(a/r)**2
  cp=d+3*b/r-3*a/r**2
  lapj=e+6*d/r+3*b/r**2-3*a/r**3+b*b+a*d+3*a*b/r
  logmass=np.log(ww)+3*np.log(r)-r*r/(2*t)+shift+np.log(norm)
  rows.append([logmass,trace,norm2,trace+r*cp,lapj])
 x=np.array(rows); weights=np.exp(x[:,0]-x[:,0].max());weights/=weights.sum()
 av=weights @ x[:,1:]
 return dict(beta=beta,t=t,n=n,M=float(av[0]),tN=float(t*av[1]),defect=float(av[0]-t*av[1]),dilation=float(av[2]),interaction=float(-t*av[3]),identity_error=float(abs(av[0]-t*av[1]-av[2]+t*av[3])))

if __name__=='__main__':
 results=[calculate(b,t,n) for b,t in [(.5,.2),(2,.5),(2,2),(4,1),(4,2),(4,3),(16,8),(64,32)] for n in [100,160]]
 print(json.dumps(results,indent=2))
