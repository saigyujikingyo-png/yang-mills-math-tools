import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import roots_jacobi
q,w=leggauss(220)
th=(q+1)*np.pi/2
rw=w*np.pi/2*np.sin(th)**2
R=2*np.cos(th/2)
u,uw=roots_jacobi(220,.5,.5)
v=R[:,None]*u[None,:]
w0=rw[:,None]*uw[None,:]
def evala(al,r):
 ex=al*(np.cos(th)[:,None]-1)+r*v
 ex-=ex.max()
 p=w0*np.exp(ex);p/=p.sum()
 a=np.sum(p*v); dev=v-a
 b=np.sum(p*dev**2); d=np.sum(p*dev**3); e=np.sum(p*dev**4)-3*b*b
 C=b+3*a/r
 Cp=d+3*b/r-3*a/r**2
 lapJ=e+6*d/r+3*b/r**2-3*a/r**3+b*b+a*d+3*a*b/r
 return C+r*Cp,lapJ
for al in [0,.1,.5,1,2,4,8,16,32,64,128]:
 vals=[(r,*evala(al,r)) for r in np.geomspace(.01,100,80)]
 print(al, min(vals,key=lambda x:x[1]),max(vals,key=lambda x:x[2]))
