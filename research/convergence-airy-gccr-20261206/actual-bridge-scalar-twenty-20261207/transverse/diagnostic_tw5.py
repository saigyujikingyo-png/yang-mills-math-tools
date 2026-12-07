"""Floating quadrature cross-check; never used as a proof certificate."""
import numpy as np,json
from scipy.special import roots_jacobi,roots_legendre,ive,gamma

def masses(beta,n):
 x,wx=roots_jacobi(n,.5,.5);wx*=2/np.pi
 c,wc=roots_legendre(n);wc/=2
 X=x[:,None,None];Y=x[None,:,None];C=c[None,None,:]
 ww=wx[:,None,None]*wx[None,:,None]*wc[None,None,:]
 a=np.sqrt(1-X*X)*np.sqrt(1-Y*Y)
 out=[]
 for sign,top in [(1,20),(-1,12)]:
  R=np.sqrt(18+sign*8*(X+Y)+2*X*Y+2*a*C)
  r=beta*R
  logz=r+np.log(2*ive(1,r)/r)
  density=np.exp(4*beta*(X+Y)+2*logz-beta*top)
  # Exact conditional leaf expectation of the original sixteen-face source.
  source=4*(4-X-Y-2*(4+sign*(X+Y))/R*ive(2,r)/ive(1,r))
  out.append((float(np.sum(ww*density)),float(np.sum(ww*density*source))))
 j0,jc=out
 return jc[0]/j0[0]/beta**.75,jc[1]/j0[1]/beta**1.25
C0=216*2**2.25*gamma(.75)/np.sqrt(np.pi)
CW=216*2**6.75*gamma(1.25)/(17*np.sqrt(np.pi))
out={}
for beta,n in [(16,56),(64,80),(256,112),(256,144)]:
 v=masses(beta,n)
 out[f'beta{beta}_nodes{n}']={'scaled_unweighted':v[0],'scaled_original_source':v[1]}
print(json.dumps({'status':'NUMERICAL-DIAGNOSTIC; no outward interval, no accepted tail certificate','exact_asymptotic_constants_float':{'unweighted':C0,'original_source':CW},'positive_Haar_Bessel_quadrature':out},indent=2))
