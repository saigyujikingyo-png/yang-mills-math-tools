"""Check a timelike shell by direct angular and radial integration against (1)."""
import numpy as np
from scipy.integrate import quad
import json,math
def run():
    u,w=np.polynomial.legendre.leggauss(144)
    rows=[]
    for m in (.3,1.,2.):
        for t,z in ((1.5,.5),(3.,2.),(6.,4.),(10.,1.)):
            r=math.hypot(t,z)
            def integrand(p,side):
                E=math.hypot(p,m)
                v=p*p
                if side:
                    ang=(2*v/3+2*v*v/(15*m*m))*(1-z*z*E/(2*r))
                    return p*p*ang*math.exp(-r*E)/E
                a=v*(1+u*u)/2+v*v/(m*m)*(u*u*(1-u*u)/2+(1-u*u)**2/8)
                return p*p*np.dot(w,a*np.cos(z*p*u))*math.exp(-t*E)/(2*E)
            a,b=[quad(integrand,0,np.inf,args=(side,),epsabs=1e-22,epsrel=2e-12,limit=250)[0] for side in (0,1)]
            assert abs(a-b)<2e-8*abs(b),(m,t,z,a,b)
            rows.append([m,t,z,float('%.8g'%a),float('%.8g'%b)])
    return rows
if __name__=='__main__':print(json.dumps(run(),indent=2))
