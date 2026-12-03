"""Independent shell and radial evaluations of a Wilson one-link mixture."""
import json
import math
import numpy as np
from scipy.special import ive,kve
from scipy.integrate import quad_vec

def logzscaled(r):
    # log[Z(r) exp(-r)], including r=0
    x=np.asarray(r,dtype=float)
    return np.log(np.divide(2*ive(1,x),x,out=np.ones_like(x),where=x>0))
def field(r):
    x=np.asarray(r,dtype=float)
    return np.divide(ive(2,x),x*ive(1,x),out=np.full_like(x,.25),where=x>0)
def kernel(r):
    return r*ive(1,r)*kve(1,r) if r>0 else 0.

def angle(n):
    a=np.pi*np.arange(1,n+1)/(n+1)
    return np.cos(a),np.sin(a),2*np.sin(a)**2/(n+1)

def result(a,b,n):
    t,s,w=angle(n)
    def law(row):
        weights=np.array([x[0] for x in row],dtype=float)
        pins=np.array([x[1] for x in row],dtype=float)
        c=np.log(weights)-logzscaled(abs(pins))-abs(pins)
        assert abs(weights.sum()-1)<1e-14
        def obs(r):
            along=r+pins[:,None]*t
            perp=pins[:,None]*s
            l=np.hypot(along,perp)
            parts=np.exp(c[:,None]+(l-r)+logzscaled(l)-logzscaled(r))
            den=parts.sum(axis=0)
            mult=parts*field(l)/den
            return den,(mult*along).sum(axis=0),(mult*perp).sum(axis=0)
        actual=np.exp(c[:,None]+pins[:,None]*t).sum(axis=0)
        return obs,actual
    f,p=law(a);g,q=law(b)
    assert max(abs(w@p-1),abs(w@q-1))<3.e-13
    exact=np.array([w@(p*np.log(p/q)),.5*w@((np.sqrt(p)-np.sqrt(q))**2)])
    def integrand(r):
        den,u,v=f(r);de,x,y=g(r)
        val=w*((u-x)**2+(v-y)**2)
        k=kernel(r)
        assert 0<=k<=.50000001
        return np.array([k*(val@den),.25*k*(val@np.sqrt(den*de)),.5*(val@den)])
    v,err=quad_vec(integrand,0,np.inf,epsabs=1.e-10,epsrel=2.e-11)
    assert abs(v[:2]-exact).max()<5.e-9 and v[2]>=v[0]-2.e-10
    return v,exact,err

def main():
    cases=[([(1,0)],[(1,1)]), ([(1,3)],[(1,-2)]), ([(1,13.795128)],[(1,-13.795128)]),
           ([(.5,5),(.5,-5)],[(1,0)]), ([(.25,1),(.75,-2)],[(.6,3),(.4,1)]),
           ([(.5,4),(.5,-4)],[(.5,-4),(.5,4)])]
    out=[]
    for a,b in cases:
        x,e,_=result(a,b,64)
        y,f,err=result(a,b,128)
        assert max(abs(x-y))<2.e-8 and max(abs(e-f))<1.e-10
        out.append(dict(p=a,q=b,KL=float(f[0]),h=float(f[1]),
                        restored_KL=float(y[0]),restored_h=float(y[1]),
                        constant_half=float(y[2]),residual=float(max(abs(y[:2]-f))),
                        estimated_quad_error=float(err)))
    return out
if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
