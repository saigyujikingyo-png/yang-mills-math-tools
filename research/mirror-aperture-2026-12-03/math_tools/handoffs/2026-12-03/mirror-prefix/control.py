"""Polarize the three scalar tests over Q, then read the stored frames independently."""
from fractions import Fraction as Q
from pathlib import Path
import math,json
import numpy as np
from scipy.special import stdtrit
import measure
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
def response(w,v):
    c0,b0,h0,c1,b1,h1,c2,b2,h2,c3,b3,h3,c4,b4,h4=w
    u,t=v
    D=c2*u*u+2*c3*u*t+c4*t*t
    def calc(a,b,r,s,k,p,q):
        return (2*a*(u*c1+t*c2)+2*b*(u*r+t*s)
               -(a*a+b*b)*c0-2*k*a*b-(p-1)*q
               -(Q(1,p)+(1-Q(1,p))*eta)*D)
    a,b=Q(7263*u+355*t,10**6), Q(2230*u+403*t,10**6)
    eta=Q(1,2048)
    one=calc(a,b,b1,b2,c1,2000,c2*a*a+2*c3*a*b+c4*b*b)
    a,b=Q(31227*u+1645*t,10**6),Q(664*u+1645*t,10**6)
    eta=Q(1,32)
    both=calc(a,b,c3,c2,c4,500,c4*(a*a+b*b)+2*h4*a*b)
    return np.array([one,both,Q(7,8)*(u*u*c1+2*u*t*c2+t*t*c3)-D],dtype=object)
def pol(w):
    x,y,z=[response(w,v) for v in [(1,0),(Q(-1,20),1),(Q(19,20),1)]]
    return np.stack([x,y,(z-x-y)/2],axis=1)
def infer():
    coeff=np.array([pol(row) for row in np.eye(15,dtype=int).tolist()],dtype=float)
    a=np.load(HERE/'confirm.npz')['x']
    assert a.shape==(128,64,2,5,3)
    y=(a.reshape(-1,15)@coeff.reshape(15,9)).reshape(128,64,2,3,3)
    check=np.stack([measure.S.T@measure.table(row)@measure.S for row in a.reshape(-1,5,3)])
    gap=np.max(np.abs(y.reshape(-1,3,3)-check[:,:,[0,1,0],[0,1,1]]))
    assert gap<2e-15
    crit=-stdtrit(127,.05/12)
    out={}
    for j,key in enumerate(['raw','arms']):
        chain=y[:,:,j].mean(axis=1)
        mu=chain.mean(axis=0)
        half=crit*np.linalg.norm(chain-mu,axis=0)/math.sqrt(128*127)
        rows=[]
        for i,(m,h) in enumerate(zip(mu,half)):
            ell,r,u=(math.floor((m[0]-h[0])*1e14),math.floor((m[1]-h[1])*1e14),
                     math.ceil((abs(m[2])+h[2])*1e14))
            v=(268000,6369000,27700000)[i]
            if j==1:assert min(ell,r)>v and (ell-v)*(r-v)>u*u
            rows.append([ell,r,u])
        out[key]=rows
    return out
def root_test():
    # Normalized Laguerre coefficients, moments divided by Gamma(5/2).
    import scipy.special as sf
    out=[]
    for k in (1,2,3,4,8,16,32,64,128):
        alpha=Q(3,2)
        cf=[Q(1)]
        for j in range(k):
            cf.append(-cf[-1]*(k-j)/((j+1)*(alpha+1+j)))
        mom=[Q(1)]
        for j in range(2*k):
            mom.append(mom[-1]*(j+alpha+1))
        for j in range(k):
            assert sum(a*mom[i+j] for i,a in enumerate(cf))==0
        c2=cf[2] if k>=2 else 0
        assert -cf[1]/(cf[1]**2-2*c2)==Q(35,4*k+10)
        xi=float(sf.roots_genlaguerre(k,float(alpha))[0][0])
        assert 0<xi<=35/(4*k+10)+1e-12
        out.append([k,round(xi,8),round(math.sqrt(7/(4*k+10)),8)])
    return out
def data():
    for den in (2,3,5,17):
        for i in range(den+1):
            x=Q(i,den)
            assert 4-27*x*(1-x)**2==(1-3*x)**2*(4-3*x)
            for n in range(1,21):
                assert 2*(1-x**(6*n-1))>=1-x**(8*n-1)
    for n in range(0,50):
        r=6*n+4
        a=[Q((-1)**j*math.comb(r,j),2**r) for j in range(r+1)]
        assert sum(x*x for x in a)>=Q(1,2*r+1)
        if n<5:
            for k in range(r+1):
                assert sum(x*y for x,y in zip(a,a[k:]))==Q((-1)**k*math.comb(2*r,r+k),4**r)
        assert 27**r>=10800*(2*r+1)*(2881*6210)**n
    cases=0
    for m in range(-4,5):
        for h in range(-5,6):
            for t in (Q(1,2),Q(1,500),Q(1,2000)):
                for p,q in ((0,0),(0,1),(1,1)):
                    g=h*q
                    for e in (0,1):
                        H=(p*g)**2+e
                        lhs=(1-t)*(q-p)*m*m-2*m*g+g*g+t*m*m+(1/t-1)*H
                        rhs=(q-p)*(m-g)**2+p*(t*m-g)**2/t+t*(1-q)*m*m+(1/t-1)*e
                        assert lhs==rhs>=0
                        cases+=1
    return dict(laguerre=root_test(),test_corners_1e14=infer(),scalar_cases=cases,step_cases=50,
                r_at_n1=10,zeta_at_n1=str(Q(1,1800*21*2881*6210)))
if __name__=='__main__':print(json.dumps(data(),indent=2))
