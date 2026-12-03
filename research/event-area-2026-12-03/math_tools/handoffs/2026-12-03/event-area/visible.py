"""Finite projection tests, retaining a real label and an unseen cycling coordinate."""
import numpy as np,json,math,itertools
from fractions import Fraction as F
def check():
    rng=np.random.default_rng(8926)
    count=0;strict=0;extra=0
    for n in [4,5,7,8,11,13,31]:
        for d in [0.,.03,.2,.9,4.]:
            for trial in range(9):
                x=rng.normal(size=(3,n,4))
                if trial>=7:
                    wave=np.arange(n)[None,:,None]*(2*math.pi/n)
                    phase=rng.uniform(size=(3,1,1))*2*math.pi
                    hidden=np.array([1,-1,1,-1])[None,None,:]
                    x=np.cos(wave+phase)+hidden*(np.cos(wave+phase) if trial==7 else 1)
                x=x.mean(-1,keepdims=True)+d*(x-x.mean(-1,keepdims=True))
                x/=np.linalg.norm(x)
                u=x.mean(-1,keepdims=True)
                z=x-u
                r2=np.sum(z*z)
                vis=np.sum(x*x,axis=-1)
                def shift(t,k):return np.roll(np.roll(t,k,axis=1),k,axis=2)
                # The extra coordinate has period four. Do not wrap its shifts modulo n.
                c={l:np.sum(x*shift(x,l)) for l in range(-n,2*n)}
                for k in range(1,n):
                    g2=max(0,r2-float(np.sum(z*shift(z,k)))**2/r2) if r2>1e-20 else 0.
                    e2=np.sum((z-shift(z,k))**2)
                    if r2>1e-20:assert abs(g2-e2*(1-e2/(4*r2)))<1e-12
                    rho_g=math.sqrt(r2*g2)
                    V=np.sum(np.abs(vis-np.roll(vis,k,axis=1)))/2
                    for j in range(1,n):
                        h=1-c[j]
                        assert h>1e-9
                        L=9*(c[k-j]-c[k+j])**2/(128*h)-h/3
                        s=L-rho_g-9*g2/16
                        weak=L-25*r2/16
                        assert V+1e-12>=s and s+1e-12>=weak
                        count+=1;strict+=int(s>1e-9);extra+=int(s>1e-9 and weak<=0)
    assert strict>0 and extra>0
    return count,strict,extra
def restricted():
    # A hidden phase makes every visible event blind even if Pi X is nonzero.
    n=12
    phases=np.arange(n)*2*np.pi/n
    x=np.cos(phases[:,None]+phases[None,:])
    x/=np.linalg.norm(x)
    assert np.ptp(np.sum(x*x,axis=1))<1e-14
    assert np.sum(np.abs(x*x-np.roll(x*x,1,axis=0)))>.5
    # Invisible sign chosen with unequal probabilities: E[X|i]=cos(i)/sqrt(2).
    c=np.cos(phases);s=np.sin(phases)
    z=np.stack([c,c,s,-s],axis=1)*math.sqrt(2)
    assert np.max(abs(np.mean(z*z,axis=1)-1))<1e-13
    assert abs(np.mean(z.mean(axis=1)**2)-.25)<1e-13
    assert np.mean(abs(z*z-np.roll(z*z,1,axis=0)))>.5
    return dict(visible_square_share='1/4',visible_event=0)
if __name__=='__main__':
    count,a,b=check()
    print(json.dumps(dict(rows=count,positive=a,extra=b,example=restricted()),indent=2,sort_keys=True))
