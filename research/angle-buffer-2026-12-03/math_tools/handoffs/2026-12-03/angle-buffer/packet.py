"""Four-dimensional continuum checks for three rotated, internally differenced scalar words."""
from functools import lru_cache
from fractions import Fraction as Q
import json
from itertools import product
import mpmath as mp

mp.mp.dps=54
pts=[(mp.mpf(i)/4,mp.mpf(j)/2,i*j) for i,j in product((-1,1),repeat=2)]


@lru_cache(None)
def green(m,r):
    return mp.mpf(1)/r**2 if not m else m*mp.besselk(1,m*r)/r


def pair(t,x,alpha,beta,m=1):
    # The bra is reflected after the internal rotation. Drop only 1/(4 pi^2).
    sa,ca=mp.sin(alpha),mp.cos(alpha)
    sb,cb=mp.sin(beta),mp.cos(beta)
    return mp.fsum(w*v*green(m,mp.sqrt((t-a*sa-b*sb)**2+
                                      (x-a*ca+b*cb)**2+(y-z)**2))
                   for a,y,w in pts for b,z,v in pts)


def row(q,m,r=1):
    th=2*mp.pi/q
    t=mp.cot(th)
    d=mp.tan(th/2)
    def a(u):
        return (pair(u,0,-th,-th,m)+pair(u,0,th,th,m))/2-pair(u,1,-th,th,m)
    d0=pair(t,0,0,0,m)
    c=(pair(t,0,-th,-th,m)+pair(t,0,th,th,m))/2-d0
    e=d0-pair(t+d,0,0,0,m)
    err=abs(a(t)-c-e)/(d*d0)
    assert err < mp.mpf('1e-36')
    a0=a(t)
    a1=a(t+2*r)
    a2=a(t+4*r)
    assert a0>a1>a2>0 and a0-2*a1+a2>0
    assert abs((a0-2*a1+a2)+(a1-a2)-(a0-a1)) < d0*mp.mpf('1e-38')
    return dict(q=q,t=t,m=m,torque=c/(d*d0),energy=e/(d*d0),angle=a0/(d*d0),
                shifted=a1/(d*d0),net=(a1-c)/(d*d0),
                innovation=(a1-a2)/(d*d0),representation=(a0-2*a1+a2)/(d*d0),
                wrong_same_angle=(pair(t,1,0,0,m)-pair(t+d,0,0,0,m))/(d*d0),
                **({'T_energy':t*e/(d*d0),'T_torque':t*c/(d*d0)} if not m else {}))


def aperture(b,m=1,r=1):
    s=mp.sqrt(2*m)*b
    p=mp.mpf(1)
    for j in (4,2,0):
        u=mp.mpf(j+1)/2
        x=mp.gammainc(u,0,s*s,regularized=True)
        y=2*mp.quad(lambda z:z**j*mp.exp(-z*z),[0,s])/mp.gamma(u)
        assert abs(x-y)<mp.mpf('1e-45')
        p*=x
    def net(k):
        return m*(3*p*k/(k+mp.expm1(2*m*r))-2)
    threshold=2*mp.expm1(2*m*r)/(3*p-2) if 3*p>2 else None
    if threshold:
        first=int(mp.floor(threshold))+1
        assert net(first)>0 and net(first-1)<=0
    return dict(b=b,p=p,net_one=net(1),net_16=net(16),net_limit=m*(3*p-2),
                first_passing=first if threshold else None)


def algebra():
    # A finite-k harmonic upper is sharp even for a single Gaussian mode.
    count=0
    for i,j,k in product(range(1,13),range(1,13),[1,2,3,5,8,16,31,128]):
        a=Q(i,5)
        h=Q(j,12)*a
        risk=h/k+(k-1)*h*h/(k*a)
        weight=h/risk
        assert 2*h*weight-risk*weight**2==k*a*h/(a+(k-1)*h)
        for shift in (Q(-1,7),Q(1,11)):
            x=weight+shift
            assert 2*h*x-risk*x*x<k*a*h/(a+(k-1)*h)
        count+=1
    return count


def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,(mp.mpf,float)):return float(mp.nstr(x,11))
    return x


def main():
    vals=[row(q,m) for m in (1,0) for q in (512,2048,8192,32768)]
    assert abs(vals[3]['torque']-2)<.01 and abs(vals[3]['angle']-3)<.02
    assert abs(vals[-1]['T_torque']-8)<.001 and abs(vals[-1]['T_energy']-6)<.001
    ap=[aperture(b) for b in (.75,1,1.25,1.5,2,3)]
    return clean(dict(single_mode=algebra(),rows=vals,apertures=ap,
                      all_past_limit=3*mp.exp(-2)-2,critical_r=mp.log(mp.mpf(3)/2)/2))


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
