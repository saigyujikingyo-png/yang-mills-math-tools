"""Exact S^3 integral bounds for two temporal links incident to a changed spatial link."""
from fractions import Fraction as F
from math import comb, factorial
import json

def exp_bounds(b,n=112):
    lo=sum(b**i/factorial(i) for i in range(n+1))
    assert 0<=b<n+2
    return lo,lo+b**(n+1)/factorial(n+1)/(1-b/(n+2))

def radial(b,n=55):
    x=b*b/4
    p=sum(x**i/(factorial(i)*factorial(i+1)) for i in range(n+1))
    r=x/((n+2)*(n+3))
    assert r<1
    return p,p+x**(n+1)/(factorial(n+1)*factorial(n+2))/(1-r)

def pin(beta,sign,n=104,m=46):
    # Integrate exp(5 beta t) Z(beta sqrt(26 +/- 10t)), using the exact semicircle moments.
    e=[(5*beta)**i/factorial(i) for i in range(n+1)]
    a=[F(0)]*(m+1)
    for i in range(m+1):
        w=(beta**2/4)**i/(factorial(i)*factorial(i+1))
        for j in range(i+1):
            a[j]+=w*comb(i,j)*26**(i-j)*(sign*10)**j
    moment=[F(comb(2*j,j),(j+1)*4**j) for j in range((n+m)//2+1)]
    val=sum(x*sum(e[i]*moment[(i+j)//2] for i in range(j%2,n+1,2)) for j,x in enumerate(a))
    l,u=exp_bounds(5*beta,n)
    v,w=radial(6*beta,m)
    err=(u-l)*w+l*(w-v)
    assert 0<err<val/10**27
    return val-err,val+err

def ceilq(x,d=12):
    s=10**d
    return F(-(-x*s//1),s)
def floorq(x,d=12):return -ceilq(-x,d)
def cube_hi(z):
    l,r=F(0),z
    assert z>=1
    for _ in range(80):
        t=(l+r)/2
        if t**3>=z:r=t
        else:l=t
    return ceilq(r)
def proof(beta):
    lo,hi=pin(beta,1)
    low,high=pin(beta,-1)
    R=ceilq(hi/low)
    k=cube_hi(R**2)
    assert k**3>=R**2
    G=(3*k*k+4*k+2)/(k*k+k+1)**2
    old=cube_hi(exp_bounds(4*beta)[1])
    old_val=(3*old**2+4*old+2)/(old**2+old+1)**2
    z4=radial(4*beta)
    z6=radial(6*beta)
    assert 1<R<z6[0]/z4[1]<exp_bounds(2*beta)[0]
    S=4*R/(1+R)**2
    return dict(beta=str(beta),ratio_low=str(floorq(lo/high)),ratio_high=str(R),
                ratio_display=float(R),k_upper=str(k),one_end_floor=str(floorq(S)),
                one_display=float(floorq(S)),two_end_floor=str(floorq(G)),
                two_display=float(floorq(G)),old_lower_display=float(floorq(old_val)),
                old_over_new_ratio_R=float(exp_bounds(2*beta)[0]/R))
def matching(L):
    def shift(t,i,k=1):
        return tuple((v+(k if i==a else 0))%L for a,v in enumerate(t))
    ends={}
    for y in range(L):
        for z in range(L):
            for j in range(L//4):
                a=(4*j+2*((y+z)%2),y,z)
                for u in (a,shift(a,0)):
                    assert u not in ends
                    ends[u]=a
    for u,v in ends.items():
        for a in range(3):
            assert ends.get(shift(u,a),v)==v
    assert len(ends)==2*(L//4)*L**2
    return len(ends)//2

if __name__=='__main__':
    print(json.dumps(dict(rows=[proof(F(b)) for b in ('.125','2.299188','2.510363')],
                          matches={L:matching(L) for L in range(4,34,2)}),indent=2))
