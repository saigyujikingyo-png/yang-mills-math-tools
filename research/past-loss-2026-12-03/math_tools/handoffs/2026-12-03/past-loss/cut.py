"""Independent rational audit of the antipodal normalization and tilted moments."""
from fractions import Fraction as F
from itertools import product
from math import prod
import json

I=range(4)
def mat(fn):return [[fn(i,j) for j in I] for i in I]
def mul(a,b):return mat(lambda i,j:sum(a[i][k]*b[k][j] for k in I))
def power(a,n):
    z=mat(lambda i,j:F(i==j))
    for _ in range(n):z=mul(z,a)
    return z
def ch(l,x):return (1,0,-1,0)[l*x%4]
def rho(l):return F((24,14,8,14)[l%4],24)**4
K=power(mat(lambda i,j:F((15,4,1,4)[(j-i)%4],24)),4)
m=(3,2,1,2)
T=mat(lambda i,j:m[i]*m[j]*K[i][j])
def circle(n):
    t=[power(T,k) for k in range(n+1)]
    diag=mat(lambda i,j:F(i==j)*ch(1,i))
    raw=[]
    for a,x,y in product(I,repeat=3):
        h=[m[i]*t[n][i][a] for i in I]
        r=[m[i]*t[n-1][i][a] for i in I]
        w=sum(h)/(4*h[x])
        # B is the previous slice. Its conditional law retains the opposite end a.
        L=lambda b,i:m[i]**2*K[b][i]
        first=second=third=F(0)
        for b in I:
            p=L(b,x)*r[b]/h[x]
            samples=[L(b,i)/L(b,x) for i in I]
            avg=sum(samples)/4
            first+=p*avg
            second+=p*avg**2
            third+=p*sum(s*s for s in samples)/4
        assert first==w and third>=second>=w*w
        raw.append((a,x,y,h[x]*K[x][y]*r[y],h[x]*r[y]/4,w))
    Z=[sum(z for a,x,y,z,d,w in raw if a==i) for i in I]
    D=[sum(d for a,x,y,z,d,w in raw if a==i) for i in I]
    assert sum(Z)==sum(power(T,2*n)[i][i] for i in I)
    assert sum(z*w for a,x,y,z,d,w in raw)==sum(D)
    checks=0
    bad=[]
    for j in range(n+1):
        u=mul(mul(t[j-1],diag),t[n-j]) if j else None
        for l in (0,1,2,3):
            lhs=rhs=wrong=F(0)
            for a,x,y,z,d,w in raw:
                v=(u[y][a]/t[n-1][y][a] if j else ch(1,x))
                lhs+=z*w*ch(l,x)*v
                wrong+=z*w*ch(l,x)*v*Z[a]/D[a]
                rhs+=d*(rho(l)*ch(l,y)*v if j else
                        (rho(l-1)*ch(l-1,y)+rho(l+1)*ch(l+1,y))/2)
            assert lhs==rhs
            checks+=1
            if l and j and wrong/sum(Z)!=lhs/sum(D):
                bad.append(abs(wrong/sum(Z)-lhs/sum(D)))
    assert bad
    return dict(half=n,mean=str(sum(D)/sum(Z)),checks=checks,wrong_rows=len(bad),
                largest_error=str(max(bad)))
def logbounds(x):
    # Use powers of two to keep the atanh argument in [0,1/3].
    def lo(t):
        u=(t-1)/(t+1)
        return sum(2*u**i/i for i in range(1,51,2))
    a=F(x)
    i=0
    while a>=2:a/=2;i+=1
    assert 1<=a<2
    v=lo(a)+i*lo(F(2))
    return v,v+F(3*(i+1),51*3**51)
def tilt():
    lo=lambda x:logbounds(x)[0]
    hi=lambda x:logbounds(x)[1]
    x,y=6,22
    g=4*(y*lo(y)-y-x*hi(x)+x)-x*hi(2)-y*hi(3)-(y-x)*hi(3600)-1
    assert g>F(46,10) and F(13,2)**4<1800 and 22**4>10800
    assert F(8,2870)-8*(1+F(1,2870))/3600>F(1,2000)
    assert 1+F(45,2)*(hi(45)-1)+(1+2*hi(46))/2<69 and hi(230)/2<3
    checks=0
    for k in range(1,25):
        x=[F(k,50),F(k+25,50),F(1)]
        w=[F(1,5),F(3,5),F(1,5)]
        z=[s*(1-y) for s,y in zip(w,x)]
        v=lambda j:sum(s*y**j for s,y in zip(z,x))
        r=v(1)/v(0)
        det=v(0)*v(2)-v(1)**2
        assert r>=v(0)/v(-1) and det>=v(0)*sum(s*(1-y)**2*(r-y)**2 for s,y in zip(w,x))
        # Tilted two-point determinant comparison at equal gaps.
        for a,n in product(range(4),range(1,5)):
            b=v(2*a)*v(2*a+2*n)-v(2*a+n)**2
            assert b>=det*(x[0]*x[1])**(2*a+n-1)
            checks+=1
    return dict(cross=checks,g_min_milli=g*1000//1)
print(json.dumps(dict(circles=[circle(n) for n in (2,3,4)],tilt=tilt()),indent=2))
