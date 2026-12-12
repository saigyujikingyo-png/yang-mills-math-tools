"""Moments of the four-staple field by an electric slice of the 3D magnetic law."""
from interpolate import F,theta,ratio,const,magnet2,two_axis,sqrtceil,ceilq
from math import factorial,prod,comb
from functools import lru_cache


def rows(limit):
    den=[1]
    for f,r in [([1,-1],32),([1,3],12),([1,-10,9],2),([1,2,9],8)]:
        for _ in range(r):
            tmp=[0]*(len(den)+len(f)-1)
            for i,x in enumerate(f):
                for j,y in enumerate(den):tmp[i+j]+=x*y
            den=tmp
    out=[1]
    for i in range(1,limit//2+1):
        out.append(-sum(a*b for a,b in zip(den[1:],reversed(out))))
    assert out[:3]==[1,0,96] and min(out)>=0
    return out


@lru_cache(None)
def charged(b,limit=64):
    assert F(0)<b<1 and limit>=32 and not limit%2
    t=theta(1,b)
    z,u=magnet2(b)
    v,_=magnet2(2*b)
    v=ceilq(v*ratio(b,2)**16)
    l4=ceilq(24*t**4*(1+3*theta(2,2*b)))
    a4=ceilq(64*t**4*u*u)
    L=l4+sqrtceil(v*(two_axis(t*t)-1-96*t**8))
    a=ceilq(a4+v*t**6)
    U=ceilq(2*sqrtceil(a*L)+a+3*L**2+L**3)
    table={4:ceilq(a4+U*l4,10**30)}
    for i,w in enumerate(rows(limit)):
        if i>=3:
            table[2*i]=ceilq(t**(2*i)*(v+U*sqrtceil(v*w)),10**30)
    # For n>limit pay M_n<=(1/4)^(-n)*Z(1/4).
    far=v+U*sqrtceil(v*two_axis(F(1,4)))
    assert 2*t<F(1,2)
    return table,far,2*t


@lru_cache(None)
def tilts(b,K,count):
    assert count in (3,4)
    s=[F(1)]
    for j in range(1,K):
        s.append(s[-1]*b*b/(4*j*(j+1)))
    def square(x):
        return [sum(x[i]*x[n-i] for i in range(n+1)) for n in range(K)]
    v=square(s)
    if count==3:
        coeff=[sum(v[i]*s[n-i] for i in range(n+1)) for n in range(K)]
    else:
        coeff=square(v)
    return [ceilq(c/const(b)[0]**count,10**42) for c in coeff]


def falling(n,j):
    return prod((n-2*i)*(n+2-2*i) for i in range(j))


@lru_cache(None)
def poisson(b,g,j,count,K=28):
    assert 1<=j<=6 and 0<b<1 and g%2==0 and K>=2*j
    head=sum(falling(g+2*k,j)*w for k,w in enumerate(tilts(b,K,count)))
    # Fourfold convolution is dominated coefficient-wise by exp(b^2 z).
    assert (1+F(1,K-j+1))**(2*j)*b*b/(K+1)<F(1,2)
    return ceilq(head+2*falling(g+2*K,j)*b**(2*K)/factorial(K),10**25)


@lru_cache(None)
def radial(b,j,count=4,limit=64):
    assert 1<=j<=6
    table,far,z=charged(b,limit)
    base=poisson(b,0,j,count)
    excess=F(0)
    for n,p in table.items():
        g=2*(n//4)
        assert g>=2 and n%2==0
        excess+=p*n*poisson(b,g,j,count)/(8*g)
    n=limit+2
    assert (1+F(2,n-2*j+2))**(2*j)*z*z<F(1,2)
    rem=2*far*z**n*poisson(b,n,j,count)
    return ceilq(base+excess+rem),base,ceilq(excess),ceilq(rem,10**21)


if __name__=='__main__':
    for b in map(F,['.84','.85','.86']):
        tab,_,_=charged(b)
        print('b',b,'p4,6,8',*[float(tab[k]) for k in (4,6,8)])
        for j in range(1,6):
            print('j',j,*[float(x) for x in radial(b,j)])
