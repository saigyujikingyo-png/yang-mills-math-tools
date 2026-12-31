"""Polynomial cutoffs, endpoint orders, interpolation and local unsmoothing."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from random import Random

def val(c,x):
    r=Q(0)
    for t in c[::-1]:
        r = r*x+t
    return r

def shift(c,a):
    return [sum(t*comb(j,i)*a**(j-i) for j,t in enumerate(c) if j>=i)
            for i in range(len(c))]

def cutoff(k):
    den=Q(factorial(k)**2,factorial(2*k+1))
    r=[Q(1)]+[Q(0)]*k+[-Q((-1)**i*comb(k,i),k+1+i)/den for i in range(k+1)]
    assert val(r,Q(1,2)) == Q(1,2) and val(r,0)==1
    assert den >= Q(3,16)**k/2
    assert sum(map(abs,r)) <= 32**k
    a=shift(r,1)
    assert not any(a[:k+1]) and a[k+1] !=0
    b=[Q(0)]*(4*k+3)
    b[::2]=r
    area=2*sum(t/(i+1) for i,t in enumerate(b))
    assert Q(1,2)<=area<=2
    b=[t/area for t in b]
    for sign in (-1,1):
        assert not any(shift(b,sign)[:k+1])
    # (b*b)(2-z) = int_0^z b(1-u)b(1-z+u) du
    e=[t*(-1)**i for i,t in enumerate(shift(b,1))]
    c=[Q(0)]*(len(b)*2)
    for i,x in enumerate(e):
        for j,y in enumerate(e):
            if x*y:
                c[i+j+1]+=x*y/Q((i+j+1)*comb(i+j,i))
    assert not any(c[:2*k+3]) and c[2*k+3]>0
    assert 2*sum(x*2**(i+1)/(i+1) for i,x in enumerate(c))==1
    return len(c)

def extrapolate(k,rng):
    nodes=sorted(rng.sample(range(2*k),k))
    c=[rng.randrange(-3,4) for i in range(k)]
    vals=[val(c,x) for x in nodes]
    total=0
    for z in (0,2*k):
        b=[prod(Q(z-y,x-y) for y in nodes if y!=x) for x in nodes]
        assert sum(u*v for u,v in zip(vals,b)) == val(c,z)
        cost=sum(map(abs,b))
        cap=Q((4*k)**(k-1),factorial(k-1))
        assert cost<=cap<=32**k
        total+=1
    return total

def packing(rng):
    # finite positions with modulation, irregular levels, and sparse tails
    s=0
    for n in range(30,538,13):
        mass=[rng.randrange(0,10)**4 * (1+(i%17==0)*n) for i in range(n)]
        if not sum(mass):
            continue
        f=[sum(y/(1+(i-j)**2) for j,y in enumerate(mass)) for i in range(n)]
        cap=24
        for i in range(n):
            z=max(f[max(0,i-cap):i+cap+1])
            if z>3*f[i]:
                continue
            far=sum(y/(1+(i-j)**2) for j,y in enumerate(mass) if abs(i-j)>cap)
            local=sum(mass[max(0,i-cap):i+cap+1])
            assert local+far+1e-9 >= f[i]
            assert max(mass[max(0,i-cap):i+cap+1]) <= 3*f[i]
            mid=sum(y/(1+(i-j)**2) for j,y in enumerate(mass) if 12<abs(i-j)<=cap)
            assert mid<=6*f[i]/12
            s+=1
    assert s>100
    return s

if __name__=='__main__':
    rng=Random(30_212)
    print('W7 endpoint and convolution coefficients',sum(cutoff(k) for k in range(1,25)))
    print('W10 rational extrapolations',sum(extrapolate(k,rng) for k in range(1,33) for _ in range(5)))
    print('local comparison points',packing(rng))
