"""Independent rational ledger of the finite constants in (3)–(54)."""
from fractions import Fraction as F
from math import comb, gcd, factorial


def budget():
    a, b, e = F(1,10**8), F(1,10**6), F(1,10**10)
    assert 2**40*a > 4*32 and 32*a+e < b
    assert F(9,4)*65*b + 2*e < F(1,1000)
    assert 256*b+e < F(1,1000)
    assert 32*b+e < F(1,4096) and 32*a+e < F(1,10**5)
    assert F(3,4096) < F(1,1024) and F(3,10**5) < F(4,10**5)
    # Moment, phase, sieve remainders.
    assert F(1,16)-F(1,1024) > F(1,20)
    assert F(1,32)-F(1,1000)> F(1,100)
    assert F(1,16)-F(1,64)-F(1,512)-F(1,1024)> F(1,100)
    assert F(1,2)-F(1,1000)-2*(F(1,16)+F(1,512))-e > F(1,4)
    # Superlinear schedule.
    assert F(32768,8192)==4 and 32768**2//128 == 2**23
    assert 4096>112*4
    # (40), use log 2 between 2/3 and 1.  Euler number <3.
    assert F(11,1000)*F(2,3)-e>F(5,1000)
    assert F(2,5)-F(3,1000)-e>F(5,1000)
    # At n >= .00009 log m, derivative term base <= 2^-19.
    a0=F(9,10**5)
    assert F(8*4*3,10**12)/a0 < F(1,2**19)
    assert 19*F(2,3)*a0 - e>F(4,10**4)
    assert F(5,1000)-4*F(1,10**4)>F(4,10**4)
    assert F(1,10**4)-F(4,10**5)>F(5,10**5)
    assert F(5,10**5)-F(1,10**5)>F(3,10**5)>64*a
    # Fourfold difference and no-alias budget at the last window of (6).
    assert F(128,2048) < F(1,2)
    assert F(9,4)*F(65,2048) < F(8,100)
    assert F(2**11,2**18)==F(1,128)
    return "passed"


def angles():
    # Exact d-dimensional period changes and the mixed congruence (13).
    matched = 0
    for a in range(1,38):
        for j in range(a):
            if gcd(a, j)!=1:
                continue
            q=next(n for n in range(101,101+a) if (1+j*n)%a==0)
            inv=(1+j*q)//a
            assert inv*a%q == 1
            for x,y,z in [(1,0,3),(-53,24,21),(11,21,3),(0,-1,8)]:
                for b,l in [(-3,1),(1,0),(0,4),(2,-2)]:
                    n=b*x+y+l*z
                    assert F(n*inv,q)==F(j*n,a)+F(n,a*q)
                    matched += 1
    return matched


def dilation():
    cases = 0
    # Exact support equality, including the discarded 1/a phase.
    for a in range(1,18):
        for b in range(-5,6):
            for c in range(4):
                for y in range(-4,5):
                    z=y**2-4
                    x=-a*(b*y+c*z)
                    assert x%a==0
                    q=17*a-1
                    inv=(1+q)//a
                    assert (a*inv-1)%q ==0
                    assert (inv*(x+a*b*y+a*c*z))%q==0
                    assert F(inv,q)==F(1,a)+F(1,a*q)
                    cases += 1
    # Discrete positive even central difference and absolute coefficient.
    for j in range(1,46):
        mask=[(-1)**(j+k)*comb(2*j,k) for k in range(2*j+1)]
        assert sum(abs(t) for t in mask)==4**j
        assert sum(c*(k-j)**(2*j-1) for k,c in enumerate(mask))==0
        assert sum(c*(k-j)**(2*j) for k,c in enumerate(mask))==(-1)**j*factorial(2*j)
    return cases


def curvature():
    e0 = F(271828,10**5)
    e1 = F(271829,10**5)
    pe = sum(F(1,factorial(n)) for n in range(15))
    assert e0 < pe < pe+F(2,factorial(15)) < e1
    assert e1**32 < 8*10**13
    assert e1**15 < 10**7
    assert (F(105,100)**4)**5*e1**2<2**5
    assert e1**696 < F(201,100)**1000
    assert 2*200**2*10**15 < F(1,10**19)*e0**100
    assert 2*199**2*10**15 < F(1,10**19)*e0**99
    assert 2*700**2*10**15 < F(1,10**130)*e0**350
    assert 2*e1**500 < 10**(518-295)
    assert 2200> 1+701+2*701+4
    # Integral of (1-x^2)^3 on [-1,1] is 32/35.
    assert sum(F(2*(-1)**k*comb(3,k), 2*k+1) for k in range(4)) == F(32,35)
    assert F(35,32)*(8+24*10**32+72*10**64)*10**32<10**100
    interp=4*F(2,10**9)*F(1,20)**2/8
    assert interp<F(3,10**12)
    assert 72/F(105)**5>F(5,10**9)>32*F(4,10**12)
    assert (F(3,2)*F(3,2))>2
    # Positivity without logarithm evaluation.
    ratio=F(1)
    for j in range(6):
        r=F(100+j,100)
        for k in range(5):
            assert sum((-1)**(5-i)*comb(5,i)*F(100+i,100)**k for i in range(6))==0
        ratio*=r**(3*(-1)**(5-j)*comb(5,j))
    assert ratio>1 and (ratio-1)/ratio > F(5,10**9)
    return (ratio-1)/ratio


def run():
    print("exponents",budget(),"mixed angles",angles(),"dilations",dilation())
    print("fifth difference strict rational lower",float(curvature()))


if __name__=="__main__":
    run()
