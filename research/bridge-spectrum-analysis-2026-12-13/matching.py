"""An independent lower bound for missing interactions in the SU(2) two-seam test.

All comparisons use integers or rational numbers. No integration library.
"""
from math import isqrt,comb,factorial
from fractions import Fraction as F

def conv(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def pi_upper():
    atan=lambda u,n:sum((-1)**k*F(1,u**(2*k+1)*(2*k+1)) for k in range(n+1))
    p=F(355,113)
    # Machin formula.
    assert 16*atan(5,8)-4*atan(239,3)<p
    return p


def tilted_slacks():
    # On 0 <= z=t^2 <= 25 evaluate a minorant of the determinant
    # 2 u(t)^2 - v(t) multiplied by I0(t)^4.
    n=24
    A=[F(4**j,factorial(2*j)*(2*j+1)**2) for j in range(n+1)]
    B=[F(comb(2*j,j),4**j*factorial(j)**2) for j in range(n+1)]
    D=[v/(2*(j+1)**2) for j,v in enumerate(B)]
    # B[j+1]/B[j]=(2j+1)/(2(j+1)^3); D has still smaller ratios.
    pad=1/(1-F(25,(n+1)**2))
    B[-1]*=pad
    D[-1]*=pad
    L=[96*a/pi_upper()**4-b for a,b in zip(conv(A,A),conv(B,D))]
    R=conv(B,B)
    near=[a-F(97,200)*b+F(9,25)*p for a,b,p in zip(L+[0],R+[0],[0]+R)]
    far=[a-F(1,10)*b for a,b in zip([0]+L,R+[0])]
    assert min(near)>0 and min(far[1:])>0
    assert far[0]+F(9,25)*far[1]>0
    assert (F(79,250)**2 < F(1,10) < F(9,25)*(F(97,200)-F(9,25)**2))
    return len(near)+len(far)


def g_int(u,v,k,n):
    # Odd n is a lower bound, even n is an upper bound by Taylor remainder sign.
    return sum(F((-1)**i,2**i*factorial(i)*(2*i+k+1))
               *(F(v)**(2*i+k+1)-F(u)**(2*i+k+1)) for i in range(n+1))


def median():
    p=pi_upper()
    # t in [0,1]. Check t D(t) by concavity and D(t) by monotonicity of the minorant.
    a=F(14,25)
    w=1/(4*a)
    f=lambda t:(2-5*t*t/9)*(1-t*t/4)/p
    assert f(w)>a and f(F(1))>F(1,4)
    # t>=1 and t>=5. The normalizer decreases from these left endpoints.
    for t,l,c,h,H in [(1,2,F(13,20),F(1,4),F(3,2)),(5,4,F(17,25),F(2,5),F(13,10))]:
        def bessel(v):
            b=[F(t,2)**(2*i+v)/(factorial(i)*factorial(i+v)) for i in range(25)]
            assert F(t*t,4*25**2)<=F(1,100)
            return sum(b),sum(b)+b[-1]/99
        if t==1:
            assert 2*bessel(1)[1]<bessel(0)[0]
        exp_low=sum(F(t**i,factorial(i)) for i in range(29))
        assert p*p*t*bessel(0)[1]**2 < H*H*exp_low**2
        assert g_int(0,c,0,47)>g_int(c,l,0,48)
        assert g_int(c,l,2,47)-g_int(0,c,2,48)>2*h*H
    cap=F(79,250)
    assert F(2,5)*a>cap*F(7,10) and F(2,5)*F(1,4)>cap**2
    return True


def radius_floor(n,scale):
    # Worst beta=2. For survival Pr(sqrt(beta) r >= v), use v=7 i/(5n).
    k=32
    unit=factorial(k)*factorial(k+1)
    b=[36**j*unit//(factorial(j)*factorial(j+1)) for j in range(k+1)]
    denom=25*sum(b)+b[-1]
    assert F(36,(k+1)*(k+2)) < F(1,26)
    m=50*n*n
    coeff=[b[j]*m**(k-j) for j in range(k+1)]
    div=m**(k+1)*denom
    out=[scale]
    for i in range(1,n+1):
        v=m-49*i*i
        z=0
        for x in reversed(coeff):
            z=(z+x)*v
        out.append((25*scale*z)//div)
    mass=[a-b for a,b in zip(out,out[1:]+[0])]
    assert min(mass)>=0 and sum(mass)==scale
    return mass


def verify(n=800):
    checks=tilted_slacks()
    median()
    s=10**11
    mass=radius_floor(n,s)
    b=25*n*n
    d=200*b**4
    cap=79*s//250
    total=0
    for i,u in enumerate(mass):
        for j in range(1,i+1):
            a=49*i*j
            # x=a/b. rho(x) = min(.316,x sqrt(.485-.36 x^2)), capped at x=.6.
            if 5*a>=3*b:
                low=cap
            else:
                low=min(cap,isqrt(s*s*a*a*(97*b*b-72*a*a)//d))
            total+=u*mass[j]*low*(1+(i!=j))
    amp=F(total,s**3)
    safe=F(369,2500)
    assert amp>safe
    x=108*safe**2/4
    assert sum(x**i/factorial(i) for i in range(11))>F(9,5)
    return dict(grid=n,angular_coefficients=checks,amplitude_floor_1e10=amp*10**10//1,
                per_edge=str(safe**2),matching_at_most=107,
                touched=3456*(3456-107))


if __name__=='__main__':
    print(verify())
