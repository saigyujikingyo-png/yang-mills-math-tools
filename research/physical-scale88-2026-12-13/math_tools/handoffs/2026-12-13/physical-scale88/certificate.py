"""Rational certificate for the angular interpolation and finite-seed constants."""
from fractions import Fraction as F
from math import comb, isqrt


def log_bounds(x, n=30):
    x = F(x)
    assert x >= 1
    if x >= 2 and x != 2:
        k = 0
        while x >= 2:
            x /= 2
            k += 1
        a,b = log_bounds(2,n)
        c,d = log_bounds(x,n)
        return a*k+c, b*k+d
    v = (x-1)/(x+1)
    a = 2*sum(v**(2*i+1)/(2*i+1) for i in range(n))
    return a, a + 2*v**(2*n+1)/((2*n+1)*(1-v*v))


def log_lo(x):
    return log_bounds(x)[0]


def log_hi(x):
    return log_bounds(x)[1]


def check_general():
    assert 14*40**3*321 < 2**29*log_lo(2)
    assert log_hi(2)*46+1 < 33 < 12*3
    assert 16*F(50,16) == 50
    # Machin with the first two alternating terms at 1/5, first at 1/239.
    assert 16*(F(1,5)-F(1,3*125))-F(4,239) > F(314,100) > F(50,16)
    assert log_lo(F(21,20)) > F(1,24)
    assert log_lo(F(10,7)) > F(7,20)
    assert log_lo(F(40,21)) > F(3,5)
    assert 64*4*(2+33*F(5,3)) < 16384
    assert 64*4*(2+12*2*F(21,20)**2) < 16384
    assert 64*F(9,4)**2*(2*F(3,4)**3+27*F(21,20)**2)<16384
    assert 64*F(9,4)**2*F(3,4)**3*(2+33*F(20,7))<16384
    for h in range(2,513):
        k=h-1
        assert (2+2**(2*k))*comb(6*h+2*k,2*k)<=2**(10*h-1)
        assert h**3*(2**(10*h-1)+1)<=2**(12*h)
        assert h*(1+2**(14*h))<=2**(15*h)
        assert F(8*h,4*h-1)<=3 and F(2*h,4*h-1)<=1
    print("universal constants plus 511 binomial rows passed")


def ceildiv(x):
    return -((-x.numerator)//x.denominator)


def criterion(k, h, w, c=None):
    """c>=1, 8h<=c^2. Guarantee omega=2^-h, gap*T >= c log(2)."""
    if c is None:
        c=F(isqrt(8*h*10**8)+1,10**4)
    k,w,c=F(k),F(w),F(c)
    assert 1<=k<w<h and c*c>=8*h
    L = 1+max(ceildiv(w*w*(46*h*log_hi(2)+log_hi(2*w))/F(314,100)),
               ceildiv((46*h*log_hi(2)+h)/h/log_lo(h/w)))
    assert c>=4 and log_hi(k)*(1+F(2,1)/(c*L-2))<=log_lo(w)
    m=ceildiv(c**4*(L+1))
    return m, L


def sample():
    for k in (1,2,3,4,8,16,32,64,128,256,1024):
        h=k+1
        w=F(100*k+1,100)
        m,L=criterion(k,h,w)
        print("K",k,"h",h,"L",L,"m",m)
    print("no real-field pressure input is read")


if __name__ == "__main__":
    check_general()
    sample()
