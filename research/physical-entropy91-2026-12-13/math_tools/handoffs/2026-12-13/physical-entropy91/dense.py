"""Rational normalizations for the simultaneous detector of (101)."""
from fractions import Fraction as F
from math import comb, factorial as fac


def integral(f):
    return sum(F(x*y,1+i+j) for i,x in enumerate(f) for j,y in enumerate(f)
               if (i+j)%2 == 0)


def check():
    f = [(-1)**(i//2)*comb(3,i//2) if i%2==0 else 0 for i in range(7)]
    m = []
    for j in range(4):
        m.append(integral(f))
        f = [j*b for j,b in enumerate(f) if j]
    m = [x/m[0] for x in m]
    assert m == [1,F(39,10),F(429,10),F(3861,4)]
    u,v,kappa = F(4,13),F(11,20),F(14,25)
    # log(1+sqrt(2)) = 2 atanh(sqrt(2)-1), pi < 22/7
    x = F(4142,10000)
    assert (1+x)**2 < 2
    assert F(4*7,22)*sum(x**(2*j+1)/(2*j+1) for j in range(6)) > kappa
    assert 1+2/kappa < 5
    cumul = [1,0,0,0]
    for j,w in enumerate([u,v,u,v]):
        cumul = [sum(comb(2*i,2*l)*cumul[l]*m[i-l]/w**(2*(i-l))
                     for l in range(i+1)) for i in range(4)]
        if j==1:
            pair = cumul[-1]
    assert cumul[-1]/2 + pair < (27*kappa)**6
    def j(x):
        return sum((-1)**i*comb(6,i)*x**(2*i+1)/(2*i+1) for i in range(7))
    fraction = (1+j(F(1,4))/j(F(1)))/2
    assert fraction>F(8248,10000)
    a,h = 1-5*u/4,2+5*u/4+v
    assert a==2*u and h==F(763,260)
    exp_hi = sum(h**l/fac(l) for l in range(35))+h**35/fac(35)/(1-h/36)
    y = a/(2*h*exp_hi)
    assert 0<y<1
    upper = 16*27**3/(fraction*(y-y*y/2))
    assert upper < 70_000_000
    print("dense thermal coefficient below", 1+upper.numerator//upper.denominator)


if __name__=="__main__":
    check()
