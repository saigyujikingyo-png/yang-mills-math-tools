"""Exact scalar checks for WG. No continuum or group integration."""
from fractions import Fraction as F
from itertools import product


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def bounds():
    q, n, T = F(59,100), 128, 64
    mt = 3*T*8*32*n**3
    mr = 3*(4*n+2)*(8*n)*(32*n)
    for beta, sq in [(F(6,25),12),(F(7,25),16)]:
        check((beta*(12+q+1/q))**2 <= sq, "comparison")
        a,b,u = (4*beta*m*q**(L-1) for m,L in [(mr,n),(mt,n),(mt,2*n)])
        check(a < F(58,10**21), "arm")
        # exp(x) - 1 <= x/(1-x); sinh^2(x) <= x^2/(1-x)^2.
        check(2*b<1 and 2*b/(1-2*b)<F(2,10**18), "A0")
        check(u<2 and (u/(2-u))**2 < F(1,10**95), "trace")
    check(14*F('2.299188')/4 == F('8.047158'), "obstruction")


def finite():
    count = 0
    for values in product((F(1),F(2),F(5)), repeat=6):
        w, v = values[:3], values[3:]
        ratios = [x/y for x,y in zip(v,w)]
        l,h = min(ratios),max(ratios)
        norm = lambda x: sum(z*z for z in x)
        check(4*l*h*norm(v)*norm(w) <= (l+h)**2*sum(x*y for x,y in zip(v,w))**2,
              "row projection")
        for x,y in zip(v,w):
            check(l/h <= l*y/x <= 1, "dominated anchor")
        for g in ((1,2,3),(3,1,2)):
            avg = sum(x*y for x,y in zip(v,g))/sum(x*y for x,y in zip(w,g))
            check(l <= avg <= h, "endpoint averaging")
        count += 1
    return count


if __name__ == "__main__":
    bounds()
    print("WG PASS | beta=0.24 self-contained, 0.28 with sharp quarter |",
          finite(), "finite positive kernels | target row lower 8.047158")
