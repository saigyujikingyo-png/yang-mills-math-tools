"""Finite checks for Mass.md and Models.md. Run python3 -IB masscheck.py."""
from fractions import Fraction as F
from functools import lru_cache
from math import (ceil, comb, cos, exp, fsum, gamma, gcd, log, log1p, pi, prod, sqrt)
from random import Random


def moments():
    """Check (6), positivity interpolation (7), damping (9), extraction (16)."""
    rnd = Random(488)
    tested = 0
    for m in (4, 8, 12, 16, 20):
        for _ in range(18):
            n = m//2
            points = [F(rnd.randrange(1, 25), 24) for _ in range(6)]
            coefficients = [rnd.randrange(-10, 11) for _ in range(n+1)]
            direct = sum(z**m * sum(a*z**j for j,a in enumerate(coefficients))
                         for z in points)
            via_mom = sum(a * sum(z**(m+j) for z in points)
                          for j,a in enumerate(coefficients))
            assert direct == via_mom
            tested += 1
    for i in range(-5, 7):
        for j in range(-4, 6):
            if min(2*i+j, i+4*j) < 0:
                continue
            def value(y):
                return i*y+j*y*y
            samples = [value(F(a, 12)) for a in range(12, 25)]
            assert min(samples) >= 0 and max(samples) <= 6*min(samples)
            x = F(17, 5)
            a, b = value(x), value(2*x)
            assert (4*a-b)/(2*x) == i
            assert (b-2*a)/(2*x*x) == j
            tested += 1
    for m in (8, 16, 32, 64, 128):
        for n in (m//8, m//4):
            for j in range(33):
                z = F(j, 32)
                w = z**m*sum(comb(m+l-1, l)*(1-z)**l for l in range(n+1))
                assert 0 <= w <= 1
                if z >= 1-F(n, 8*m):
                    assert 1-w <= F(1, 2**n)
                tested += 1
    return tested


def chebyshev(n, x):
    a,b = 1,x
    for _ in range(n):
        a,b = b,2*x*b-a
    return a


def endpoint():
    tested = 0
    for n in (4, 8, 16, 32, 48):
        for a in (1, 3, 5, 8):
            # exp(Delta)=1+(a/n)^2, in exact arithmetic.
            scale = 1+F(a*a, n*n)
            denom = chebyshev(n, 2*scale-1)
            assert denom > 1
            for j in range(21):
                z = F(j, 20)/scale
                assert chebyshev(n, 2*scale*z-1)**2 <= 1
                tested += 1
            assert chebyshev(n, 2*scale-1)**2/denom**2 == 1
            tested += 1
    return tested


def kernel_and_distance():
    tested = 0
    for j in range(5, 15):
        rho = F(1, 2**j)
        for v in range(11, 20):
            n = 2**(j+v)
            a, d = n//8, ceil(128/rho)
            l = n//(4*d)
            assert l > 0 and 2*(a-1)+l*(d-1) <= n
            assert 16*F(22, 7)/(d*rho) < F(1, 2)
            assert l*d*d < n*n//4
            assert 6*(n//6-1) <= n
            tested += 1
    for i in range(-20, 21):
        for j in range(-20, 21):
            size = abs(i)+abs(j)
            a,b = abs(i+2*j), abs(i+4*j)
            assert 4*max(a,b) >= size
            assert 8*max(a,b)-abs(j) >= size
            assert max(a,b) <= 5*size
            tested += 1
    for j in range(1,22):
        # Integral of distance to Z in a segment of length l centered at 0.
        length = F(j,22)
        assert 2*(length/2)**2/2 >= length**2/8
        tested += 1
    return tested


def records():
    rnd = Random(884)
    tested = 0
    for _ in range(45):
        # W_k=2**(a_k/2), k<=a_k<=4k, increments bounded by 8.
        values = [0]
        for k in range(1, 96):
            values.append(max(k,min(4*k, values[-1]+rnd.randrange(-10,9))))
        max_seen, count = 0, 0
        for k in range(1, len(values)):
            h = 2*k+values[k]
            if h >= max_seen:
                max_seen = h
                count += 1
                assert all(values[k-j] <= values[k]+2*j for j in range(k+1))
            assert count*10 >= 3*k
            tested += 1
    return tested


def geometries():
    tested = 0
    for q in range(2, 42):
        for p in range(1,q):
            d = q//gcd(q,p)
            a = p//gcd(q,p)
            inv = pow(a,-1,d)
            b = (1-inv*a)//d
            assert inv*a+b*d == 1
            # Two half-period characters are exactly permuted by a unimodular map.
            image = {((inv*x+b*y)%2,(d*x-a*y)%2)
                     for x in (0,1) for y in (0,1)}
            assert len(image) == 4
            for u in (F(1,2), F(4)):
                t = F(1,8*q)
                assert min(d*t,u/d) >= 2*t
                assert max(d*t,u/d) <= 4
                tested += 1
    return tested


def algebra():
    tested = 0
    for c in (2,3,4):
        for n in range(40):
            x = F(n,11)
            D = (c*c-4)*x*x+6*(c-2)*x+1
            assert (c*x+3)**2-D == 4*(x*x+3*x+2)
            assert 9*D-(1+3*(c-2)*x)**2 == 8+48*(c-2)*x+36*(c-2)*x*x
            for j in range(15):
                y = F(j,7)
                assert (y*y+(c*x+3)*y+x*x+3*x+2 ==
                        x*x+(c*y+3)*x+y*y+3*y+2)
                tested += 1
    return tested


def arbitrary_order():
    """Sign separation of all thermal roots in Models section 4, rational."""
    count = 0
    for n in range(2,15):
        nodes = [-F(2*i+1,2) for i in range(n-1)]
        def raw(w):
            return prod(w+j for j in range(1,n-1))
        scale = 1+ceil(max(abs(w)**(n-1)/abs(raw(w)) for w in nodes))
        def polynomial(x,y):
            w = x+y+1
            return w**n+(x+1)*(y+1)*scale*raw(w)
        for x in [F(0), F(1,10000), F(1,3), F(3), F(25), F(10000)]:
            def transformed(w):
                return w**n-(x+1)*(x-w)*scale*raw(w)
            assert transformed(0) <= 0 and transformed(x) >= 0
            if x > 0:
                assert transformed(0) < 0 < transformed(x)
            for i,w in enumerate(nodes):
                y = w-x-1
                assert transformed(w) == polynomial(x,y) == polynomial(y,x)
                assert transformed(w)*(-1)**(i+1)>0
                count += 1
    return count


def energies(c,p):
    x = p*p
    root = sqrt((c*c-4)*x*x+6*(c-2)*x+1)
    high = (c*x+3+root)/2
    low = (x*x+3*x+2)/high
    return sqrt(low),sqrt(high)


@lru_cache(maxsize=None)
def vacuum(c,s,eta):
    # Symmetric trapezoid. The real-axis integrand is even, decays exponentially.
    step = 1/32
    hi = ceil(112/(s*step))
    sign = 1-2*eta
    def term(p):
        return -fsum(log1p(-sign*exp(-s*energy)) for energy in energies(c,p))
    return (term(0)/2+fsum(term(k*step) for k in range(1,hi+1)))*step/pi


def log_trace(c,t,s,theta,xi,eta):
    # xi,eta encode twice the half-character. The logarithm uses paired modes.
    hi = ceil(112*s/(2*pi*t))+3
    def mode(k):
        p = 2*pi*(k-eta/2)/s
        a = cos(pi*(xi+theta*(2*k-eta)))
        def component(e):
            r = exp(-t*e)
            return -0.5*log1p(r*r-2*r*a)
        return fsum(component(e) for e in energies(c,p))
    return t*vacuum(c,s,eta)+fsum(mode(k) for k in range(-hi,hi+1))


def two_traces(c,t,s,theta):
    vals = [log_trace(c,t,s,theta,xi,eta) for xi in range(2) for eta in range(2)]
    return vals[0],log(fsum(exp(v) for v in vals)/2)


def swaps():
    tested = 0
    largest = 0.
    for c in (2,3,4):
        for t,s in ((0.75,3.), (1.5,2.5), (2.,4.)):
            assert 0 < s*vacuum(c,s,0) < t*vacuum(c,t,0)
            assert vacuum(c,s,1) < 0
            tested += 1
            for q in range(1,7):
                for p in range(q):
                    if gcd(p,q) != 1:
                        continue
                    a = pow(p,-1,q)
                    one = two_traces(c,t,s,p/q)
                    two = two_traces(c,s/q,q*t,a/q)
                    for v,w in zip(one,two):
                        largest = max(largest,abs(v-w))
                        assert abs(v-w) < 5.e-11,(c,t,s,p,q,v,w)
                        tested += 1
    return tested,largest


def asymptotics():
    tested = 0
    for c in (2,3):
        for power in (12,16,20,24):
            s = 2**power
            # Evaluate scaled exponents without subtracting nearly equal numbers.
            def scaled(z):
                p = z*s**(-1/(2*c-2))
                x = p*p
                lo,hi = energies(c,p)
                d = x if c == 2 else x*x/(hi*hi-1)
                return exp(-s*d/(lo+1))
            val = (scaled(0)/2+fsum(scaled(k/100) for k in range(1,2001)))/(100*pi)
            exact = 1/sqrt(2*pi) if c == 2 else 2**0.25*gamma(0.25)/(4*pi)
            assert abs(val-exact) < 1.5*s**(-1/(c-1))
            tested += 1
    p = sqrt((-3+2*sqrt(6))/6)
    low = energies(4,p)[0]
    assert low < 1
    for n in range(5,145):
        s = (n+0.5)*2*pi/p
        best = min(energies(4,2*pi*k/s)[0] for k in (n,n+1))
        assert 0.1 < (best-low)*s*s < 20
        tested += 1
    return tested


if __name__ == '__main__':
    total = 0
    for fn in (moments,endpoint,kernel_and_distance,records,geometries,algebra,arbitrary_order,asymptotics):
        n = fn()
        print(fn.__name__,n)
        total += n
    n,err = swaps()
    print("swaps",n,"maximum log discrepancy",err)
    print("total",total+n)
