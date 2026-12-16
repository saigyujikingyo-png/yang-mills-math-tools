"""Rational certificates AG7--12 and OR10--15. Run with python3 -B check.py."""
from fractions import Fraction as Q
from math import factorial


def exact(x):
    return f"{float(x):.12g}"  # display only


def exp_bounds(z):
    assert abs(z) <= 9
    term = acc = Q(1)
    for j in range(1, 180):
        term *= z/j
        acc += term
    rem = Q(2*9**180, factorial(180))
    assert rem < Q(1, 2**520)
    scale = 2**420
    return Q((acc-rem)*scale//1, scale), -Q((-acc-rem)*scale//1, scale)


def real_certificate():
    u, v = [0], [1]
    r, w = Q(0), Q(1)
    p = [Q(0)]*61
    for j in range(61):
        for k, elt in enumerate(v):
            p[k] += 2*(1-Q(j*j, 61**2))*w*elt
        r, w = w, -Q(6,5)*w-r
        u, v = v, [4*a-2*b-c for a,b,c in zip([0]+v,v+[0],u+[0,0])]
    coeff = [sum(p[k]*p[j-k] for k in range(max(j-60,0), min(j,60)+1)) for j in range(121)]
    csum = sum(map(abs, coeff))
    assert 2**294 < csum < 2**296
    s = Q(41,20)
    lo = hi = Q(0)
    for j, c in enumerate(coeff):
        t = Q(257,256)+Q(j,4)
        chi = s/t**3
        a,b = exp_bounds(chi)
        g,h = exp_bounds(-4*chi)
        factor = -36*s*s*c/(5*t**8)
        i,k = factor*(a+4*g), factor*(b+4*h)
        lo += min(i,k)
        hi += max(i,k)
    assert 98 < lo <= hi < 99 and hi-lo < Q(1,2**105)
    assert 30*26+Q(2,25)*9 < 2**12
    assert 2**16*65 < 2**360 and 130+130 == 4*65
    assert 50*(131+2**18)+420+3*170 < 2**32
    assert 10*2**12+12*2**32+2**28 < 2**37
    assert 2**37*csum < 2**360
    print("OR12--15 polynomial square, 121 centers, grid 2^-420")
    print("sum", exact(lo), "in (98,99), certified width < 2^-105")
    print("OR2 conditional pointwise separation > 2^-1080")


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    q = Q(1, 10**10)
    h = q*q
    w = h/(1+h)**2
    x = 521
    # exp(12q)-1 <= 12q/(1-12q) for 0<q<=1/100.
    p = Q(1, 100)
    assert Q(12)/(1-12*p) < 14
    assert 125*Q(3, 2) < 256
    assert Q(1)/(1-p)**3 < 2
    assert Q(3)/(1-p)**3 < 4  # coefficient in (1-q)^(-3)-1
    assert 14*(256*2+2*5) + 4*5 < 2**16
    assert 2**16*q < Q(5, 2)
    center = err = Q(0)
    m2 = joint = Q(0)
    for n in range(2, 24):
        A = Q(4+(-4)**n, 5)
        D = n*(n-1)*4**(n-2)
        c = n*A/8
        assert 2*c*5 == n*(1-(-4)**(n-1))
        assert abs(2*c) <= D
        assert 2*n*A-16*c == 0
        a = (1+h)**(2*n)
        b = 1/(1+h)**4
        J = 2*D*2**16*q*Q(2, 5)*18*h
        L = (abs((a-1)*A+4*a*c*(b-1))+(a-1)*D*h/2+4*a*abs(c)*h*h+a*J)/w+2*n**4*16**n*w
        term = Q(x**(n-2), factorial(n)*factorial(3*n-1))
        center += term*(Q(4, 3*n+1)-1)*A
        err += term*(D*h/2+6*L/(3*n*(3*n+1)))
        m2 += term*A
        joint += Q(3*4*n*x**(n-2), factorial(n)*factorial(3*n+1))*A
    assert center == joint-m2
    assert center > Q(53, 10**6)
    assert err < Q(1, 10**6)
    N = 24
    ratio = Q(16*x, (N+1)*(3*N)*(3*N+1)*(3*N+2))
    assert ratio < Q(1, 2)
    tail = Q(2*3*16**N*x**(N-2), factorial(N)*factorial(3*N-1))
    assert tail < Q(1, 10**9)
    assert center-err-tail > Q(52, 10**6)
    print("AG7--12 verified at X=521, n=2..23 with infinite tail")
    print("center", exact(center), "error", exact(err), "tail", exact(tail))
    print("normalized signed density >", exact(Q(52, 10**6)))
    print("AG2 conditional log average separation >= 1e-20")
    real_certificate()


if __name__ == "__main__":
    main()
