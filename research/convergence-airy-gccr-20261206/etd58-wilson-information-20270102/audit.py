"""VA. Finite checks of angular windows, leaf multiplicities and pressure tails."""
from functools import lru_cache
from math import comb, cos, exp, factorial, log, log1p, pi, prod, sin

def angular(m,ell):
    # Exact Fourier coefficients of |sum exp(ijt)|^(2 ell), before normalization.
    p = [1]
    for _ in range(2*ell):
        q = [0]*(len(p)+m-1)
        total = 0
        for i in range(len(q)):
            if i<len(p):
                total += p[i]
            if i>=m:
                total -= p[i-m]
            q[i] = total
        p = q
    degree = (m-1)*ell
    assert p == p[::-1] and 2*pi*p[degree]*m*ell>=m**(2*ell)
    err = 2*pi*m*ell/4**ell
    for cut in (.85,1.4,2.52):
        a = [cut/pi]+[2*p[degree+i]/p[degree]*sin(i*cut)/(i*pi) for i in range(1,degree+1)]
        for i in range(201):
            theta = pi*i/200
            s = sum(c*cos(j*theta) for j,c in enumerate(a))
            assert -1e-12<=s<=1+1e-12
            if abs(theta-cut)>=2*pi/m:
                assert abs(s-float(theta<cut))<err+1e-12


@lru_cache(None)
def leaves(shape, u):
    w = max(shape)
    if w<2*u:
        assert min(shape)>=u
        return 1,prod(shape),0.
    i = shape.index(w)
    kids = [leaves(shape[:i]+(n,)+shape[i+1:],u) for n in (w//2,w-w//2)]
    return sum(k[0] for k in kids),sum(k[1] for k in kids),log(w)/w+max(k[2] for k in kids)


def counts():
    # Two independent species per site, gaps 1 and 3/2. At y=q+3/4,
    # leading contributions have q particles with at most one heavy species.
    for q in (1,2,3,4):
        y2 = 2*q+1
        for v in (8,27,100,10000,10**8):
            n = sum(comb(v,a)*comb(v,b) for a in range(q+1)
                    for b in range(q+1) if 2*a+3*b<=y2)
            high = comb(v,q) + comb(v,q-1)*v
            leading = v**q*(q+1)/factorial(q)
            assert 0<=n-high<=10*v**(q-1)
            assert abs(n-leading)<=20*v**(q-1)
    for k in range(2,32):
        x,y = exp(-k), exp(-1.5*k)
        f = log1p(x)+log1p(y)
        assert abs(f-x-y) <= (x*x+y*y)/2+1e-15*x
        assert .5*x <= f <= 2*x


if __name__=="__main__":
    angular(24,8)
    angular(37,9)
    for u in [16,37,128]:
        for shape in [(u,2*u,2*u-1),(2*u+1,u,10**10+3),(u**2,5*u,31*u+5)]:
            n,v,d = leaves(shape,u)
            assert n*(2*u)**3 >= v == prod(shape)
            assert d <= 18*log(u)/u
    counts()
    print("VA: 1206 angular filter points, 9 longest-edge trees, 20 multiplicities, 30 pressure checks")
