"""Offline checks for seed15-sources. Exact arithmetic except the free lattice."""
from fractions import Fraction as Q
from itertools import product
import math
import numpy as np


def check_flip():
    count = 0
    for k in range(2, 8):
        x = [Q(j+1, k) for j in range(k)]
        basis = []
        for z in x:
            poly = [Q(1)]
            for y in x:
                if y == z:
                    continue
                poly = [(-y*u+v)/(z-y) for u, v in zip(poly+[0], [0]+poly)]
            basis.append(poly)
        for i, j in product(range(k), repeat=2):
            assert sum(c*x[j]**u for u, c in enumerate(basis[i])) == (i == j)
        for a, b in product(range(k), repeat=2):
            if a == b:
                continue
            # Off-diagonal coefficients 1, arbitrary diagonal coefficients.
            def evaluate(i, j):
                return sum((basis[a][s]*basis[b][t]-basis[b][s]*basis[a][t])
                           * x[i]**s*x[j]**t for s, t in product(range(k), repeat=2))
            assert 2*evaluate(a,b)*evaluate(b,a) == -2
            assert all(evaluate(i,i) == 0 for i in range(k))
            count += 1
    return count


def free(mass, r, n, size):
    # Infinite time, one periodic space, Klein-Gordon nearest-neighbour action.
    p = np.arange(size) * (2*math.pi/size)
    E = np.arccosh(1 + (mass**2 + 2 - 2*np.cos(p))/2)
    u, w = np.exp(-r*E), 1/(2*np.sinh(E))
    def C(t, x):
        return np.mean(w*u**t*np.cos(r*p*x))
    a,b,c,h,g = C(0,0),C(1,0),C(2,0),C(1,1),C(2,1)
    d,e = a-b,b-c
    assert max(abs(C(0,1)-b),abs(C(0,2)-c),abs(C(1,2)-g)) < 3e-15
    f = w * (1-np.cos(r*p))
    lam = np.mean(f*u)/d
    var = np.mean(f*(u-lam)**2)
    H = h-c
    assert 2*a*H+1e-15 >= (b-g)**2
    cross = np.mean(2*np.cos(r*p)*f*(u-lam))
    assert abs(cross-(1-lam)*H-var) < 1e-14
    D = (1-lam)**2 * e**4/(16*a*a)
    assert d*var + 1e-18 >= D > 0
    M = np.mean(f*np.exp(E))
    eps = min(.5, D/(2*d*M))
    moments = [np.mean(f*np.exp(-n*j*E)) for j in (1,2,3)]
    det = moments[0]*moments[2]-moments[1]**2
    cert = D*eps**(4*n-2)/(2*r*r)
    assert det >= cert > 0
    return H, d*var, D, det, cert


if __name__ == "__main__":
    print("Exact flip tests",check_flip())
    for s in [Q(1,3),Q(2,3),Q(9,10)]:
        assert -(s-s**3)**2 < 0
    print("m r n H det0 lower0 det_near lower_near")
    for mass,r,n in product((.4,1.1),(1,2),(1,2)):
        small = free(mass,r,n,256)
        large = free(mass,r,n,512)
        assert np.max(abs(np.array(small)-large)) < 2e-15
        print(mass,r,n,*(f"{a:.8g}" for a in large))
