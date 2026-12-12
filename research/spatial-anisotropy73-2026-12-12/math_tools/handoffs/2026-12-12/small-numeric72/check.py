"""Run all exact certificates. Uses only Python's standard library and local files."""
from fractions import Fraction as F
from math import comb
from pathlib import Path

import airy
import angular
from trials import basis, gram, image, inner, laplacian, moment, stats


def direct(Y):
    # Symmetric Gram matrix, its diagonal sum and its adjugate.
    A = [[sum(Y[3*k+i]*Y[3*k+j] for k in range(3))
          for j in range(3)] for i in range(3)]
    a,b,c = A[0]
    _,d,e = A[1]
    _,_,f = A[2]
    u, v, w = d*f-e*e, c*e-b*f, b*e-c*d
    return a+d+f, u+a*f-c*c+a*d-b*b, a*u+b*v+c*w, b, v


def evaluate(tag, values):
    i,j,k,m = tag
    s,q,d,u,v = values
    return s**i*q**j*d**k*(1,u,v)[m]


def general():
    s = F(35,8)
    a,b,c = F(15,16), F(19,24), F(1,16)
    assert a+b-c*c > 0 and (a+b-c*c)**2 > 4*a*b
    assert b == F(2,3)+F(1,8)
    def exp_lower(x):
        term = result = F(1)
        for j in range(1,25):
            term *= x/j
            result += term
        return result
    assert exp_lower(2*s) > 86*s*s
    assert exp_lower(F(7)) > 512
    assert F(16,3)*s*s + (3+F(16,3)+F(4,45))*s + 7+F(23,18) < 8*s*s
    # Integrals of 1, t(1-t) and t^2 (1-t)^2 on the unit interval.
    assert F(1,2)-F(1,3) == F(1,6)
    assert F(1,3)-F(1,2)+F(1,5) == F(1,30)
    print("general centre-free heat-kernel constants passed")


def crosscheck():
    # Central differencing exact on polynomials up to degree 13.
    n = 6
    coeff = [F(2*(-1)**(k+1)*comb(2*n,n+k), k*k*comb(2*n,n))
             for k in range(1,n+1)]
    tags = basis(12,0) + basis(12,2)
    for Y in ([1,2,0, 0,1,-2, 3,-1,2], [1,3,0, 2,1,0, 1,1,0],
              [2,0,-1, 2,3,4, -3,2,-1]):
        base = direct(Y)
        samples = []
        for k in range(1,n+1):
            row = []
            for j in range(9):
                for sign in (-1,1):
                    x = list(Y)
                    x[j] += sign*k
                    row.append(direct(x))
            samples.append(row)
        for t in tags:
            v = evaluate(t,base)
            lhs = sum(c*(sum(evaluate(t,u) for u in row)-18*v)
                      for c,row in zip(coeff,samples))
            rhs = sum(a*evaluate(u,base) for u,a in laplacian(*t).items())
            assert lhs == rhs, (Y,t,lhs,rhs)
    assert moment(0,1,0) == 18 and moment(0,0,1) == 6
    radial = determinant = 1
    for k in range(21):
        assert moment(k,0,0) == radial
        assert moment(0,0,k) == determinant
        radial *= 9+2*k
        determinant *= (1+2*k)*(2+2*k)*(3+2*k)
    for spin in (0,2):
        tags = basis(12,spin)
        matrix = [[sum(c*gram(x,u) for x,c in image(t,7,4).items()) for u in tags]
                  for t in tags]
        assert matrix == list(map(list,zip(*matrix)))
    print("direct polynomial Laplacians, Gaussian moments and symmetry passed")


CASES = (
    # Name, spin, degree, coarse interval, mean bounds, variance bound, final interval.
    ("ground",0,44,"4.11","4.12","4.11671973488","4.11671973489","6.04e-11",
     "4.11671973485","4.11671973489"),
    ("scalar",0,44,"6.38","6.39","6.38635822554","6.38635822555","1.702e-7",
     "6.3863457","6.38635831"),
    ("tensor",2,48,"6.01","6.02","6.01449916075","6.01449916076","3.942e-9",
     "6.0144991505","6.0144991608"),
)


def overlap(solutions, g, t):
    # Graph control on the difference between normalized ground trial and exact g.
    dg = F("5e-6")
    dt = F("0.000231")
    assert 2*g[4] < dg**2*(F("6.38")-g[3])**2
    assert 2*t[4] < dt**2*(angular.RHO-t[3])**2
    hbound = F("3e-5")
    kbound = F("2.2e-5")
    assert hbound > g[6]*dg
    assert g[4]+(g[3]-g[5])**2 < (hbound-g[6]*dg)**2
    assert F(3,2)*kbound**2 > kbound*hbound + F(13,8)*dg**2
    Q2 = hbound**2 + 2*kbound**2
    dS = F("0.000032")
    assert F(8,15)*Q2 < dS**2
    assert 4*Q2 < F("0.00009")**2
    assert F("0.00009") + 2*g[3]*dg < F("0.00014")

    ground = solutions["ground"]
    tensor = solutions["tensor"]
    V = {(i,j,k,2):x for (i,j,k,m),x in ground.items()}
    q = {(i,j+1,k,0):x for (i,j,k,m),x in ground.items()}
    G = inner(ground,ground)
    T = inner(tensor,tensor)
    z = F(7,2)
    S2 = inner(V,V)/(15*z**4*G)
    M2 = inner(tensor,V)**2/(15*z**4*G*T)
    D2 = inner(q,q)/(z**4*G) - (inner(q,ground)/(z**2*G))**2
    assert F("1.12703")**2 < S2 < F("1.12704")**2
    assert F(".58604")**2 < M2 < F(".58605")**2
    assert F("2.60718")**2 < D2 < F("2.60719")**2
    E = dt*F("1.12704") + dS
    lo, hi = F(".5857"), F(".5864")
    s0, s1 = F("1.12699"), F("1.12708")
    assert lo < F(".58604")-E < F(".58605")+E < hi
    assert s0 < F("1.12703")-dS < F("1.12704")+dS < s1
    assert F(".27") < (lo/s1)**2 < (hi/s0)**2 < F(".271")
    assert F(".9297")**3 < 4*lo**3 < 4*hi**3 < F(".9309")**3
    d0, d1 = F("2.6070"), F("2.6074")
    assert d0 < F("2.60718")-F(".00014") < F("2.60719")+F(".00014") < d1
    assert F(".142") < 6*lo**2/(6*s1**2+d1**2)
    assert 6*hi**2/(6*s0**2+d0**2) < F(".144")
    print("first-cluster weights: traceless (0.270, 0.271), single loop (0.142, 0.144)")


def verify():
    lines = iter(Path(__file__).with_name('vectors.txt').read_text().splitlines())
    tab = {}
    solutions = {}
    for name, spin, degree, *row in CASES:
        a,b,m0,m1,V,L,U = map(F,row)
        assert next(lines) == name
        tags = basis(degree,spin)
        v = {tag:int(next(lines)) for tag in tags}
        assert len(tags) == len(v) == (972 if spin else 458)
        solutions[name] = v
        mean, variance = stats(v,7,4)
        assert a < m0 < mean < m1 < b < angular.RHO
        assert 0 < variance < V < min(m0-a,b-m1)**2
        tab[name] = (a,b,m0,m1,V,L,U)
        print(name, len(v), "mean and variance certified, interval", row[-2:])
    assert next(lines,None) is None
    g,s,t = (tab[name] for name in ("ground","scalar","tensor"))
    assert g[1] < t[0] < t[1] < s[0]
    # Exactly two scalars and one five-dimensional tensor below 6.4.
    for name,(a,b,m0,m1,V,L,U) in tab.items():
        upper_barrier = s[0] if name == "ground" else angular.RHO
        assert a < L < m0 - V/(upper_barrier-m1)
        if name == "scalar":
            assert m1 + V/(m0-g[1]) < U < b
        else:
            assert m1 <= U < b
    low = F("1.8977794156")
    high = F("1.8977794260")
    assert low < t[5]-g[6] < t[6]-g[5] < high
    assert F("3.01253704")**3 < 4*low**3 < 4*high**3 < F("3.01253706")**3
    assert g[6] < F("4.116719737")
    overlap(solutions,g,t)
    print("singlet h gap (1.8977794156, 1.8977794260)")
    print("fundamental Wilson H gap (3.01253704, 3.01253706)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    general()
    airy.main()
    angular.main()
    crosscheck()
    verify()
    print("small-numeric72 checks passed")
