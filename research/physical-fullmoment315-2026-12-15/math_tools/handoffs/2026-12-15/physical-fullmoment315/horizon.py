"""Finite algebra for the pressure and heat capacity estimates. No I/O dependencies."""
from fractions import Fraction as F
from itertools import permutations
from math import cos, exp, expm1, fsum, hypot, log, pi, sin, sqrt
from random import Random

rng = Random(409)


def multiply_jets(a, b):
    return (a[0]*b[0], a[0]*b[1]+a[1]*b[0],
            a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2])


def determinant_jet(terms):
    d = len(terms)
    values = [F(0)]*3
    for perm in permutations(range(d)):
        sign = (-1)**sum(perm[i] > perm[j] for i in range(d) for j in range(i))
        prod = (F(sign), F(0), F(0))
        for i, j in enumerate(perm):
            prod = multiply_jets(prod, terms[i][j])
        values = [x+y for x, y in zip(values, prod)]
    return values


def matrix(d):
    a = [[F(rng.randrange(-13, 15), rng.randrange(1, 8)) for _ in range(d)]
         for _ in range(d)]
    return [[(a[i][j]+a[j][i])/2 for j in range(d)] for i in range(d)]


def logdet_case(d, t):
    weights = [rng.randint(1, 13) for _ in range(d)]
    q = [F(x, sum(weights)) for x in weights]
    j, k = matrix(d), matrix(d)
    u1 = sum(q[i]**2*j[i][i] for i in range(d))/sum(x*x for x in q)
    v = [[u1*(i == l)-j[i][l] for l in range(d)] for i in range(d)]
    terms = [[(F(i == l)/(t*q[i]), v[i][l], -k[i][l])
              for l in range(d)] for i in range(d)]
    p, p1, p2 = determinant_jet(terms)
    # f at the moving stationary point has the same second derivative
    # as its restriction to the tangent straight line through that point.
    assert u1-p1/(t*p) == sum(q[i]*j[i][i] for i in range(d))
    exact = sum(q[i]*k[i][i] for i in range(d))
    exact += t*sum(q[i]*q[l]*v[i][l]**2 for i in range(d) for l in range(d))
    assert (p1*p1-p*p2)/(t*p*p) == exact


def pair_weight_case(g, h, s):
    g, h = sorted((g, h))
    u = (h-g)*s
    w = exp(-g*s)*(-expm1(-u)/u if u else 1)
    ratio = w*(1+g)*(1+h)
    # (1+h)/(1+g) <= 1+h-g. sup_v (1+v)^2 exp(-v/3) < 7.
    assert ratio <= 28
    return ratio


def pressure_case():
    # D=diag(0,-g), J is a generic symmetric real matrix.
    g, s = 10**rng.uniform(-8, 1), 10**rng.uniform(-6, -1)
    a, b, c = (rng.uniform(-2, 2) for _ in range(3))

    def leading(x):
        return ((a+b)*x-g+hypot((a-b)*x+g, 2*c*x))/2

    r, l = leading(s), leading(-s)
    q = (r-l)/(2*s)
    d = (r+l)/2
    assert abs(s*(a-q)) <= d+1e-12
    assert abs(s*(b-q)) <= g+d+1e-12
    assert (s*c)**2 <= d*(g+d)+1e-12


def heat_values(y, t, a, gaps):
    rates = [0.0]+[a-v/t for v in gaps]
    logh = a*t+log(fsum(exp(-v) for v in gaps))
    weights = [1.0]+[exp(y*s-logh) for s in rates[1:]]
    total = fsum(weights)
    mean = fsum(s*w for s, w in zip(rates, weights))/total
    v = fsum((s-mean)**2*w for s, w in zip(rates, weights))/total
    k3 = fsum((s-mean)**3*w for s, w in zip(rates, weights))/total
    return y*y*v, 2*y*v+y*y*k3


def heat_test(t, a, gaps):
    low, high = t, t+8/(t*a*a)
    origin, left = heat_values(low, t, a, gaps)
    assert left > 0 > heat_values(high, t, a, gaps)[1]
    for _ in range(64):
        mid = (low+high)/2
        if heat_values(mid, t, a, gaps)[1] < 0:
            high = mid
        else:
            low = mid
    y = (low+high)/2
    scaled = (y-t)*t*a*a/4
    rise = heat_values(y, t, a, gaps)[0]-origin
    assert abs(scaled-1) < 20/(a*t)
    assert abs(rise-1) < 20/(a*t)
    return scaled, rise


def spike_integral(t):
    # Integrate R(T_x,x)/T_x^5 dx / eta using u=T(x-1).
    a = 1/12
    step = 0.01
    result = []
    for i in range(-3200, 3200):
        u = (i+0.5)*step
        v = u/t
        rates = [a-(3+j)*v+expm1(-v) for j in (-1, 0, 1)]
        low, high = 0.0, 2*t
        top = max(rates)
        for _ in range(54):
            y = (low+high)/2
            if y*top-t*a+log(fsum(exp(y*(p-top)) for p in rates)) > log(3):
                high = y
            else:
                low = y
        y = (low+high)/2
        result.append(0.5*(y/t)/(1+exp(y*v)+exp(-y*v)))
    return fsum(result)*step


def phase_test():
    eta = 1/(100*pi*pi)
    for t in (512, 1024, 2048):
        k = int(exp(t/10))+1
        for j in range(1, 13):
            y = F(12+j, 13)*t
            p = eta*float(y)**6/k**2
            for n in range(41):
                phase = F(n, 137)
                angle = 2*pi*float((k*phase) % 1)
                loss = p*(1-cos(angle))
                assert 0 <= loss <= 2*p < 1
                assert abs(loss/p-2*sin(angle/2)**2) < 1e-14
                assert abs(p*k*k/(eta*float(y)**6)-1) < 1e-14
    for i in range(-128, 129):
        q = F(2)**i
        c = q+1/q
        assert (c+4)/(1+c) >= 1
    return 3*12*41, 257


def profile_energy_test():
    # For exp(-p*u) H=cosh(u/2)^2, delta=2 and c=1/2.
    for i in range(-128, 129):
        q = F(2)**i
        f = (q+2+1/q)/4
        f1 = (q-1/q)/4
        f2 = (q+1/q)/4
        assert f2-f1*f1/f == F(1, 2)
        assert (f1/f)**2+1/f == 1
    # H14 scalar optimization at Delta=1. The sign of the derivative
    # determines which infinite endpoint can control the energy at zero.
    for i in range(129):
        mean = i/128
        delta = min(mean, 1-mean)
        cap = (sqrt(2*delta)-delta)**2
        for j in range(129):
            p = j/128
            side = (1-p)**2 if mean >= p else p*p
            value = min(p*p, (1-p)**2, side-(mean-p)**2)
            assert value <= cap+1e-15 and cap <= 1/4+1e-15
    return 257, 129*129


if __name__ == "__main__":
    for rank in (1, 2, 3, 4):
        for t in (4, 33, 97, 409):
            for _ in range(20):
                logdet_case(rank, t)
    print("H5 determinant/Kubo identities, exact rational", 320)
    grid = [0., 1e-12, .01, .1, .5, 1., 2., 3., 4., 5., 6., 9., 20., 50., 100.]
    ratios = [pair_weight_case(x, y, r) for x in grid for y in grid
              for r in (1/3, .5, 1., 1.5, 2., 3.)]
    print("H6 pair weights", len(ratios), "max ratio", max(ratios))
    for _ in range(2000):
        pressure_case()
    print("H12 pressure tests", 2000)
    tests = [heat_test(t, a, g) for a in (.1, .2, .3)
             for g in ([0], [0, 0, 0], [0, 1, 4, 7], [0, .01, .3, 2, 3, 8])
             for t in (500, 1000, 2000, 4000, 8000)]
    print("H1 heat tests", len(tests), "last", tests[-1])
    print("phase tests, exact profile bounds", phase_test())
    print("H13 equality, H14 optimized inequalities", profile_energy_test())
    spike = [spike_integral(t) for t in (5000, 20000, 80000, 320000, 1280000)]
    expected = pi/(3*sqrt(3))
    assert abs(spike[-1]-expected) < 1e-5
    assert all(abs(x-expected)>3*abs(y-expected) for x, y in zip(spike, spike[1:]))
    print("normalized spike integrals", spike, "limit", expected)
