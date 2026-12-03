"""Rational Wilson one-step, four-pin and two-arm inequalities."""
from fractions import Fraction as F
from math import factorial
import json
from itertools import product
from .shear_column_field import UNIT, haar, ratio_bounds


A, B, OFFSET = F(".0315"), F(".0009"), F(1, 400)
CAP = A*A/(4*B)


def down(x, d=12):
    t = int(x*10**d)
    assert x > 0
    return str(t//10**d)+"."+str(t%10**d).zfill(d)


def q_range(beta):
    lo, hi = haar(4*beta**2)
    return F(lo-UNIT, lo+UNIT), F(hi-UNIT, hi+UNIT)


def radial(beta):
    """Bound the increment by a concave function of the squared staple length."""
    q, _ = q_range(beta)
    count = intervals = 0
    l = F(1, 20)
    # Width adapted to the slack at the origin.
    while l < 4:
        u = min(F(4), l+F(int(l*4096/200), 4096))
        rhs = (1-q+A*(u*u-OFFSET)-B*l**4)/2
        bb = beta*l
        stack = [(F(0), min(F(1), l/2), 0)]
        while stack:
            x, y, depth = stack.pop()
            num = haar(bb*bb+4*beta*beta-4*beta*bb*x)[1]
            den = haar((bb-2*beta*y)**2)[0]
            if den*rhs.denominator >= rhs.numerator*(num+den):
                count += 1
            else:
                assert depth < 32, (l, x, y, beta)
                z = (x+y)/2
                stack.extend([(x, z, depth+1), (z, y, depth+1)])
        intervals += 1
        l = u
    return intervals, count


def private(beta, g, p):
    # A transported counter-colour heat bath has field length R and
    # dot with the known central link at least (R^2-24)/(2R).
    previous = F(0)
    n = 1024
    for i in range(6*n):
        l = F(i, n)
        v = ratio_bounds(beta*(l+F(1, n)))[1]
        d = max(F(-1), (l*l-24)/(2*l)) if l else F(-1)
        assert 1-v*v+p*d*(v if d <= 0 else previous) >= g, (beta, i)
        previous = ratio_bounds(beta*(l+F(1, n)))[0] if l >= 4 else F(0)
    return 6*n


def expected(g, p, q, theta):
    # Conditional X=|sum of four pins|², a fixed number of original links.
    assert q > 2*theta*CAP
    b = B+theta*A*A/q
    cutoff = F(13, 5)
    tail = (1-theta*CAP/q)*((A-16*B)*cutoff-A*OFFSET)
    best = tail
    for i in range(1700):
        l, u = F(i, 1000), F(i+1, 1000)
        for v in (4*g-p*u, cutoff):
            assert v > 0
            mu4 = (v+u*u)**2+F(4, 3)*v*(1+u)**2+F(2, 3)*v*v
            val = A*(v+l*l-OFFSET)-b*mu4
            best = min(best, val)
    assert best > 0
    return F(down(best))


def compute(beta, g, p):
    lo, q = q_range(beta)
    s = (1-q*q)*F(UNIT, haar(beta*beta)[1])**2
    s2 = 1-q*q*(1-s)
    z = s+s2
    extra = s*(1-s)+s2*(1-s2)
    r = q**4
    c = (1-r)/(1+r)
    b, h = c*r, 1-c
    assert r <= F(1, 2)
    # Use the rational upper q as a common reference throughout.
    raw = expected(g,p,q,0)
    e = expected(g,p,q,F(1, 2))
    a = expected(g,p,q,1-r/2)
    ans = dict(beta=str(float(beta)), pin_cap=down(CAP), step_retention=down(s),
               third_retention=down(s2), raw=down(raw), energy_pin=down(e),
               bridge_pin=down(a), four_B=down(1-q*q+q**3*e*z),
               four_T=down(q*q*(1-q*q)+q**3*e*extra),
               bridge_B=down(c+2*h*b*a*z/q),
               bridge_T=down(c*h+2*h*b*a*extra/q))
    # For s=1-rho², the alternating-time cap drops below 1/4
    # if (1-s)^k < ((e-2)/(e+2))².
    el = sum(F(1, factorial(i)) for i in range(24))
    for k in range(1, 200):
        if (1-s)**k < ((el-2)/(el+2))**2:
            ans["high_order_sufficient"] = k
            break
    return ans


def algebra(beta):
    q = q_range(beta)[1]
    r = q**4
    c = (1-r)/(1+r)
    h, b = 1-c, c*r
    count = 0
    for x in product((F(0), F(1, 32), F(1, 8), CAP/q), repeat=4):
        z = [x[i]+x[i+1]-x[i]*x[i+1] for i in (0, 2)]
        for i, zi in enumerate(z):
            assert zi >= sum(v-v*v/2 for v in x[2*i:2*i+2])
        w = sum(z)
        bonus = h*b*sum(v-(1-r/2)*v*v for v in x)
        assert 0 <= bonus <= b*w
        assert 1-(h-b*w/2)**2 >= c+c*h+bonus
        count += 1
    x = F(1, 100)
    assert q**4*x < q**2*(x-x*x/2)
    return count


if __name__ == "__main__":
    results = []
    for beta, g, p in [(F("2.299188"), F(".242"), F(".052")),
                       (F("2.510363"), F(".2235"), F(".048"))]:
        row = compute(beta,g,p)
        row["radial"] = radial(beta)
        row["private"] = private(beta,g,p)
        row["arm_checks"] = algebra(beta)
        results.append(row)
    print(json.dumps(results, indent=2))
