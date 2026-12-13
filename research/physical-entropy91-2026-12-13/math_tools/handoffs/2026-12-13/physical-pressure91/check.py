#!/usr/bin/env python3
"""Exact rational certificates for the pressure tests and the joint comparison."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from collections import Counter


def log_bounds(x, n=50):
    """Intervals for log(x) by the positive atanh series."""
    x = Q(x)
    assert x > 0
    if x < 1:
        lo, hi = log_bounds(1 / x, n)
        return -hi, -lo
    z = (x - 1) / (x + 1)
    lo = sum(2 * z**(2*j + 1) / (2*j+1) for j in range(n))
    return lo, lo + 2*z**(2*n + 1) / ((2*n+1)*(1-z*z))


@lru_cache(None)
def exp_bounds(x):
    """Enclose exp(x) using 1/64 argument and directed rational rounding."""
    x = Q(x)
    if x == 0:
        return Q(1), Q(1)
    if x < 0:
        lo, hi = exp_bounds(-x)
        return 1/hi, 1/lo
    z = x / 64
    assert 0 <= z <= 1
    y = Q(1)
    for j in range(20, 0, -1):
        y = 1 + y * z / j
    err = 3 * z**21 / factorial(21)
    gran = 10**25
    lo = Q(y*gran//1, gran)
    hi = Q((y+err)*gran//1 + 1, gran)
    for _ in range(6):
        lo = Q(lo*lo*gran//1, gran)
        hi = Q(hi*hi*gran//1 + 1, gran)
    return lo, hi


def loexp(x):
    return exp_bounds(Q(x))[0]


def hiexp(x):
    return exp_bounds(Q(x))[1]


def elementary_checks():
    D = Q(15, 4) - log_bounds(2)[1]
    assert D > Q("3.05685") and D*17/113 > Q("0.45988")
    q = Q(6, 5)
    w = 1/q
    assert 3*log_bounds(q, 4)[0] - 2*(q-w) + (q*q-w*w)/4 > Q("0.00002022")
    u = Q(51, 2)
    theta = (Q(1, 6)+2/(u*(Q(23, 108)*u-2)))/(Q(22, 25)-1/u)
    top = (Q(23,108)-2/u)*hiexp(u/6)
    assert 0 < theta < 1
    assert (1-theta)*top < Q("7.31")
    assert theta*top*u/loexp(Q(22, 25)*u) < Q("1e-8")
    assert hiexp(Q(17,4)) < Q("70.106") and loexp(Q(561,25)) > 5560000000
    assert Q("0.18")*hiexp(-2) + Q("0.22") + Q(13,108) < Q("0.366")
    assert Q("0.2") + (Q(5,108)+Q(6,25))*hiexp(Q(10,6)) < 2
    z = Q(3,25)
    assert (z**-3-1)*Q("0.750002")+Q(3,4)*(1-z) < 434
    assert Q("7.8")*Q("0.000002")+Q("1e-8")*435 <= Q("0.00001995")

    q = Q(10,9)
    assert q-1-log_bounds(q)[1] > Q("0.00575")
    z = Q(7,40)
    assert (z**-3-1)*Q("0.7514")+Q(3,4)*(1-z)+Q(3,2)*log_bounds(z)[1] < 138
    u = Q(87,5)
    theta = Q(1,10)/(1-z-1/u)
    top = Q(29,30)*hiexp(u/10)
    rest = (Q(10,27)-Q(1,15))*hiexp(-Q(5,3))-Q(40,27)
    assert (1-theta)*top + rest < Q("3.366")
    assert theta*top*u / loexp((1-z)*u) < Q("7.28e-6")
    assert Q(29,30)*hiexp(Q(3,2)) + rest < 3
    assert Q("3.37")*Q("0.0014")+Q("7.3e-6")*138 < Q("0.005726")
    print("BALANCE, DUAL, ENTROPY: rational bounds passed")


a = Q(7,4)
b = Q(5,6)
c = Q(3,8)
lam = Q(109,10)
gamma = Q(9,16)
eta = Q(1,40)
delta = a - 1 - gamma
left = Q(77,10)
right = Q(113,10)
z0 = Q(93247,10000)
z1 = Q(93248,10000)
peak = Q("0.000184")


def D_bounds(x):
    l, h = log_bounds(x)
    return x-1-h, x-1-l


def check_constants():
    d = D_bounds(a)[0] - lam*gamma*D_bounds(b)[1] - eta*D_bounds(c)[1]
    assert d > Q("0.0855") > 7*Q("0.0122")
    assert left/b < z0 < z1 < b*right
    assert a*(1-hiexp(-(a-1)*z0)) - delta*z0 > 0
    assert a*(1-loexp(-(a-1)*z1)) - delta*z1 < 0
    assert delta*z0 >= 1+gamma
    assert lam*(hiexp(-a*z0)+(delta*z1-1-gamma)*hiexp(-z0)) <= peak
    assert lam*loexp((1-b)*24/a) > 1+lam+(1+lam*(1-b))*24/a
    assert lam*(1-b)*loexp((1-b)*24/a) > 1+lam*(1-b)
    assert a/3*(1+lam*(1-b))+lam*((1+gamma)/24+b*delta/3)+lam*delta*b < 6
    assert eta*(c/3-Q(1,24)) == Q(1,480)
    assert loexp((b-c)*24)>2880
    assert a+lam*(a-b)-lam*gamma*b-eta*c>0
    print("JOINT: scalar lower bound > 0.0855; lower improvement", float(d/7))


def pieces(h, regime):
    """Each entry is (A,B,r) for (A+B*u)*exp(r*u) in exp(u)*K - 7*u."""
    d = 1 + lam*(1-b)
    terms = [
        (1+lam, d*h, 1-h),
        (-lam, 0, 1-b*h),
        (-eta, -eta/c, 1-1/c),
        (-1-lam, a*d/3, 1-a),
        (lam*(1+gamma), lam*b*delta/3, 1-b),
        (eta, -eta*c/3, 1-c),
        (0, -Q(4,3)*(a+lam*(a-b)-lam*gamma*b-eta*c)-7, 0),
    ]
    if regime == 1:
        terms.append((peak, 0, 1))
    else:
        z = 1/b if regime == 0 else b
        terms.extend([
            (lam, 0, 1-a*z),
            (-lam*(1+gamma), lam*delta*z, 1-z),
        ])
    return [(Q(A),Q(B),Q(r)) for A,B,r in terms]


def upper(terms, u, deriv=False):
    ans = 0
    for A,B,r in terms:
        coeff = B+r*(A+B*u) if deriv else A+B*u
        l,h = exp_bounds(r*u)
        ans += coeff*(h if coeff>=0 else l)
    return ans


def sup_second(terms, x, y):
    total = Q(0)
    for A,B,r in terms:
        k = max(abs(2*r*B+r*r*(A+B*t)) for t in (x,y))
        total += k*hiexp(max(r*x,r*y))
    return total


def certify(terms, x, y, stats, depth=0):
    assert x<y and depth<=25
    m = sup_second(terms, x, y)
    if x == 0:
        if upper(terms,x) <= 0 and upper(terms,x,True)+m*y<=0:
            stats[depth] += 1
            return
    elif max(upper(terms,x),upper(terms,y)) + (y-x)**2*m/8 <= 0:
        stats[depth] += 1
        return
    mid=(x+y)/2
    certify(terms,x,mid,stats,depth+1)
    certify(terms,mid,y,stats,depth+1)


def joint_check():
    check_constants()
    for h in (1/a, a):
        stats = Counter()
        for j,(x,y) in enumerate(((Q(0),left),(left,right),(right,Q(24)))):
            certify(pieces(h,j),x,y,stats)
        print("JOINT: v/u",h,"certified [0,24] on",sum(stats.values()),
              "intervals, deepest bisection",max(stats))



def strip_check():
    assert loexp(-4)>0 and loexp(Q(27,25))<3-2*hiexp(-4)
    assert hiexp(Q(27,25))<3-2*hiexp(-4)
    assert Q(8,27)-Q('0.01568') > Q(1,4)
    assert (4*32001)**2*(10**5)**3 < 10**26
    assert Q(8,27)-Q(640,4320)-Q(3840*4320,20000**2)>Q(1,10)
    assert 10*32*4320*20000 < 3*10**10
    assert (3*10**10)**2 < 16000**5
    assert Q(22,7)**2 < 10
    # For 0<=v<=pi/3 the Taylor lower bound gives v/sin v-1<=v^2/4.
    assert Q(22,21)**2 < 2
    print("KINETIC, STRIP: rational constants passed")


def z2_check():
    from itertools import combinations, product
    from math import prod
    # Solve d1 a = all-ones over GF(2), retaining a parity bit.
    for sides in ((48,3,3,3),(6,6,6,6)):
        V=prod(sides)
        table={}
        odd=False
        sheet=size=0
        def edge(x,i):
            k=0
            for a,n in zip(x,sides):
                k=k*n+a
            return 1<<(4*k+i+1)
        def shift(x,i):
            y=list(x)
            y[i]=(y[i]+1)%sides[i]
            return tuple(y)
        for x in product(*(range(n) for n in sides)):
            for i,j in combinations(range(4),2):
                val=edge(x,i)^edge(x,j)^edge(shift(x,i),j)^edge(shift(x,j),i)^1
                if x[0]==x[3]==0 and (i,j)==(1,2):
                    sheet^=val
                    size+=1
                while val>1:
                    k=val.bit_length()
                    if k not in table:
                        table[k]=val
                        break
                    val^=table[k]
                if val==1:
                    odd=True
        assert len(table)==3*V-3
        assert size==sides[1]*sides[2] and sheet==size%2
        assert odd==bool(sheet)
        print("SIGN",sides,"boundary rank",len(table),"odd cycle",odd)


if __name__ == "__main__":
    assert __debug__
    elementary_checks()
    joint_check()
    strip_check()
    z2_check()
