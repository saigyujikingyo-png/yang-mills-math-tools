"""Rational tests of the reflected and ordinary spectral split. No external packages."""
import argparse
import json
from fractions import Fraction as Q
from itertools import product
from random import Random
from math import isqrt


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def decimal(x, up=False, digits=15):
    n = 10 ** digits
    q = -((-x * n).__floor__()) if up else (x*n).__floor__()
    return ('-' if q < 0 else '') + str(abs(q)//n) + '.' + str(abs(q) % n).zfill(digits)


def bracket(x, y):
    return [decimal(x), decimal(y, True)]


def root_unit(x, den, digits=65):
    """Enclose x^(1/den) for 0<=x<=1 by exact integer bisection."""
    require(0 <= x <= 1 and den >= 1, 'root domain')
    m = 1 << digits
    if den == 1:
        return x, x
    if den == 2:
        b = isqrt((x.numerator * (m*m)) // x.denominator)
        return Q(b, m), Q(b+1, m)
    a, b = 0, m
    n = x.numerator * m**den
    while b-a > 1:
        h = (a+b)//2
        if h**den*x.denominator <= n:
            a = h
        else:
            b = h
    return Q(a, m), Q(b, m)


def boundary(m, eps=Q(0), bits=66):
    """Divide (2) by 4^m before bounding each fractional power."""
    m = Q(m)
    require(m >= 2 and 0 <= eps < 1, 'shape')
    c = 1+3*eps
    def sign(a):
        x, y = (1+3*a)/4, (1-a)/4
        if m.denominator == 1:
            return x**int(m)-y**int(m)-(c/4)**(int(m)-1)
        for precision in (bits+32, bits*3+64, bits*6+100):
            l, u = root_unit(x**m.numerator, m.denominator, precision)
            j, k = root_unit(y**m.numerator, m.denominator, precision)
            r, s = root_unit((c/4)**(m.numerator-m.denominator), m.denominator, precision)
            if l-k-s > 0:
                return 1
            if u-j-r < 0:
                return -1
        # Equality can only be asserted by exact algebra. Try neighboring rational points instead.
        return None
    a, b = Q(0), Q(1)
    while b-a > Q(1, 2**bits):
        for weight in (Q(1,2),Q(1,3),Q(2,3)):
            h = a+(b-a)*weight
            val = sign(h)
            if val is not None:
                break
        require(val is not None, "root enclosure precision")
        if val == 0:
            a = b = h
        elif val < 0:
            a = h
        else:
            b = h
    require(sign(a)<=0 and sign(b)>=0,'endpoints')
    if eps == 0:
        require(a<=1/m,'coarse root')
    return a,b,max(c,1+3*a*a)/4,max(c,1+3*b*b)/4


def row(m, eps=Q(0)):
    a,b,l,u = boundary(m,eps)
    return {'m':str(m),'eps':str(eps),'root':bracket(a,b),'upper_constant_interval':bracket(l,u)}


def group_checks():
    from itertools import permutations
    rows = []
    for k in range(4):
        signs = sorted(set(permutations((1,)*(3-k)+(-1,)*k)))
        trip = sum(a*b for a,b,c in signs)
        require(trip==(1 if k in (0,3) else -1),'charge count')
        rows.append([k,len(signs),trip])
    for pair in product((1,-1),repeat=2):
        require(sum((pair[0]**x)*(pair[1]**y) for x,y in product((0,1),repeat=2))
                == (4 if pair==(1,1) else 0),'reflection orthogonality')
    return rows


def grid_checks():
    # Positive distributions with an unrestricted number of singlets and whole triplets.
    rng=Random(870013)
    out={}
    for m in (2,3,4,5,9,20):
        _,_,_,cap=boundary(m)
        good=0
        for sample in range(720):
            single=[rng.randrange(1,17) for _ in range(rng.randrange(1,12))]
            trip=[rng.randrange(1,1+max(single)) for _ in range(rng.randrange(1,5))]
            den=sum(single)+3*sum(trip)
            a=sum(x**m for x in single)-sum(x**m for x in trip)
            if not (0<=a*4**(m-1)<=den**m):
                continue
            pur=Q(sum(x*x for x in single)+3*sum(x*x for x in trip),den**2)
            require(pur<=cap,'purity')
            good+=1
        require(good>0,'empty test')
        out[str(m)]=good
    return out


def report():
    ms=(Q(2),Q(5,2),Q(3),Q(7,2),Q(4),Q(5),Q(9),Q(32),Q(150))
    require(boundary(9)[3] < Q(252816,1000000),'nine')
    l,u=boundary(2)[2:]
    require(64*(1-u)**2 <= 27 <= 64*(1-l)**2,'square')
    return {'charge_traces':group_checks(),'admissible_integer_tables':grid_checks(),
            'exact_limits':[row(m) for m in ms],
            'finite_error':[row(m,Q(1,1000000)) for m in ms[:7]]}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--m',type=Q)
    p.add_argument('--eps',type=Q,default=Q(0))
    a=p.parse_args()
    print(json.dumps(report() if a.m is None else row(a.m,a.eps),sort_keys=True,indent=2))
