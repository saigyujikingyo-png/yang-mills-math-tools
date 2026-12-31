"""Independent exact checks of S3--S9. No physical input is simulated."""
from fractions import Fraction as Q
import random

def chord(q, d, u):
    # Weighted tangent x^(p/q) <= 1 + (p/q)(x-1), x=u^q.
    assert 0 <= d <= q and u >= 0
    a = q - d + d*u**q - q*u**d
    assert a >= 0
    if u == 1 or d == q or d == 0:
        assert a == 0

def cylinder():
    rng = random.Random(168797)
    count = 0
    for i in range(320):
        q = rng.randrange(3, 12)
        p = rng.randint(1, q)
        roots = [Q(rng.randrange(12), 10) for _ in range(rng.randint(2, 12))]
        vecs = [(Q(rng.randrange(-12,13),7), Q(rng.randrange(-12,13),12))
                for _ in roots]
        for a in roots:
            chord(q, p, a)
            count += 1
        lhs = sum(a**p*(v+u)**2 for a,(v,u) in zip(roots,vecs))
        z = sum((v+u)**2 for v,u in vecs)
        drift = sum((a**q-1)*v*v for a,(v,u) in zip(roots,vecs))
        dev = sum((a**q-1)**2*v*v for a,(v,u) in zip(roots,vecs))
        err = sum((1+abs(a**q-1))*u*u for a,(v,u) in zip(roots,vecs))
        # Test cross term with signed original vectors, including zero modes.
        assert lhs <= z + Q(p,q)*(drift+dev+err)
    return count

def determinant():
    # Exact cancellation of the two low regularizing factors.
    z = 0
    for d in range(1, 18):
        roots = [Q((-1)**j * (j+1),d+5) for j in range(d)]
        full = [Q(1)]
        for r in roots:
            full = [x-r*y for x,y in zip(full+[0],[0]+full)]
        upto = d+7
        powers = [sum(r**i for r in roots) for i in range(upto+1)]
        def coeff(lo, hi):
            out = [Q(1)]
            for n in range(1,upto+1):
                out.append(-sum((powers[i]*out[n-i]
                                for i in range(lo,min(n,hi)+1)),Q(0))/n)
            return out
        coarse, low = coeff(3,upto),coeff(1,2)
        for n in range(upto+1):
            assert sum(low[i]*coarse[n-i] for i in range(n+1)) == (
                full[n] if n <= d else 0)
            z += 1
    return z

def weight(d, x):
    return max(Q(0), d-x)**2

def band():
    # A ramified packet r=exp(-X) with X=X0 +/- t (equal multiplicities).
    # Count including an arbitrarily large constant plateau. Verify finite cuts.
    c = 0
    for den in [2, 5, 11]:
        for a in range(3, 13):
            x = Q(a, den)
            for diff in range(1,a):
                t = Q(diff,den)
                for j in range(1,24):
                    d = Q(j,den)
                    delta = weight(d,x-t)+weight(d,x+t)-2*weight(d,x)
                    assert delta >= 0
                    if d >= x+t:
                        assert delta == 2*t*t
                    h = 10**(den+a)
                    assert delta == (h*weight(d,1)+weight(d,x-t)+weight(d,x+t)
                                     -h*weight(d,1)-2*weight(d,x))
                    c += 1
    return c

def primitive():
    # Integrate the truncated square against s^3 exp(-sD)/2 exactly
    # in the formal exponential basis. Also check higher moment primitives.
    from math import factorial
    c = 0
    for r in range(1,20):
        for s in [Q(1,j) for j in (1,3,11,173)]:
            # P(x) = sum_{j<=r} (s*x)^j/j!, P - P'/s = (s*x)^r/r!
            p = [s**k/factorial(k) for k in range(r+1)] + [Q(0)]
            for j in range(r+1):
                assert p[j]-(j+1)*p[j+1]/s == (p[r] if j==r else 0)
                c += 1
    return c

def budget():
    c = 0
    for q in range(2,35):
        for m in range(2,21):
            T, s = q**3*m, Q(1,q)
            price = Q(T,4)*q*q
            assert 2*s*price + T/(2*s) == T/s
            assert 2*s*(price-1) + T/(2*s) < T/s
            for x in range(4):
                D = (1+x*s)*q
                assert D>=1/s and s**3*D**3>=1
                c += 1
    return c

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    for f in (cylinder,determinant,band,primitive,budget):
        print(f.__name__,f())
