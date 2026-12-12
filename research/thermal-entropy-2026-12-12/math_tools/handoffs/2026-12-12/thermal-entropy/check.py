"""Finite checks for the thermal entropy theorem and the soft spin control."""
from fractions import Fraction as Q
from itertools import product
from math import comb, gcd
from functools import reduce


def integer_holder():
    """Raise the complete two-ended Holder comparison to an integer power."""
    cases = 0
    sign_failures = 0
    examples = [
        (Q(1), Q(4, 5), Q(1, 5)),
        (Q(1), Q(99, 100), Q(2, 5), Q(1, 10)),
        (Q(1), Q(3, 4), Q(3, 4), Q(7, 10)),
    ]
    for spectrum in examples:
        def tr(t):
            return sum(x**t for x in spectrum)
        for R in (28, 36, 48):
            w, s = 2, 2
            r = R - 2*w
            for t in (4, 6, 8, R//2):
                lam, nu = Q(s,t), Q(2*s,r-t)
                assert lam + nu <= 1 and nu <= 3*lam
                h = t*(r-t) // gcd(t, r-t)
                a, b = int(lam*h), int(nu*h)
                assert a*t == s*h and b*(r-t) == 2*s*h
                for reverse in (False, True):
                    pairs = [(x,y) for i,x in enumerate(spectrum)
                             for j,y in enumerate(spectrum)
                             if i != j and (reverse or i < j)]
                    for kind in (0,1,2):
                        if kind == 1:
                            pairs = [p[::-1] for p in pairs]
                        if kind == 2:
                            pairs = [(min(spectrum), Q(1))]
                        count = len(pairs)
                        cc = [x**r/tr(R)/count for x,y in pairs]
                        total = sum(cc)
                        moved = sum(z*(y/x)**s for z,(x,y) in zip(cc,pairs))
                        damped = sum(z*(x*y)**t for z,(x,y) in zip(cc,pairs))
                        end = sum(z/x**(r-t) for z,(x,y) in zip(cc,pairs))
                        assert total <= 1 and end <= tr(t)/tr(R)
                        assert damped <= max(cc)*(tr(t)**2-1)
                        assert moved**h <= damped**a * end**b * total**(h-a-b)
                        assert moved**h <= (max(cc)*(tr(t)**2-1))**a * tr(t)**b
                        if moved**h > damped**a * total**(h-a):
                            sign_failures += 1
                        cases += 1
    assert sign_failures > 0
    return cases, sign_failures


def hard_ring(L, n, ratio):
    """Direct weighted one-dimensional periodic sums, exp(-2 b)=ratio."""
    def ring(m,u):
        return (1+u)**m + (1-u)**m
    return ring(n,ratio**(L**3))*ring(L,ratio**(n*L**2))**3/8


def full_cosets():
    """Four-dimensional 2^4 cell counting oriented periodic copies of each face."""
    # The two-site directions double the nearest-neighbor edge. All formulas
    # here use the same multiplicities, including the oriented face count.
    sides = [1,2,4,8]
    bonds = [(x,x^u) for x in range(16) for u in sides]
    faces = [(x,x^u,x^v,x^u^v) for x in range(16) for u in sides
             for v in sides if u<v]
    # Each 2-by-2 plaquette has four anchors. Retain one copy for its syndrome.
    unique = sorted(set(tuple(sorted(row)) for row in faces))
    bits = [sum(1 << i for i in row) for row in unique]
    edges = list(set((1<<x) | (1<<y) for x,y in bonds))
    assert (len(edges),len(unique),len(faces)) == (32,24,96)
    weights, counts = {}, {}
    for a in range(65536):
        bad = sum(((a & b).bit_count() & 1)<<i for i,b in enumerate(bits))
        diff = sum((a & b).bit_count() & 1 for b in edges)
        weights[bad] = weights.get(bad,0) + 2**(64-2*diff)
        counts[bad] = counts.get(bad,0) + 1
    assert set(counts.values()) == {32} and len(weights) == 2048
    assert max(weights.values()) == weights[0]
    assert Q(weights[0],2**64) == hard_ring(2,2,Q(1,2))
    zeta = Q(1,64)
    soft = sum(v*zeta**(4*k.bit_count()) for k,v in weights.items())
    assert weights[0] < soft <= weights[0]*(1+zeta)**96
    return sum(counts.values()), len(counts)


def circular_terms():
    tested = 0
    for L in (3,4,7):
        for n in (3,4,5,7):
            for b in (Q(2,3),Q(5,6),Q(99,100)):
                # b is exp(-2*kappa/L^3) and y=tanh kappa.
                p = b**(L**3)
                y = (1-p)/(1+p)
                z = b**(n*L**2)
                q = (1-z)/(1+z)
                U = (1+y**n)*(1+z)**(3*L)*((1+q**L)/2)**3
                assert U == hard_ring(L,n,b)/(1+p)**n
                assert 1 <= U <= 2**(3*L+1)
                tested += 1
    return tested


def spectrum():
    coef = [Q((-1)**j * comb(6,j),64) for j in range(7)]
    def b(y):
        return sum(u*v*y**abs(i-j) for i,u in enumerate(coef)
                   for j,v in enumerate(coef))
    for j in range(1,17):
        y = Q(j,j+1)
        probs = (Q((1+y)/2), Q((1-y)/2))
        by_paths = 0
        for flips in product(range(2),repeat=6):
            prob = 1
            sign = 1
            value = coef[0]
            for k,flip in enumerate(flips):
                prob *= probs[flip]
                sign *= (-1)**flip
                value += sign*coef[k+1]
            by_paths += prob*value**2
        assert by_paths == b(y) and 0 < by_paths <= 1
        s = 3
        power = (y**(s+2)-2*y**(s+3)+y**(s+4))/4
        assert power == y**s*y**2*(1-y)**2/4
        assert Q(1,j+1)==1-y
    return 16*64


def integer_volume_budget():
    # Integer exponents alone, including the k=1 matching point.
    checks = 0
    for c in (1,2,8):
        gamma = Q(1,1024*c)
        for R in (4,512,1024,4096,65536,2**30):
            for m in range(40):
                X=R*Q(7,8)**m
                if gamma*X >= 1:
                    k=1
                    while 2*k <= gamma*X:
                        k*=2
                    assert gamma*X/2 < k <= R//1024 and X/(c*k) >= 2
                else:
                    assert gamma**3 * X**3 < 1
                checks += 1
    return checks


if __name__ == "__main__":
    print("two-ended Holder, failures after dropping the high initial end", integer_holder())
    print("soft cells and exact coset counts", full_cosets())
    print("ring normalizations", circular_terms())
    print("positive-weight difference paths", spectrum())
    print("dyadic budgets", integer_volume_budget())
