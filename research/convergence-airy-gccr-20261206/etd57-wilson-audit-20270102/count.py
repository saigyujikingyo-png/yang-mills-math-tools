"""CN finite controls. Rational polynomials, transfer rotation and integer tilings."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, lcm, prod


def mul(a, b):
    out = [Q(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def evaluate(a, x):
    s = Q(0)
    for c in reversed(a):
        s = x*s+c
    return s


def integral(r, ell):
    # sin(r asin(z))/(rz) by the binomial theorem, ascending powers
    a = [Q(0)]*r
    for i in range(1, r+1, 2):
        for j in range((r-i)//2+1):
            a[i-1+2*j] += Q((-1)**((i-1)//2+j)*comb(r,i)*comb((r-i)//2,j),r)
    assert a[0] == 1 and sum(map(abs, a)) <= 4**r
    b = [Q(1)]
    for _ in range(2*ell):
        b = mul(b, a)
    f = [Q(0)]+[c/(i+1) for i,c in enumerate(b)]
    total = 2*evaluate(f, Q(1))
    assert total >= Q(1, 4*r*ell)
    return f, total


def filters():
    for r, ell in [(9,2), (13,3), (19,4)]:
        f, total = integral(r, ell)
        previous = Q(-1)
        for i in range(101):
            x = Q(i, 100)
            z = x-Q(1, 2)
            g = Q(1,2)+evaluate(f, z)/total
            assert previous <= g <= 1
            previous = g
            if abs(z) >= Q(2,r):
                assert min(g,1-g) <= 8*r*ell*Q(1,4)**ell
            j = sum(comb(12,k)*x**k*(1-x)**(12-k) for k in range(3,13))
            assert 0 <= g*j <= min(1,2**12*x**3)
    # Chebyshev recursion for the separate spectral edge test.
    for h in (Q(1,10), Q(1,3), Q(3,4)):
        a, b = [Q(1)], [Q(-1),2/h]
        for i in range(1, 13):
            assert sum(map(abs,b)) <= (4/h+3)**i
            assert evaluate(b,h) == 1 and evaluate(b,(1+h)/2)>1
            for k in range(11):
                assert abs(evaluate(b,h*k/10)) <= 1
            c = mul([-2,4/h], b)
            for k,x in enumerate(a):
                c[k] -= x
            a,b = b,c


def rotation():
    # Four species of periodic two-state chains. Work with Z ratios before log.
    u = Q(1, 2)
    def z(edges):
        return prod((1+u**a)**(prod(edges)//a) for a in edges)
    def heat(t, L):
        return (1+u**t)**prod(L)
    for a,b,c,d in [(2,3,2,4), (4,4,3,2), (5,3,4,3)]:
        def raw(k):
            return z([k,a+b,c,d])/(z([k,a,c,d])*z([k,b,c,d]))
        def rel(k):
            return heat(k,[a+b,c,d])/(heat(k,[a,c,d])*heat(k,[b,c,d]))
        K = a+b
        for k in range(2,K+1):
            M = [k,c,d]
            assert raw(k) == heat(a+b,M)/(heat(a,M)*heat(b,M))
            assert rel(k)**K == raw(k)**K*(rel(K)/raw(K))**k
    # A non-factorizing positive-transfer control Z=sum d^edge.
    # In the time direction it has a vacuum d and sum d^space copies of 1.
    for a,b,c,d in [(3,5,2,4), (4,3,3,2)]:
        L,A,B = [a+b,c,d],[a,c,d],[b,c,d]
        def heat(t,L):
            return 1+Q(sum(2**i for i in L),2**t)
        def rel(t):
            return heat(t,L)/(heat(t,A)*heat(t,B))
        def rot(t):
            M = [t,c,d]
            return heat(a+b,M)/(heat(a,M)*heat(b,M))
        K = a+b
        assert rel(K) != rot(K)
        for k in range(2,K):
            assert rel(k)**K == rot(k)**K*(rel(K)/rot(K))**k


def tiling(target, B):
    @lru_cache(None)
    def count(shape):
        if shape == target:
            return 1
        i = shape.index(max(shape))
        m,r = divmod(shape[i],target[i])
        assert not r and m >= 2
        a = m//2*target[i]
        assert 3*a >= shape[i]
        return sum(count(shape[:i]+(s,)+shape[i+1:]) for s in (a,shape[i]-a))
    assert count((B,)*3)*prod(target) == B**3


def main():
    rotation()
    filters()
    shapes = [(8,9,11), (7,13,12), (9,9,9), (11,15,17), (31,32,40)]
    for x,y in zip(shapes,shapes[1:]):
        B = lcm(*x,*y)
        tiling(x,B)
        tiling(y,B)
    # Exact excitation multiplicities in the independent-chain control.
    for va in range(1,17):
        for vb in range(1,17):
            for q in range(5):
                assert comb(va+vb,q) == sum(comb(va,k)*comb(vb,q-k) for k in range(q+1))
    print("CN: two rotation models, 303 filter points, 36 Chebyshev polynomials, 8 tilings, 1280 counts")


if __name__ == "__main__":
    main()
