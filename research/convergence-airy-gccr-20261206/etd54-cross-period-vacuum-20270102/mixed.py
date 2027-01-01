"""Finite exact tests of a mixed polymer logarithm. Not a Wilson ensemble."""
from fractions import Fraction as Q
from itertools import product
from math import comb

# If two factors use the same random sign, multiplying their means loses xy.
x, y = Q(1, 3), Q(1, 7)
joint = sum((1 + x*t)*(1 + y*t) for t in (-1,1))/2
assert joint == 1 + x*y and joint != 1
# A ring of edge factors shares the site signs. Only empty and full cycles survive.
for n in range(3, 11):
    t = [x if k % 2 else y for k in range(n)]
    def product_of(seq):
        val = Q(1)
        for el in seq:
            val *= el
        return val
    avg = sum(product_of(1+t[k]*s[k-1]*s[k] for k in range(n))
              for s in product((-1,1), repeat=n)) / 2**n
    assert avg == 1+product_of(t)
# Hard dimers, two colors, fugacities z, 2z. All mixed coefficients via
# the factor binom(d,b)*2**b. Formal log by Z'=log(Z)' Z.
def log_ring(n, stop):
    z = [Q(n*comb(n-k,k), n-k) if 2*k <= n else Q(0)
         for k in range(stop+1)]
    if n <= 10:
        count = [0]*(stop+1)
        for bits in product((0,1), repeat=n):
            if not any(bits[k]*bits[k-1] for k in range(n)):
                count[sum(bits)] += 1
        assert count == z
    g = [Q(0)]
    for k in range(1,stop+1):
        g.append(z[k]-sum((i*g[i]*z[k-i] for i in range(1,k)), Q(0))/k)
    return [v/n for v in g]
tests = 0
for n in range(3, 33):
    a, b = log_ring(n,n), log_ring(2*n+1,n)
    assert a[:n] == b[:n] and a[n] != b[n]
    for degree in range(2,n+1):
        for blue in range(1,degree):
            w = comb(degree,blue)*2**blue
            assert (w*a[degree] == w*b[degree]) == (degree < n)
            tests += 1
# Periodic gauge-gradient Hessian row sum. Test the mixed moment at a seam
# and check that endpoint-folding a genuinely winding term loses its lift.
for n in (13, 18, 35):
    for start in range(n):
        for f in [(1,-1),(1,-2,1),(2,1,-8,5)]:
            assert sum(f)==0
            d=[(start+i)%n for i in range(len(f))]
            q=-sum(Q(f[i]*f[j],2)*min(abs(u-v),n-abs(u-v))**2
                   for i,u in enumerate(d) for j,v in enumerate(d))
            assert q==sum(i*a for i,a in enumerate(f))**2
    assert min((n+1)%n,n-(n+1)%n)**2 != (n+1)**2
print("shared tag",joint,"rings",8,"mixed coefficient checks",tests,
      "first log mismatch at circumference; seam moments passed")
