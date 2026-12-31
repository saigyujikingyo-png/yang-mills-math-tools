"""Exact finite checks for the filters and the sign consequences. No lattice simulation."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import comb, factorial

def mul(p,q):
    h=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            h[i+j]+=x*y
    return h

def val(f,x):
    z=0
    for c in reversed(f):
        z=z*x+c
    return z

def rising(a,n):
    r=1
    for j in range(n):
        r*=a+j
    return r

def proof():
    filters=terms=marks=0
    for b in range(2,12):
        t=F(1,b*b)
        p=[1]
        for j in range(1,15):
            p=mul(p,[1-t,2*t,-t])
            assert val(p,1)==1
            for k in range(16):
                z=F(k*b,15)
                assert 0<=val(p,z)==(1-t*(1-z)**2)**j<=1
                r=F(k,60)
                assert val(list(map(abs,p)),r)<=(1-t*(1-2*r-r*r))**j<=(1-7*t/16)**j
                filters+=1
    for d in range(1,5):
        for xs in combinations_with_replacement([F(-1),F(-1,2),F(0),F(1,3),F(2,3),F(1)],d):
            powers=[sum(x**k for x in xs) for k in range(10)]
            for a in [F(1,5),F(1,2),F(1),F(7,3)]:
                out=[F(1)]
                for x in xs:
                    out=mul(out,[x**j*rising(a,j)/factorial(j) for j in range(10)])[:10]
                for n in range(1,10):
                    assert n*out[n]==a*sum(out[n-j]*powers[j] for j in range(1,n+1))
                    if min(powers[:n+1])>=0:
                        assert out[n]>=0
                    if all(x==1 for x in xs):
                        assert out[n]==rising(a*d,n)/factorial(n)
                    terms+=1
    for d in range(1,7):
        for c in product(range(3),repeat=d):
            if not any(c):
                continue
            # autocorrelations give nonnegative trig polynomials
            def m(i):
                return sum(c[k]*c[k+i] for k in range(d-i))
            for i in range(1,d+1):
                j=1
                while m(i*j)>0:
                    j+=1
                assert 0<=m(i)<m(0)
                assert m(0)<=j*j*(m(0)-m(i))
                marks+=1
    # pi in (3,22/7): Taylor upper bound for exp(pi/10)
    x=F(11,35)
    assert 1/F(1+12)+1/(1-x)<2
    # exp(.3*pi) > 2, and exp(7/5)>2 sqrt(3)
    assert 1+F(9,10)+F(9,10)**2/2>2
    assert sum(F(7,5)**j/factorial(j) for j in range(6))**2>12
    print('filter nodes',filters,'fractional coefficient tests',terms,'edge multiplicities',marks)
if __name__ == '__main__':
    proof()
