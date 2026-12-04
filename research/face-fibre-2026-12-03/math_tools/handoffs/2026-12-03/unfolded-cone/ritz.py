"""Independent rational tests of the product bound, including a rank edge.
Run without optimization. No external packages and no writes.
"""
from fractions import Fraction as Q
from math import prod, comb
from random import Random
if not __debug__:raise ValueError('enable assertions')
def det(a):
    a=[row[:] for row in a]
    result=1
    for k in range(len(a)):
        c=a[k][k]
        if not c:return Q(0)
        result*=c
        for i in range(k+1,len(a)):
            r=a[i][k]/c
            for j in range(k+1,len(a)):
                a[i][j]-=r*a[k][j]
    return result
def test():
    rng=Random(2803)
    checks=0
    for n in range(1,7):
        d=n-1
        for a in (1,2,4):
            for b in (1,2,5):
                for t in (Q(1,19),Q(4,5),Q(1,2)):
                    s=[Q(k,25) for k in sorted(rng.sample(range(1,25),n+3))]
                    mu=[Q(rng.randint(1,9),11) for _ in s]
                    def w(z,m):return sum(z**(m-1-j)*t**j for j in range(m))
                    e0=[v/w(z,a) for v,z in zip(mu,s)]
                    e=[v*w(z,b) for v,z in zip(e0,s)]
                    def mats(law):
                        m=[sum(p*z**(a*j) for z,p in zip(s,law)) for j in range(2*n+1)]
                        def delta(offset,dim):
                            return det([[m[i+j+offset] for j in range(dim)] for i in range(dim)])
                        vol=delta(0,n)
                        return (delta(1,n)/vol,delta(2,n)/vol,delta(0,n+1)/(vol*m[0]))
                    c0,c2,c3=mats(e0)
                    ce=mats(e)[0]
                    cm=mats(mu)[2]
                    assert 1>ce>=c0>=c2>=c3>=t**(a-1)*cm/a>0
                    assert a!=1 or c3==cm
                    assert b!=1 or ce==c0
                    # Independent root-product and coefficient-norm test.
                    roots=s[:d]
                    p=[Q(1)]
                    for r in roots:p=[x-r*y for x,y in zip([0]+p,p+[0])]
                    assert 4*sum(x*x for x in p)>=3*prod(1+r/2 for r in roots)**2>=3*abs(sum(x*(-1)**j for j,x in enumerate(p)))
                    assert abs(p[0])==prod(roots)
                    assert sum(x*x for x in p)<=comb(2*d,d)<=4**d
                    checks+=1
    # One nonzero node gives a zero monic norm after the support is exhausted.
    # Without a fixed first time index of zero, the contact functional can vanish.
    assert det([[Q(1),Q(1,2)],[Q(1,2),Q(1,4)]])==0

    return checks
if __name__=='__main__':print(test(),'exact determinant chains checked')
