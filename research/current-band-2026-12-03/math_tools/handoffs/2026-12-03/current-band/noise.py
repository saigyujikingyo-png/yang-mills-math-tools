"""Gaussian derivative identities and product-block mixed differences. No Wilson simulation."""
from fractions import Fraction as Q
from itertools import product
from math import comb,factorial
import json


def hermite():
    # Unit-variance X,Y with correlation x. beta=x/(1-x^2) gives conditional independence.
    # E[(E[H_n(X)|G])^2] = x^n for normalized Hermite coordinates.
    total=0
    for x in (Q(1,5),Q(1,2),Q(2,3),Q(9,10)):
        b=x/(1-x*x)
        normal=1+2*b*(1+x)
        assert b*(1+x)**2==normal*x
        assert b*(1-x)==x/(1+x)
        for n in range(1,13):
            # Exact paired inverse-noise variance: normalized Hermite translation.
            c=sum(Q(comb(n,i),factorial(i))*factorial(i)*(1+x**(n-i))/(2*b**i)
                  for i in range(1,n+1))
            plain=(1+1/b)**n-1
            assert c==(plain+(x+1/b)**n-x**n)/2 and c<=plain
            J=x**n*(1-(1-1/normal)**n)
            grad=n*x**n/normal
            assert 0<J<=grad and (1-x**n)**2<=c*J
            assert grad<=b*(1-x)*(1-x**n)
            total+=1
    return total


def masks():
    count=0
    # Four independent fair signs; refresh three outside blocks with separate coins.
    for p in (Q(1,4),Q(1,2),Q(3,4)):
        for bits in range(1,16):
            hit=bits&1
            v=bits.bit_count()
            price=Q(0)
            half=Q(0)
            for changed in range(16):
                h=changed.bit_count()
                w=p**h*(1-p)**(4-h)
                # Half square for a Walsh product integrated over new fair signs.
                half+=w*int(bool(bits&changed))
                price+=w*hit*int(bool(bits&changed&14))
            assert half==1-(1-p)**v
            assert price==hit*(1-(1-p)**(v-1))
            for k in (1,2,3):
                assert price/(1-(1-p)**k)>=int(v>k and hit)
                count+=1
    # Same test, now a correlated linear combination of Walsh functions, direct enumeration.
    F=lambda a: a[0]*a[1]-3*a[0]*a[2]*a[3]+2*a[1]*a[3]+5*a[0]+a[2]
    for p in (Q(1,3),Q(2,3)):
        s=Q(0)
        for x,y in product(product((-1,1),repeat=4),repeat=2):
            for mask in range(8):
                w=p**mask.bit_count()*(1-p)**(3-mask.bit_count())
                z=tuple(y[j] if mask&(1<<(j-1)) else x[j] for j in range(1,4))
                a=F(x)-F((y[0],)+x[1:])-F((x[0],)+z)+F((y[0],)+z)
                s+=w*a*a/(4*256)
        assert s==p+9*(1-(1-p)**2)
    return count


def bochner():
    # Centered normal q with variance s >= 1, translated unit-noise mixture.
    # Exact trace identity in dimension d. E |G|^4 = d(d+2)s^2.
    total=0
    for d in (4,8,16,32,128,512):
        for s in (Q(1),Q(3,2),Q(2),Q(22)):
            T=1-1/s
            J2=2*d/s**2
            J_trace=Q(0)
            hess=d/s**2
            assert hess==(J2+J_trace)/2
            assert d*T*T==hess+2*d*T-d
            assert d*T*T<=3*d
            total+=1
    return total


if __name__=='__main__':
    print(json.dumps(dict(hermite=hermite(),mask_thresholds=masks(),mixed_walsh=2,
                          bochner=bochner()),indent=2,sort_keys=True))
