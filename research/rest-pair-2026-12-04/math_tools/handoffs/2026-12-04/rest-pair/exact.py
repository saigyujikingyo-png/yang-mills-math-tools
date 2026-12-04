"""Rational finite-circle, normalization and truncated Bessel checks."""
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial, prod
from sympy import Matrix, diag

def finite_circle():
    tests=0; wrongly_factored=None
    for k in [Matrix([[4,1],[1,5]]),Matrix([[6,2,1],[2,5,1],[1,1,4]])]:
        n=k.rows;ids=range(n)
        a=diag(*([1,-2,3][:n]));b=diag(*([-2,1,4][:n]))
        for period in (12,16,20,28):
            kpow=[k**j for j in range(period+1)]
            norm=kpow[period].trace()
            def means(w,l):
                un=kpow[l]*w*kpow[4-l]
                return Matrix(n,n,lambda x,y:un[x,y]/kpow[4][x,y])
            for v,w in ((a,a),(a,b),(b,b)):
                for lag in range(1,7):
                    l,r=lag//2,lag-lag//2
                    left=means(v,4-l);right=means(w,r)
                    result=sum(kpow[4][x,y]*kpow[4][y,z]*kpow[period-8][z,x]
                               *left[x,y]*right[y,z] for x,y,z in product(ids,repeat=3))/norm
                    exact=(v*kpow[lag]*w*kpow[period-lag]).trace()/norm
                    assert result==exact
                    tests+=1
            # A second moment in one open arm must be integrated jointly.
            m=means(a,2);v=means(a*a,2)
            error=sum(kpow[4][x,y]*kpow[period-4][y,x]*(v[x,y]-m[x,y]**2)
                      for x,y in product(ids,repeat=2))/norm
            assert error>0
            if wrongly_factored is None:wrongly_factored=str(error)
    return dict(two_arc_checks=tests,within_arm_error=wrongly_factored)

def series_bounds():
    jmax=16;depth=36;beta=F(2299188,10**6)
    def coeff(r,n):
        return min(F(1),(r/2)**n/factorial(n+1))
    def c(n):return (n+1)*coeff(beta,n) if n>=0 else 0
    def tail(n):
        p=coeff(5*beta,n)**3
        return [p*c(n)*(n+1), p*(c(n-1)+c(n+1))*(n+1)/2,
                p*c(n)*n*n*(n+1)]
    # The dominant ratio bound is below 1/2 from j=17 onwards even if
    # only one of the three outer Bessel factors is used for the decay.
    a=jmax+1
    assert F(5*beta,2*(a+2))**3 * F(beta,2*a)*F((a+2)**4,a**4)<F(1,2)
    tails=[2*t for t in tail(a)]
    def bessel_cf_error(r):
        # Start backward with 0, the true ratio at depth+1 is in [0,1].
        # Bound reciprocal derivatives along the two positive recursions.
        amp=prod(max(F(1),r/(2*(j+1))) for j in range(1,jmax+2))
        return amp*sum(prod((r/(2*(i+1)))**2 for i in range(j,depth+1))
                       for j in range(1,jmax+2))
    outer=bessel_cf_error(5*beta);center=bessel_cf_error(beta)
    assert outer<F(1,10**22) and center<F(1,10**45)
    # Product of at most four coefficients in [0,1], allowing small
    # perturbation. Center coefficients are at most (j+1)*ratio-error.
    transfer=5*outer+center*100
    num=(jmax+3)**5*transfer+max(tails)
    # Normalized denominator >= exp(-2 beta)>1/128. Once the ratio has
    # been differentiated the true transverse coefficient times |p-su|
    # is <=1 by the conditional vector's unit-ball bound.
    path=4*128*num
    assert path<F(1,10**13)
    # Dot products perturb by <= 2e+e^2; shear is difference of volume sums.
    err_rect=2*path+path**2
    # The volume-normalized shear costs <=2 sqrt(V)<30 on both boxes.
    word=30*(err_rect+F(17,16)*2*path)
    moment=2*40*(2*word)+(2*word)**2
    assert moment<F(1,10**9)
    return dict(continued_fraction_outer=float(outer),continued_fraction_center=float(center),
                series_tails=list(map(float,tails)),path=float(path),primitive=float(moment))

def unbiased():
    # Contract a cubic using three different chains; include every orientation.
    values=[(2,1,7),(-3,3,-2),(5,4,6),(6,-2,0),(8,5,3)]
    n=len(values);x,y,z=zip(*values)
    oracle=sum(x[i]*y[j]*z[k] for i,j,k in permutations(range(n),3))
    calc=(sum(x)*sum(y)*sum(z)-sum(a*b for a,b in zip(x,y))*sum(z)
          -sum(a*b for a,b in zip(x,z))*sum(y)-sum(a*b for a,b in zip(y,z))*sum(x)
          +2*sum(a*b*c for a,b,c in values))
    assert calc==oracle
    return F(calc,n*(n-1)*(n-2))
if __name__=="__main__":
    import json
    print(json.dumps(dict(circle=finite_circle(),bessel=series_bounds(),U=str(unbiased())),indent=2))
