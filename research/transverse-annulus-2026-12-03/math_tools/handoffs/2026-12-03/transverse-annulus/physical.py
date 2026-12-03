"""Transverse exact stencil, signed annulus calibration and massless checks."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial, exp, sqrt
import json

WEIGHTS = {1:20, 2:-32, 4:-16, 5:24, 9:4}
BOUND = F(2590712,10**7)


def times(p,q):
    out=defaultdict(int)
    for (i,j),a in p.items():
        for (k,l),b in q.items():
            out[(i+k,j+l)]+=a*b
    return dict(out)


def kernel():
    y={(0,0):4,(1,0):-1,(-1,0):-1,(0,1):-1,(0,-1):-1}
    a,b=dict(y),{v:-s for v,s in y.items()}
    a[(0,0)]-=2
    b[(0,0)]+=6
    p=times(times(y,a),b)
    assert p.pop((0,0))==0 and len(p)==24
    multi=defaultdict(int)
    for (i,j),k in p.items():
        assert k and k==p[(-i,j)]==p[(j,i)]
        multi[i*i+j*j]+=k
    assert multi==WEIGHTS and sum(multi.values())==0
    return p


def signs():
    # For e^(-r*x)(1-r*x), truncate with the desired sign of the next tail.
    # Beyond order 31 the successive absolute ratio is < 1 on the full interval.
    n=32
    w=[F(0)]*(n+1)
    for q,a in WEIGHTS.items():
        k=n if a>0 else n-1
        assert q*BOUND*(k+3) < (k+2)**2
        for i in range(k+1):
            w[i]+=F(a*(-q)**i*(i+1),factorial(i))
    assert not w[0] and w[1]==-96
    # Power coefficients -> degree 31 Bernstein coefficients of the upper polynomial / x.
    v=[sum(w[i+1]*BOUND**i*F(comb(k,i),comb(n-1,i)) for i in range(k+1))
       for k in range(n)]
    assert max(v)<0
    # Beyond 9/5, discard the last two negative terms, normalize by -term(1).
    end=F(9,5)
    low=lambda t:sum(t**i/factorial(i) for i in range(13))
    bound=F(8,5)*(2*end-1)/(end-1)/low(end)+F(4,5)*(4*end-1)/(end-1)/low(3*end)
    assert bound<1
    def lower(x):
        return sum(sum(F(a*(i+1),factorial(i))*(-x*q)**i for i in range(48+(a<0)))
                   for q,a in WEIGHTS.items())
    assert lower(F(1,2))>F(512,100)
    assert lower(F(2590713,10**7))>0
    return dict(max_bernstein=float('%.10g'%max(v)),degree=n-1,lower_excluded_through=str(BOUND),
                positive_at='2590713/10000000',upper_excluded_from=str(end),
                large_argument_bound=float('%.10g'%bound),positive_lower_at_half='128/25')


def zero_row(j):
    # Physical point free massless scalar stress, H(t)=const*t^-10.
    u=F(1,j*j)
    return sum(a*(1-4*q*u)/(1+q*u)**6 for q,a in WEIGHTS.items())


def nulltests():
    rows={j:zero_row(j) for j in range(1,513)}
    assert all(v<0 for j,v in rows.items() if j>=8)
    # Formula for the first two moments at massless H: EY=40/j^2, EY^2=2880/j^4.
    # The finite-spacing fourth-order term costs at most one twelfth of EY^2.
    cert=next(j for j in range(1,40) if 9*72<12*j*j)
    assert cert==8
    # The smooth [2,7] multiplier is bounded above by -14y + (9+14/4)y^2.
    smooth=next(j for j in range(1,40) if F(25,2)*72<14*j*j)
    assert smooth==9
    pos=[j for j,v in rows.items() if v>0]
    assert pos
    return dict(positive_early=pos,negative_for_all_j_at_least=cert,
                smooth_negative_for_all_j_at_least=smooth,
                point_ratio={j:float('%.10g'%rows[j]) for j in [1,2,3,4,5,6,7,8,32,512]})


def calibration():
    # Gamma(2,z), tilt exp(-Y/4) and size bias by Y.
    v=(27-sqrt(57))/24
    b=(27+sqrt(57))/24
    lower=v/(4-v)
    assert .25408501<lower<.25408502
    assert (27-69*F(25408501,10**8))**2 > 57*(1+F(25408501,10**8))**2
    # z=2 gives v=4/3, so the signed smooth test is strictly positive.
    u=F(4,3)
    assert -12*u*u+27*u-14==F(2,3)
    # The unaliased polynomial with endpoints 2,6 is never strictly positive.
    for j in range(1,201):
        u=F(j,50)
        assert -12*u*u+24*u-12==-12*(1-u)**2
    return dict(ward_lower=float('%.11g'%lower),hm2_upper=float('%.11g'%(2*b/(4-b))),
                smooth_positive_at_z2='2/3 after tilt and size bias',alias_control_z2=-12)


def kernels():
    # Numerical integration diagnostics only. The sign certificates above use rational arithmetic.
    from scipy.integrate import quad
    total=0
    err=0.
    for E in [.125,.5,2.]:
        for t in [2.,5.,16.]:
            for a in [.1,1.,2.,7.]:
                h=1.
                d=sqrt(E*E+a/(h*t))
                rhs=E/d*exp(-a/(h*(d+E)))*(1+a/(2*h*t*d*d)+a/(2*h*d))
                # r=log(Z/(2hE)), normalized tilted subordination measure
                def sub(r):
                    Z=2*h*E*exp(r)
                    f=sqrt(E*t/(2*3.141592653589793))*exp(-r/2-t*E*(exp(r)+exp(-r)-2)/2)
                    return f*(1+a/Z)*exp(-a/Z)
                u=quad(sub,-12,0,epsabs=1e-13,epsrel=1e-13)[0]
                u+=quad(sub,0,12,epsabs=1e-13,epsrel=1e-13)[0]
                err=max(err,abs(u-rhs))
                total+=1
    assert err < 3e-13
    return dict(kernel_tests=total,absolute_difference_below='3e-13')


if __name__=='__main__':
    print(json.dumps(dict(stencil=len(kernel()),threshold=signs(),massless=nulltests(),
                     annulus=calibration(),checks=kernels()),indent=2,sort_keys=True))
