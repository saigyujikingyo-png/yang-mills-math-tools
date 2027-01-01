"""Finite checks for SS2-7. No Yang-Mills ensemble is sampled."""
from fractions import Fraction as Q
from math import log, sqrt, exp, pi, sin
from random import Random

def budgets():
    rng = Random(540)
    for depth in range(1,41):
        weight = [1]
        for _ in range(depth):
            weight.append(weight[-1]*rng.choice([3,5])**4)
        tau = [Q(rng.randint(0,100),1000*wi*(j+1)**2) for j,wi in enumerate(weight)]
        energy = sum(a*b for a,b in zip(weight,tau))
        d = [Q(0)]*depth+[tau[-1]]
        for j in reversed(range(depth)):
            d[j] = 3*d[j+1]+tau[j]
        assert sum(a*b for a,b in zip(weight,d))<=Q(81,78)*energy
        for a,b in zip(weight,d):
            assert a*b<=energy
            if a>4*energy:
                assert b<Q(1,4)
    print("SS3: 40 weighted recursions, exact rational inputs.")

def prefix():
    # beta = b + j. Common order-four model increment -1 + 1/beta.
    # Difference of actual increments is bounded by 2 beta_ref^(-11/8).
    b=40
    for N in (10,50,256,1024,4096):
        small=big=b+N
        for i in range(N,0,-1):
            u=b+i
            eps=u**(-11/8)
            small += -1+1/small+eps
            big += -1+1/big-eps
            # product <= exp(sum_j 4/(b+j)^2) <= exp(4/b)
            bound=exp(4/b)*2*(u-1)**(-3/8)/(3/8)
            assert abs(small-big)<=bound
            assert .75*(u-1)<=small<=1.25*(u-1)
            assert .5*(u-1)<=big<=2*(u-1)
    for i in (1000,10000,100000):
        # log of a flat error times the volume weight
        assert 4*i*log(3)-sqrt(i)-log(i)>i
    print("SS5-6: five common starts, summable derivative, unsummable volume control.")

def moment():
    # Down a single direction perpendicular to the selected link,
    # normalized transverse replicas cancel. Place the stencil across the seam.
    for n in [16,32,64,128]:
        def read(v):
            return -sum(Q(a*b,2)*min((x-y)%n,(y-x)%n)**2
                        for x,a in v.items() for y,b in v.items())
        assert read({n-1:-1,0:1})==1
        assert read({n-1:1,0:-2,1:1})==0
        assert read({0:1,n+1:-1})==1  # winding displacement aliases to 1
        assert 4*sin(pi/n)**2>0       # lowest nonzero momentum still sees the second difference
        for k in range(1,n//4):
            assert read({n-1:-1,k-1:1})==k*k
    print("SS7: periodic Hessian quadratic moments, including seam and winding controls.")

if __name__=="__main__":
    budgets()
    prefix()
    moment()
