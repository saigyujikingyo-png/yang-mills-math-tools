"""Small exact calculators for the bounds in PROOF.md. Inputs can be Fractions."""
from fractions import Fraction as Q
from itertools import product
from math import prod, isqrt
import json


def as_q(x):
    if isinstance(x,float):
        raise TypeError("pass a Fraction, decimal string or integer")
    return Q(x)


def signed_bias(items):
    """items are ordered (same, crossed) positive kernel products."""
    ans = Q(1)
    for a,b in items:
        a,b = as_q(a),as_q(b)
        if min(a,b)<=0:
            raise ValueError("nonpositive kernel")
        ans *= (a-b)/(a+b)
    return ans


def center(left,right,s_left=1,s_right=1):
    """The signed bias in (1), with endpoints in the supplied order."""
    if s_left not in (-1,1) or s_right not in (-1,1):
        raise ValueError("end labels must be signs")
    a = s_left*signed_bias(left)
    b = s_right*signed_bias(right)
    if abs(a*b)>=1:
        raise ValueError("specify both buffers")
    return (a+b)/(1+a*b)


def retention(biases,enumerate_signs=False):
    """Lower bound or exact value of 1-kappa, for the given central biases."""
    u = tuple(map(as_q,biases))
    if any(abs(t)>=1 for t in u):
        raise ValueError("strictly positive kernels give |u|<1")
    lower = prod((1-x*x for x in u),start=Q(1))
    if not enumerate_signs:
        return lower
    exact=Q(0)
    for signs in product((-1,1),repeat=len(u)):
        p=prod(((1+s*t)/2 for s,t in zip(signs,u)),start=Q(1))
        r=prod(((1-s*t)/2 for s,t in zip(signs,u)),start=Q(1))
        exact+=2*p*r/(p+r)
    assert lower<=exact<=1
    return exact


def positive_row(biases,difference,enumerate_signs=False):
    """One integrand in (6). A sample is not a bound on the population mean."""
    return retention(biases,enumerate_signs)*sum(as_q(x)**2 for x in difference)/2


def contrast(weights,first,second):
    """Independent conditional prediction streams, in [wall][component] order."""
    w=tuple(map(as_q,weights))
    if min(w)<0 or sum(w)!=1 or len(w)!=len(first) or len(w)!=len(second):
        raise ValueError("same walls and probability weights are required")
    if len({len(x) for x in list(first)+list(second)})!=1:
        raise ValueError("inconsistent source")
    def dot(i,j):
        return sum((as_q(a)-as_q(b))*(as_q(c)-as_q(d))
                   for a,b,c,d in zip(first[i],first[j],second[i],second[j]))
    return sum((w[i]*w[j]*dot(i,j) for i in range(len(w)) for j in range(i)),start=Q(0))


def invert(norm_sq,dispersion_lower,error_upper,digits=18):
    """(10) with exact N, population lower bound on D, and total localization error."""
    n,d,e=map(as_q,(norm_sq,dispersion_lower,error_upper))
    if n<=0 or 4*d>n or e<0 or digits<0:
        raise ValueError("incompatible population inputs")
    if d<=0:
        return Q(0)
    v=(1-4*d/n)*10**(2*digits)
    k=isqrt(v.numerator//v.denominator)
    k+=int(k*k<v)
    return max(Q(0),n*(1-Q(k,10**digits))/2-e)


def finite_step(delta_F,delta_G):
    """The signed row before subtracting the population localization error in (11)."""
    if len(delta_F)!=len(delta_G):
        raise ValueError("inconsistent source")
    return sum((as_q(x)*as_q(y)-as_q(y)**2/2 for x,y in zip(delta_F,delta_G)),start=Q(0))


def finite_controls():
    # Six equiprobable states. L is constant. W records the pair index floor(x/2).
    # K is a mixture of forward rotation and a transposition. It need not fix W.
    F=(1,2,-2,-1,3,0)
    tests=0
    for m in range(9):
        p=Q(m,8)
        for h in range(1,6):
            transition=lambda i: (((i+h)%6,p),(i^1,1-p))
            for G in (F,tuple(x%2 for x in range(6)),tuple(-x for x in F)):
                linear=quad=Q(0)
                for i in range(6):
                    for j,a in transition(i):
                        for k,b in transition(i):
                            linear+=a*b*finite_step([F[j]-F[k]],[G[j]-G[k]])/6
                            quad+=a*b*Q((F[j]-F[k])**2,12)
                cost=sum(Q((F[i]-F[i^1])**2,24) for i in range(6))
                delta=sum((Q(F[i]+F[i^1],2)-Q(sum(F),6))**2 for i in range(6))/6
                assert linear<=quad<=cost+delta
                if p==0:
                    assert quad==0
                tests+=1
    return tests


def test():
    u=center([(3,1),(7,2)],[(1,2)],-1,1)
    assert u==Q(-33,59)
    assert center([(1,1)],[(3,3)],-1,-1)==0
    tested=0
    for b in product((u,Q(0),Q(3,7)),repeat=4):
        baseline=retention(b)
        exact=retention(b,True)
        assert baseline<=exact<=1
        tested+=1
    assert positive_row([0,0],[1,1],True)==1
    assert contrast([".5",".5"],[[1],[0]],[[0],[1]])==-Q(1,4)
    assert invert(4,1,0)==2
    assert invert(1,Q(3,16),Q(1,8))==Q(1,8)
    for i in range(100):
        d=Q(i,400)
        t=invert(1,d,0)
        assert 0<=t<=Q(1,2) and t*(1-t)<=d
        assert (t+Q(1,10**18))*(1-t-Q(1,10**18))>=d
    return dict(bias=str(u),posterior_cases=tested,inversions=100,finite_steps=finite_controls(),
                product=str(retention([u,u])),exact=str(retention([u,u],True)),
                noisy_single_contrast="-1/4")


if __name__=="__main__":
    print(json.dumps(test(),indent=2))
