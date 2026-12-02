"""Exact finite-circle tests for a gapped product chain with a global pair exchange."""

from fractions import Fraction as F
from itertools import product
import math

import numpy as np
from scipy.special import ndtr


def parameters(r,j):
    q=r**(j-1)
    z0=(1+r*q)**2
    z1=1+(r*q)**2
    h=1+r*q-r*r*(1-q*q)/2
    return q,z0,z1,h


def score_law(r,j,parity):
    q,z0,z1,_=parameters(r,j)
    z=z0 if parity==0 else z1
    s=1 if parity==0 else -1
    p=(1+r)**2*(1+s*q)**2/(8*z)
    m=(1-r)**2*(1-s*q)**2/(8*z)
    return m,1-m-p,p


def exact_overlap(n,r,j):
    _,z0,z1,_=parameters(r,j)
    odds=((1+r)/(1-r))**2
    total=F(0)
    for parity,z in enumerate((z0,z1)):
        law=[F(1)]
        weights=score_law(r,j,parity)
        for _ in range(n):
            out=[F(0)]*(len(law)+2)
            for i,v in enumerate(law):
                for k,a in enumerate(weights):
                    out[i+k]+=a*v
            law=out
        total+=z**n*sum(p*2/(1+odds**abs(i-n)) for i,p in enumerate(law))
    return total/(z0**n+z1**n)


def matrices(n,r):
    states=list(product((-1,1),repeat=2*n))
    index={s:i for i,s in enumerate(states)}
    reverse=[index[tuple(s[i^1] for i in range(2*n))] for s in states]
    t=np.array([[math.prod((1+r*a*b)/2 for a,b in zip(x,y)) for y in states] for x in states],dtype=object)
    th=t[:,reverse]
    return t,(t+th)/2,(t-th)/2


def exact_circle(n,r,j):
    t,l,d=matrices(n,r)
    z=np.trace(np.linalg.matrix_power(l,j))
    _,z0,z1,h=parameters(r,j)
    assert z==(z0**n+z1**n)/2
    o=np.sum((l-np.abs(d))*np.linalg.matrix_power(l,j-1).T)/z
    # The transfer kernel multiplied by its conditional unsigned score is |d|.
    whole=np.trace(np.linalg.matrix_power(np.abs(d),j))/z
    signed=np.trace(np.linalg.matrix_power(d,j))/z
    assert o==exact_overlap(n,r,j)
    assert signed==(z0**n-z1**n)/(z0**n+z1**n)
    hell=2*h**n/(z0**n+z1**n)
    assert 0<=o<=hell and whole>=1-j*o and signed<=whole<=1
    return float(o),float(hell),float(whole),float(signed)


def paired_test(n,r,b0,steps):
    t,l,d=matrices(n,r)
    # Positive P_+ and signed P_- commute with t; b0 consists of full blocks.
    s=np.linalg.matrix_power(l,b0)
    d=np.linalg.matrix_power(d,b0)
    f=s.copy()
    norm=lambda a:np.sum(a*a)
    sj=np.linalg.matrix_power(t,steps)@s
    w=norm(sj)
    k0sq=norm(s)/w
    pi_means=[]
    for j in range(steps):
        c=t@f
        d=t@d
        q=d/c
        pi=(1-q*q)/2
        f=(c+d*d/c)/2
        after=steps-j-1
        middle=np.linalg.matrix_power(t,2*after)
        weight=c*(middle@c)
        mean=np.sum(pi*weight)/np.sum(weight)
        ratio=np.sum(f*(middle@f))/np.sum(weight)
        assert 3*mean/2<=1-ratio<=2*mean-mean*mean
        pi_means.append(mean)
    target=norm(d)/w
    prop=norm(f)/w
    lower=max(target,F(1,4)**steps)
    upper=(1+F(steps,2))**2*max(target,k0sq/F(4)**steps)
    assert lower<=prop<=upper
    assert -math.log(float(prop))<=4*math.log(2)*float(sum(pi_means))+2e-13
    return tuple(float(x) for x in (target,prop,lower,min(1,upper),sum(pi_means)/steps))


def polynomial_power(base,n):
    answer=np.array([1.])
    base=np.array(base)
    while n:
        if n&1:
            answer=np.convolve(answer,base)
        n//=2
        if n:
            base=np.convolve(base,base)
    return answer/answer.sum()


def mean_magnitude(n,r,j):
    _,z0,z1,_=parameters(r,j)
    # Log normalisation also handles strongly suppressed total twisted seams.
    logs=n*np.log([z0,z1])
    mix=np.exp(logs-np.logaddexp(*logs))
    sig=np.abs(np.tanh(2*math.atanh(r)*np.arange(-n,n+1)))
    return float(sum(z*(polynomial_power(score_law(r,j,parity),n)@sig) for parity,z in enumerate(mix)))


def log_even(n,mass,p):
    e=math.exp(-mass*p)
    return float(np.logaddexp(2*n*math.log1p(e),n*math.log1p(e*e))-math.log(2))


def log_odd_ratio(n,mass,p):
    log_e=-mass*p
    e=math.exp(log_e)
    v=2*e/(1+e*e)
    # log[(n/2)log(1+v)]; the correction tends to zero when v underflows.
    log_z=math.log(n)+log_e-math.log1p(e*e)
    if v:
        log_z+=math.log(math.log1p(v)/v)
    if log_z < -20:
        return log_z  # |log(tanh(z)/z)| < 2e-18
    return math.log(math.tanh(math.exp(log_z)))


def growing(p,mass,t=.5,theta=.25):
    n=p**3//2
    j=round((1-theta)*p/(2*t))
    init=p-2*j*t
    assert init>0
    logu=log_odd_ratio(n,mass,p)
    k0sq=log_even(n,mass,init)-log_even(n,mass,p)
    floor=-j*math.log(4)
    lo=max(floor,logu)
    hi=min(0,2*math.log1p(j/2)+max(logu,k0sq+floor))
    r=math.exp(-mass*t)
    local_fail=math.log(2*p/t)+n*math.log1p(-r*r/2)
    return -logu/p,-hi/p,-lo/p,local_fail/math.log(10)


def main():
    for n in (1,2):
        for j in (3,4,5):
            print("exact local",n,j,*(f"{x:.9f}" for x in exact_circle(n,F(1,2),j)))
    for n,steps in ((1,3),(2,2)):
        print("paired",n,steps,*(f"{x:.9f}" for x in paired_test(n,F(1,2),1,steps)))
    for lam in (.25,1.,4.):
        numbers=[mean_magnitude(n,math.sqrt(lam/n),7) for n in (16,64,256,1024)]
        print("critical n*r^2",lam,*(f"{x:.7f}" for x in numbers),"limit",f"{2*ndtr(math.sqrt(lam))-1:.7f}")
    for mass in (.5,2.):
        for p in (64,256,1024):
            print("growing",mass,p,*(f"{x:.7f}" for x in growing(p,mass)))


if __name__=="__main__":
    main()
