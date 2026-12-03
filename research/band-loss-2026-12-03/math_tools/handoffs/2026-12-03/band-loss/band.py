"""Chebyshev test for an entire time interval with a fixed total physical width."""
import argparse
from fractions import Fraction as Q
from math import comb
import json
import mpmath as mp

mp.mp.dps=85


def coeff(n,q):
    """Ascending integer powers of X. These are Gamma, not S or the trial P."""
    assert n>=1 and n%2 and 0<q<=1
    return [Q(0)]+[Q((-1)**(n-j)*n*4**j*comb(n+j,2*j),2*(n+j))/q**j
                  for j in range(1,n+1)]


def evaluate(c,x):
    t=0
    for a in c[::-1]:t=x*t+a
    return t


def trial(k,y):
    a,b=1,4*y-1
    for _ in range(k):a,b=b,(4*y-2)*b-a
    return a


def T(n,x):
    a,b=1,x
    for _ in range(n):a,b=b,2*x*b-a
    return a


def line(n,q,r):
    assert 0<q<r
    c=coeff(n,q)
    cap=1+(r/q-1)*trial(n//2,r/q)**2
    assert cap==evaluate(c,r)
    return dict(R=n,q=str(q),r=str(r),gamma=list(map(str,c)),cap_if_psd=str(1/cap),
                absolute_cost=str(sum(map(abs,c))))


def equality(k,z):
    n=2*k+1
    nodes=[mp.cos((2*j+1)*mp.pi/(2*n))**2 for j in range(k+1)]
    nodes[-1]=mp.mpf(0)
    vals=[mp.fprod((z-y)/(x-y) for i,y in enumerate(nodes) if j!=i)
          for j,x in enumerate(nodes)]
    cost=[abs(d)/mp.sqrt(1-x) for d,x in zip(vals,nodes)]
    total=mp.fsum(cost)
    assert abs(total/trial(k,z)-1)<mp.mpf('1e-63')
    p=1/(1+(z-1)*total**2)
    # Congruence in the Lagrange basis: identity minus a rank-one projector.
    masses=[(1-p)*a/total for a in cost]
    lag=[d*mp.sqrt(p*(z-1)/((1-x)*a)) for d,x,a in zip(vals,nodes,masses)]
    assert abs(mp.fsum(t*t for t in lag)-1)<mp.mpf('1e-63')
    for j in range(k+1):
        assert abs(mp.fsum(vals[i]*nodes[i]**j for i in range(k+1))/z**j-1)<mp.mpf('1e-57')
    assert abs(p*(1+(z-1)*trial(k,z)**2)-1)<mp.mpf('1e-61')


def model(n):
    # L=1, threshold q=n/(n+1), common atom at E=1 and a small gapless component.
    h=mp.mpf(1)/n
    atom=mp.cos(n*mp.acos(mp.sqrt((1+h)*mp.exp(-h))))**2
    def kernel(e):
        y=(1+h)*mp.exp(-h*e)
        if y>=1:return mp.cosh(n*mp.acosh(mp.sqrt(y)))**2
        return mp.cos(n*mp.acos(mp.sqrt(y)))**2
    # For e>log(1+h)/h the kernel is between zero and one. Bound that tail.
    edge=mp.log1p(h)/h
    bulk=mp.quad(lambda e:mp.exp(-e)*kernel(e),[0,edge])
    w=mp.power(2,-128)
    base=(1-w)*atom+w*bulk
    thermal=(atom+mp.exp(-12)*kernel(-1))/(1+mp.exp(-12))
    return dict(R=n,atom=float(mp.nstr(atom,11)),mixed_lower_num=float(mp.nstr(base,11)),
                omitted_mass_max=float(mp.nstr(w*mp.exp(-edge),11)),
                thermal=float(mp.nstr(thermal,11)))


def run():
    count=0
    for n in range(1,40,2):
        for q in (Q(1,3),Q(n,n+1),Q(4,5)):
            c=coeff(n,q)
            assert sum(map(abs,c))==(T(n,1+2/q)-1)/2
            for i in range(17):
                y=Q(i,11)
                assert evaluate(c,q*y)==1-(1-y)*trial(n//2,y)**2==(1+T(n,2*y-1))/2
                count+=1
    for k in range(21):
        for ratio in (mp.mpf('1.002'),mp.mpf('1.5'),mp.mpf('2.25')):equality(k,ratio)
    # Exact bounds on finite-prefix and late failure using 8/3 < e < 11/4.
    assert Q(11,4)**82*Q(1,2**128)<Q(1,20)
    assert Q(8,3)**98>84*2**128
    assert 4*2601*94>100*98**2
    # Thermal two-level check and gapless mixture. The inequalities above certify the signs.
    samples=[model(n) for n in [1,3,5,15,63,255,1023,1681,2601]]
    assert all(x['mixed_lower_num']<1 for x in samples[:-1]) and samples[-1]['mixed_lower_num']>1
    return dict(rational_checks=count,extremizers=63,
                sample=line(3,Q(1,3),Q(3,4)),models=samples)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--degree',type=int)
    p.add_argument('--q',type=Q)
    p.add_argument('--r',type=Q,default=Q(1))
    t=p.parse_args()
    if t.degree is None:result=run()
    else:
        if t.degree<1 or t.degree%2==0:p.error('degree must be a positive odd integer')
        q=t.q if t.q is not None else Q(t.degree,t.degree+1)
        if not 0<q<=1 or not q<t.r:p.error('require 0<q<=1 and r>q')
        result=line(t.degree,q,t.r)
    print(json.dumps(result,indent=2))
