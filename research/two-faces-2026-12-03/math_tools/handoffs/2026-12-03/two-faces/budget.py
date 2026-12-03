"""Outward rational payments for all additive single-plaquette words."""
from fractions import Fraction as Q
from math import factorial,ceil
import json

def finite(b,L,d,target):
    u=Q(1);j=d
    # all three orientations and all positions, V=L**3
    base=208*3*L**3*Q(11,4)**ceil(66*b)
    while True:
        n=j+1-d
        u*=6*b/n
        r=6*b/(n+1)
        if r<1 and base*u*u<target*(1-r*r):
            cost=base*u*u/(1-r*r)
            assert u==(6*b)**n/factorial(n)
            return {'side':L,'d':d,'J':j,'through_tail':n,
                    'squared_cost_upper_in_units_1e-15':ceil(cost*10**15)}
        j+=1
def infinite(b,h,target):
    t=ceil(b);assert t>=2
    c=208*3*48013*(2*h+6)**3*(48*h)**2*(1+4*t)
    k=0
    while c*Q(3,8)**k>=target:k+=1
    j=ceil((138*b+k)*4*t)-1
    assert Q(j+1,4*t)-138*b>=k and Q(j,4*t)-138*b<k
    return {'half_shift':h,'J':j,'integer_decay':k,
            'squared_cost_upper_in_units_1e-15':ceil(c*Q(3,8)**k*10**15)}

def run():
    assert __debug__
    target=Q(1,10**12)
    return {'target_squared':str(target),'couplings':{str(b):{
          'finite':[finite(b,L,2,target) for L in (4,6,12)],
          'infinite':infinite(b,1,target)} for b in (Q('2.299188'),Q('2.510363'))}}

if __name__=='__main__':print(json.dumps(run(),sort_keys=True,indent=2))
