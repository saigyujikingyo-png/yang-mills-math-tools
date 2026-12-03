"""Exact finite-list checks of the zero-momentum gate. No original samples needed."""
from fractions import Fraction as Q
from itertools import product
from math import comb
import json

def main():
    count=0
    for a in product([-1,0,1],repeat=9):
        # three orientations, three locations each
        A=sum(x*x for x in a)
        if not A: continue
        odd=sum(a[:3])-sum(a[3:6])
        assert odd*odd<=6*A and odd*odd<=sum(map(abs,a))**2
        count+=1
    n=0
    for d,x in product([1,2,3,8],[Q(i,13) for i in range(1,13)]):
        assert 4*d*x**(2*d+1)*(1-x)<Q(3,4)
        # multiplier of the continuum Gram approximation is bounded uniformly
        assert 4*d*x**(2*d)*(1-x*x)<Q(3,2)
        n+=1
    # Fixed positive threshold, a top atom vs. a continuous threshold on [0,1/2].
    # Continuum arithmetic for the toy translation X, bounded multiplier 1.
    # b=v=1. Atom model has mass 1/4 at 1/2 and 3/4 at 1/4.
    out={}
    for j in (0,4,16,64,256):
        atom=(1+3*Q(1,2)**j)**2/(4*(1+3*Q(1,4)**j))
        cont=Q(2*j+1,(j+1)**2)
        out[j]=[int(x*10**9) for x in (atom,cont)]
    return dict(coefficient_checks=count,multiplier_checks=n,atom_vs_continuous_1em9=out)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
