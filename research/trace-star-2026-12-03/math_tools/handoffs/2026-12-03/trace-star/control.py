"""Conditional two-sided time cost in a reversible gapless spin product."""
from fractions import Fraction as Q
from itertools import product
import json

def residual(x):
    total=Q(0)
    for a,b in product((-1,1),repeat=2):
        masses=[(1+a*c*x)*(1+c*b*x)/8 for c in (-1,1)]
        w=sum(masses)
        total+=w-(masses[1]-masses[0])**2/w
    return total

def main():
    cases=0
    for d in range(2,42):
        for j in range(1,d):
            x=Q(j,d)
            assert residual(x)==(1-x*x)/(1+x*x)
            cases+=1
    ds=[Q(j,j+1) for j in range(1,7)]
    for i,j in [(1,2),(2,5),(5,11)]:
        def entry(n):
            return sum(Q(1,4**k)*a**n*residual(a) for k,a in enumerate(ds,1))
        assert entry(2*i)*entry(2*j)>entry(i+j)**2
    return dict(conditional_spin_pairs=cases,positive_two_time_tables=3,
                conditional_multiplier='(1-x^2)/(1+x^2)',excited_spectral_top='1')
if __name__=='__main__':print(json.dumps(main(),indent=2))
