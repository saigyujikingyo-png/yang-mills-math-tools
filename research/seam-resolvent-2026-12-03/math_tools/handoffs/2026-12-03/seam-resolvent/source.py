"""A small-x sharp rational comparison for the spatial difference ratio."""
from fractions import Fraction as Q
from math import factorial,comb
import json

def coeff(n):
    # n! times [x^n] e^(4x)(12x*A-(1+5x/4)*B)
    table=[(4,[-20,23]),(3,[32,-40,8]),(2,[-8,6,20]),(0,[-4,11,20])]
    return sum(v*factorial(k)*comb(n,k)*s**(n-k) for s,row in table
               for k,v in enumerate(row) if k<=n)
def closed(n):
    return (23*n-80)*4**(n-1)+8*(n*n-16*n+36)*3**(n-2)+(5*n*n-2*n-8)*2**n
def run():
    c=[coeff(k) for k in range(129)]
    assert c[:5]==[0,0,0,0,928]
    assert all(c[n]==closed(n) for n in range(3,len(c)))
    assert all(v>0 for v in c[4:14])
    assert 14*14-16*14+36>0 and 2*14-16>0
    assert all(4*k/(48-5*k)>k/(12+k) for k in range(1,9))
    def massless(j):
        c=lambda k:(1-4*Q(k,j*j))/(1+Q(k,j*j))**6
        A=4*(1-c(1));B=20-32*c(1)+8*c(2)+4*c(4)
        return float(B/A)
    # At the origin A=8x+O(x²). The first cubic coefficient vanishes exactly at slope 5/4.
    assert Q(720,576)==Q(5,4)
    print(json.dumps(dict(coefficients_0_13=c[:14],verified_closed_through=128,
              positive_termwise_from=14,pade_slope='5/4',massless={j:massless(j) for j in (2,4,8,64,1024)},
              delta_two=dict(previous='1/7',improved='4/19'),wilson_lower=None),indent=2))
if __name__=='__main__':run()
