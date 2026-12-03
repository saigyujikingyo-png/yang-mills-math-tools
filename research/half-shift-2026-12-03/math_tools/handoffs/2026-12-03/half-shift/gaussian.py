"""Hermite wave and shifted frequency law. All moment comparisons are exact."""
from fractions import Fraction as Q
from math import comb,factorial,prod
from itertools import product
import json

def moment(k,m):
    if k%2:return Q(0)
    return prod(range(1,k,2))*m**(k//2)

def poly(r,m,t):
    # H_r(y+t,m) with the common i^r removed.
    c=[Q(0)]*(r+1)
    for j in range(r//2+1):
        a=(-m)**j*factorial(r)/(factorial(j)*factorial(r-2*j))
        for i in range(r-2*j+1):c[i]+=a*comb(r-2*j,i)*t**(r-2*j-i)
    return c

def main():
    rows=0
    for r,m,t in product(range(10),[Q(1,8),Q(3,7),Q(1),Q(11,5)],[Q(0),Q(1,3),Q(3,2),Q(11,4)]):
        p=poly(r,m,-m*t/2)
        q=poly(r,m,m*t/2)
        left=sum(x*y*moment(i+j,m) for i,x in enumerate(p) for j,y in enumerate(q))
        right=4**r*sum((-1)**j*comb(2*r,2*j)*moment(2*r-2*j,m/4)*(m*t/4)**(2*j)
                       for j in range(r+1))
        assert left==right
        if not t:assert left==moment(2*r,m)
        rows+=1
    # Projector in each (positive,negative) frequency pair.
    pairs=0
    for r in [Q(i,32) for i in range(1,33)]:
        a,b,c=r*r/(1+r*r),r/(1+r*r),1/(1+r*r)
        assert a*a+b*b==a and a*b+b*c==b and c*c+b*b==c and a*c==b*b
        assert (a+2*b+c)/2==Q(1,2)+b
        for x,y in product([Q(-3),Q(1,4),Q(5)],repeat=2):
            p=x-a*x-b*y
            q=y-b*x-c*y
            assert r*p+q==0
            assert r*p*p+q*q/r<=p*p+q*q
            pairs+=1
    # In the rapidity moments P_r(w), verify the leading term by formal coefficients.
    lead=0
    for r in range(1,14):
        p=[Q(1)]+[Q(0)]*r
        coeff=[]
        for k in range(r+1):
            coeff.append((-1)**(r+k)*factorial(2*r)*p[r]/factorial(k))
            p=[sum((p[j]*Q(1,4**(i-j)*factorial(2*(i-j))) for j in range(i)),Q(0))
               for i in range(r+1)]
        assert coeff[-1]==moment(2*r,Q(1,4)) and coeff[0]==0
        lead+=1
    print(json.dumps(dict(hermite_pairs=rows,projector_pairs=pairs,leading_terms=lead),sort_keys=True))

if __name__=='__main__':main()
