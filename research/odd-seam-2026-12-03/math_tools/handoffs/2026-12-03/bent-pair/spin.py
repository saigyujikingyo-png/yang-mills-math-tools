"""Check the two-link operator by integer spin blocks and separable Haar moments."""
from fractions import Fraction as F
from itertools import product
from math import factorial,comb
import json
from cost import ratio,lower,BETA

def check_spin(n,m):
    # In the unnormalised polynomial basis all entries are integers.
    roots=0
    for h in range(n+m+1):
        first,last=max(0,h-m),min(n,h)
        for k in range(last-first+1):
            s=n+m-2*k
            eigen=(n*(n+2)+m*(m+2)-s*(s+2))//2
            assert eigen>=-n*m
            prev,d=0,1
            for i in range(first,last+1):
                j=h-i
                diag=-(n-2*i)*(m-2*j)
                ul=4*(n-i+1)*(j+1)*i*(m-j)
                prev,d=d,(diag-eigen)*d-ul*prev
            assert d==0
            roots+=1
    assert roots==(n+1)*(m+1)
    return roots

def haar_monomial(r,k):
    # q0^r q1^k on S^3.
    if (r%2) or (k%2):return F(0)
    a,b=r//2,k//2
    return F(factorial(r)*factorial(k),4**(a+b)*factorial(a)*factorial(b)*factorial(a+b+1))

def harmonic(n,k,j):
    # Real or imaginary part of (q0 + i q1)^n times q0^k or q0^k q1.
    return sum((-1)**(s//2)*comb(n,s)*haar_monomial(k+n-s,s+j) for s in range(j,n+1,2))

def run():
    spins=0
    for n,m in product(range(16),repeat=2):
        spins+=check_spin(n,m)
    counts=0
    for n,k in product(range(11),range(25)):
        # Independent coefficient integrals for exp(t q0), and q1 exp(t q0).
        c=harmonic(n,k,0)/factorial(k)
        expected=F(0)
        if k>=n and (k-n)%2==0:
            a=(k-n)//2
            expected=F(1,2**k*factorial(a)*factorial(n+1+a))
        assert c==expected
        if k:
            assert harmonic(n,k-1,1)/factorial(k-1)==n*expected
        counts+=1
    boxes=0
    for t in (F(1,5),F(1),*BETA,F(5),F(12),F(32),F(72)):
        rho=ratio(t)[1]
        for n in range(1,36):
            s=n+t*ratio(t,n+1)[0]
            assert s*s-n*n>(t*rho)**2
            boxes+=1
    # Sign trap at spin (1,1), singlet. Flipping the generator sign gives a negative eigenvalue.
    t=F(2)
    wrong=(1+t*ratio(t,2)[1])**2-3
    assert wrong<0
    return dict(blocks=16**2,integer_roots=spins,haar_coefficients=counts,
                nontrivial_bessel_points=boxes,wrong_singlet_strict_upper='-'+lower(-wrong),
                signs='D_i tensor D_i enters with a plus sign')
if __name__=='__main__':print(json.dumps(run(),indent=2))
