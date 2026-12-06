"""DC01 finite trace checks and free quadratic Casimir diagnostics, not a YM proof."""
from fractions import Fraction as F
from itertools import product
import math
import numpy as np

def controls():
    count=0
    for weights in product((F(1,4),F(1,2),F(3,4),F(1)),repeat=4):
        for n in (1,2,3,4):
            vals=[x**n for x in weights]
            for s in (1,-1):
                c0=[1,1,-1,-1]; cm=[1,-1,1,-1]
                z0=sum(v*c for v,c in zip(vals,cm))
                z1=sum(v*c*d for v,c,d in zip(vals,cm,c0))
                lhs=(z0+s*z1)/2
                rhs=sum(v*(1+s*d)/2 for v,d in zip(vals,c0))
                assert lhs<=rhs
                assert lhs==sum(v*c*(1+s*d)/2 for v,c,d in zip(vals,cm,c0))
                count+=1
    print('paired trace inequalities:',count)
    P=[F(1),F(1,10),F(3,5),F(3,10)]
    M=[F(1),F(1,2),F(1,5),F(1,10)]
    assert all(x<=y for x,y in zip(sorted(M),sorted(P)))
    for n in range(1,21):
        assert sum(x**n for x in M)<=sum(x**n for x in P)
        assert sum(x**n for x in M[:2])>sum(x**n for x in P[:2])
        for a in (M,P):
            assert sum(x**n for x in a[:2])>sum(x**n for x in a[2:])
    print('full-vs-projected ordering counterexample passed')
    def ratio(n):return F(9,10)**n/(1+10*F(1,10)**n)
    assert ratio(2)>ratio(1) and ratio(3)<ratio(2)
    print('nonmonotone parity trace:',[float(ratio(n)) for n in (1,2,3,4,10)])
    eps=1/4097; seed=7.81147294333e-5
    s=math.sqrt(2*math.exp(-eps)-1); rmax=(1-s)/(1+s)
    rsuff=math.expm1((eps-seed)/2)
    print('epsilon',eps,'necessary r<=',rmax,'doublet T*Delta>=',-math.log(rmax))
    print('seed benchmark sufficient r<=',rsuff,'doublet T*Delta>=',-math.log(rsuff))
    # 2 polarizations per color; subtract common bulk term in Poisson sum.
    # Floating partial sums with analytic shell-tail upper bound; not intervals.
    for N in (16,32,64,128,256):
        x=np.arange(-N,N+1,dtype=np.int64);a=x[:,None];b=x[None,:]
        yz=a*a+b*b;same_yz=((a-b)%2==0);val=0.
        for i in x:
            m2=i*i+yz;mask=~(same_yz & ((i-a)%2==0))
            val+=np.sum(1./m2[mask].astype(float)**2)
        s=4/math.pi**2*val;tail=4/math.pi**2*(24/N+2/(3*N**3))
        print('Casimir dimensionless N',N,'partial',s,'analytic tail upper',tail)
    for g2 in (.5,1):
        print('one-loop L_Lambda/L_UV',g2,math.exp(12*math.pi**2/(11*g2)))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    controls()
