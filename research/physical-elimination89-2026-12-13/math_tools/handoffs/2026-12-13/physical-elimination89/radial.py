"""Independent finite arithmetic in (49)-(54). Real spectra are not assumed."""
from fractions import Fraction as F
from math import gcd, factorial, comb
from itertools import product


def slants():
    n=0
    for q in range(8,241):
        for h in range(-(q//8), q//8+1):
            u=F(h,q)
            t=F(1,q)/(1-u*u)
            x=-u*t
            U=t+x
            V=1-(q+h)*(x-t)
            assert 1-(q+h)*U==0
            assert V==2/(1-u)
            assert (x-t)/V==F(-1,2*q)
            assert U*V==2*t
            assert (2*t*q-1)**2==1+4*(x*q)**2
            # v as time, take minus the old time; 2q copies cancel the v shift.
            assert (2*q)*U == 2/(1+u)
            assert -U/((2*q)*U)==F(-1,2*q)
            assert -x+t==V/(2*q)
            n+=1
    return n


def signs():
    n=0
    for a in range(2,26):
        for q in range(2,63):
            if gcd(a,q)!=1:
                continue
            inv=pow(a,-1,q)
            ell=(a*inv-1)//q
            assert (ell*q+1)%a==0 and gcd(ell,a)==1
            for b,c in product((-7,-1,0,2,9),repeat=2):
                frac=(F(inv,q),F(inv*a*b,q),F(inv*a*c,q))
                main=(F(ell,a)+F(1,a*q),F(b,q),F(c,q))
                assert all((s-t).denominator==1 for s,t in zip(frac,main))
                # q_2/q_1 -> a. Compare the continuous frequency of the two readings.
                left=(1,a*b,a*c)
                assert tuple(d*w for d,w in zip((a*a,a,a),left))==(a*a,a*a*b,a*a*c)
                n+=1
    return n


def noise():
    # ys=(sqrt(1+4s)-1)/2 has ys+ys^2=s.
    # The mgf E exp(t X) of the symmetric auxiliary noise is
    # exp(lambda * sum_j Catalan(j-1)*t^(2j)).  Even derivatives are positive.
    c=[0]+[comb(2*j-2,j-1)//j for j in range(1,33)]
    for j in range(1,33):
        assert c[j]==int(j==1)+sum(c[i]*c[j-i] for i in range(1,j))
    for scale in (F(0),F(1,7),F(2),F(7,3)):
        moments=[F(1)]
        for j in range(1,33):
            moments.append(sum(i*scale*c[i]*moments[j-i] for i in range(1,j+1))/j)
            assert moments[j]>=0
        assert 2*moments[1]==2*scale
        for j in range(1,11):
            # Leading central difference, lower Taylor terms cancel.
            vals=[sum((-1)**i*comb(2*j,i)*(i-j)**a for i in range(2*j+1))
                  for a in range(2*j+1)]
            assert vals==[0]*(2*j)+[factorial(2*j)]
    return 32


if __name__=="__main__":
    print("fixed-space slants", slants(), "inverse phases",signs(),"noise orders",noise())
