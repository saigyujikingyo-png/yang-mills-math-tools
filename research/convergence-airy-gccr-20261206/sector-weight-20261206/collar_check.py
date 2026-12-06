"""Exact finite-range moment control and labelled exponential diagnostics."""
from fractions import Fraction as F
import json,math
import numpy as np
import sympy as s
from scipy.linalg import expm,norm
from scipy.special import ive

def exp_upper(r,terms=64):
    r=F(r);term=F(1);total=F(1)
    assert terms+2>r
    for k in range(1,terms+1):term*=r/k;total+=term
    first=term*r/(terms+1)
    return total+first/(1-r/F(terms+2))

def main():
    n,N=1,4;d=N-n+1;length=17
    W=s.zeros(length)
    for i in range(length-1):W[i,i+1]=W[i+1,i]=s.Rational(1,2)
    outer=list(range(8-N,8+N+1));inner=list(range(8-n,8+n+1));small=[i-(8-N) for i in inner]
    B=W.extract(outer,outer);low=[]
    for k in range(2*d):
        assert (W**k).extract(inner,inner)==(B**k).extract(small,small)
        low.append(k)
    mismatch=(W**(2*d)).extract(inner,inner)-(B**(2*d)).extract(small,small)
    assert mismatch!=s.zeros(len(inner))
    t=4.;full=expm(t*(np.array(W,float)-np.eye(length)))
    reduced=expm(t*(np.array(B,float)-np.eye(len(outer))))
    actual=float(norm(full[np.ix_(inner,inner)]-reduced[np.ix_(small,small)],2))
    bessel=float(4*np.sum(ive(np.arange(2*d,129),t)))
    # Chernoff q=4: 4 q^(-2d) exp[t(q+q^-1-2)/2], exponent=9/2.
    chernoff=F(4,4**(2*d))*exp_upper(F(9,2))
    assert actual<=bessel<=float(chernoff)
    out={'exact_moment_powers_verified':low,'first_possible_mismatch_power':2*d,
         'first_mismatch_exact':str(mismatch),'physical_bound':1,'beta':4,
         'floating_inner_exponential_difference_norm':actual,
         'floating_Bessel_tail_bound_diagnostic':bessel,
         'exact_rational_Chernoff_upper':str(chernoff),
         'exact_rational_Chernoff_upper_decimal_diagnostic':float(chernoff),
         'scope':'Proof of the general collar statement is analytic; finite path test verifies indexing and exact moments. Floating matrix norm/Bessel evaluation are not interval certificates.'}
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
