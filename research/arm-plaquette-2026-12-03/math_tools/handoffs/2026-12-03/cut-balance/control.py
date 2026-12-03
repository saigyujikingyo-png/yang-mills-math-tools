"""Exact reversible counterexamples and the sharp angle calculation."""
from fractions import Fraction as R
from itertools import product
import json
import numpy as np

def mat(A,x):return (x@A)@x
def psd(A):
    return all(A[i,i]>=0 for i in range(3)) and all(
        A[i,i]*A[j,j]-A[i,j]**2>=0 for i,j in ((0,1),(0,2),(1,2))) and (
        A[0,0]*A[1,1]*A[2,2]+2*A[0,1]*A[1,2]*A[2,0]-
        sum(A[i,i]*A[(i+1)%3,(i+2)%3]**2 for i in range(3))>=0)

def counter():
    u,w,o=(np.array(x,dtype=object) for x in ([1,1,-2],[1,-1,0],[1,1,1]))
    P=R(1,3)*np.outer(o,o)+R(49,300)*np.outer(u,u)+R(1,4)*np.outer(w,w)
    I=np.eye(3,dtype=object)
    K=P.copy();K[0,0]-=R(1,8)
    assert (P@o==o).all() and (P@u==R(49,50)*u).all()
    assert (P@K!=K@P).any() and (2*K>=P).all() and (P>0).all()
    assert all(psd(H) for H in (K,P-K,I-P))
    # A finite positive cut need not give a positive signed response on a mixture.
    out=[]
    for j in (0,1,2,8):
        x=np.linalg.matrix_power(P,4*j+1)@(u+3*w)
        a=mat(K,x);b=x@K@P@x;c=mat(K@K,x);norm=x@x
        mean=mat(4*(I-P),x)/norm
        var=mat(16*(I-P)@(I-P),x)/norm-mean**2
        ratio=4*(a-b)/a
        assert (ratio-mean)**2*a*a<=var*(norm*c-a*a)
        assert (ratio>R(1,4))==(j==0)
        out.append(dict(j=j,Q_display=round(float(ratio),12),sign='+' if ratio>R(1,4) else '-'))
    # Project away an entire signed direction, even with all kernel entries positive.
    K0=R(1,1000)*np.outer(o,o)
    assert (K0>0).all() and (K0<=P).all() and psd(P-K0) and (K0@u==0).all()
    return dict(finite=out,late_ratio='2/25',K0_zero=True)

def polynomials():
    n=0
    for a,e,t in product([R(i,12) for i in range(1,12)], repeat=3):
        if e>=a:continue
        z=t*e
        assert e**2*(a-z)**2-4*a*(a-e)*z*(e-z)==((2*a-e)*z-a*e)**2
        n+=1
    return n
if __name__=='__main__':print(json.dumps(dict(example=counter(),angle_checks=polynomials()),indent=2))
