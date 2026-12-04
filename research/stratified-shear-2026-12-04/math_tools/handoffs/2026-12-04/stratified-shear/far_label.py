"""Bound the connected remote-label response, centered in the same 288-circle law."""
from fractions import Fraction as F
from itertools import product
import sympy as sp
from time_transfer import tail,bound_sqrt

def budget(L,i):
    n=144
    ell,r,z=(8,F('.420'),F('.898')) if L==4 else (6,F('.256'),F('.797'))
    cap=lambda j:r**(j//ell)*z**(j%ell)
    sup=4*L*L*bound_sqrt(F(L),True)
    return sup*(cap(n)+cap(n-i)+2*bound_sqrt(tail(L,2*n)*tail(L,2*n-2*i),True)+2*tail(L,2*n))

def run():
    outcomes={L:[float(budget(L,i)) for i in (1,2,3)] for L in (4,6)}
    # Symmetric, nonuniform equilibrium in the reversible representation.
    e=sp.Matrix([1,2,2])/3
    one=e*e.T
    u=sp.Matrix([0,1,-1])/sp.sqrt(2)
    for d,k in [(sp.Rational(3,10),sp.Rational(1,8)),(sp.Rational(2,3),sp.Rational(1,3))]:
        P=one+d*u*u.T+k*(sp.eye(3)-one-u*u.T)
        assert all(x>0 for x in P)
        v=sp.diag(-1,1,0)
        for n,i in [(3,1),(4,2),(7,3)]:
            Z=sp.trace(P**(2*n))
            for bits in product((-1,1),repeat=3):
                S=sp.diag(*bits)
                MR=sp.diag(0,1,-1)
                B=MR*P**i*v
                mean=sp.trace(S*P**(2*n))/Z
                diff=sp.trace((S-mean*sp.eye(3))*P**(n-i)*B*P**n)/Z
                tr=lambda j:d**j+k**j
                error=d**n+d**(n-i)+2*sp.sqrt(tr(2*n)*tr(2*n-2*i))+2*tr(2*n)
                assert abs(diff)<=error
    return outcomes
if __name__=='__main__':
    print(run())
