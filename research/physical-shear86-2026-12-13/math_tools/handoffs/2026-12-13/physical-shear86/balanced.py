"""Integer changes of periods and root-of-unity filtering for BALANCE."""
from fractions import Fraction
from math import gcd, log
import numpy as np


def blocks(a,b,c):
    q=a*b*c
    # Column periods in lattice units t0=1, R=q (no use of continuum bounds).
    mat=np.array([[1,0,0,0],[b*c,q,0,0],[c,0,q,0],[1,0,0,q]],
                 dtype=object)
    # New periods v_1...v_3 are b_i v_{i-1} minus the ith ordinary period.
    pp=[mat[:,0]]
    for i,n in enumerate((a,b,c),1):
        pp.append(n*pp[-1]-mat[:,i])
    assert np.array_equal(pp[3], [q,0,0,0])
    # Use (x,y,z,time) order. Determinant of this triangular basis is q^3.
    a1=np.stack(pp,axis=1)[[1,2,3,0]]
    assert all(a1[i,j]==0 for i in range(4) for j in range(i+1,4))
    assert list(a1.diagonal())==[q//a,q//b,q//c,q]
    assert np.prod(a1.diagonal())==q**3
    u=1
    for n,d in zip((a,b,c),(a,a*b,a*b*c)):
        assert d//gcd(u,d)==n
        u*=n
    assert u==q


def induction():
    # Integrating the comparison equations exactly for the maximal inputs
    # G_i(s)=1 (i=2,3,4), G_1(s+r)=z exp(2r).
    count=0
    for m in (2,3,4,8,10,30,55,180,8192):
        for r in (m,m**2,m**3):
            h=log(r)
            for z in (0.,1e-6,1.,10.,1000.):
                # y_2=1+2z(exp(2h)-1)
                # y_3=3(1-2z)+3z exp(2h)+(-2+3z)exp(-2h)
                y=1+12*(1-2*z)*h+6*z*(r*r-1)+2*(-2+3*z)*(1-1/(r*r))
                bound=1+12*h+6*r*r*z
                assert 0<y<=bound*(1+1e-13)
                count+=1
        assert 1-Fraction(6,m**6)>=Fraction(29,32)
    return count


def run():
    count=0
    for a in range(2,13):
        for b in range(2,14):
            for c in range(2,10):
                blocks(a,b,c)
                count+=1
    for m in (2,3,5,7,11):
        q=m**3
        raw=1+np.arange(q,dtype=float)**2
        p=raw/raw.sum()
        f=np.fft.fft(p)
        f[::m]=0
        zeroed=np.fft.ifft(f)
        rem=p-np.tile(p.reshape(m,m*m).sum(axis=0)/m,m)
        assert np.max(abs(zeroed-rem))<1e-12
        assert max(abs(rem))<=(1-1/m)*max(abs(f))+1e-12
    print('Balanced triangular bases',count,'digit projections',5,
          'shape comparisons',induction())


if __name__=='__main__':
    run()
