"""Vector derivative of the conditional product around a plaquette."""
from fractions import Fraction as F
from walks import ceilq
from costs import magnetic,constants,f,sqrtceil
from sharp import fsq,face


def vector(b,verbose=False):
    t=constants(b)[0]
    c=magnetic(b)[1]
    H=f(16*b*b)
    R=f(9*b*b)
    factor=[ceilq(face(b,k)**2*R**(k-2)) for k in (2,3,4)]
    for step in range(6):
        A=ceilq(b*b*(4+12*c))
        U=ceilq(b*b*(3+6*c))
        q=ceilq(F(1,4)+3*A/(4*(24+F(13,9)*A)))
        o=ceilq(f(A))
        O=ceilq(F('0.0164872')*A)
        pi=ceilq(b*b*(3*q+6*o+A/(48+A))/16)
        L=ceilq(o*H)
        for _ in range(5):
            L=min(L,fsq(A,b**4*(16+96*c+24*q+96*O+24*L)))
        T=fsq(U,b**4*(9+36*c+12*q+24*O))
        v2,v3,v4=(ceilq(a*T) for a in factor)
        if verbose:
            print('step',step,'c A q o O L V2 V3 V4',*[round(float(y),8) for y in (c,A,q,o,O,L,v2,v3,v4)])
        if step<5:
            cost=t*t+2*t*sqrtceil(v4)
            c=min(c,ceilq((2*min(o,cost+v2)+min(o,cost+v3))/3))
    xs=[q,pi]+[min(pi,a) for a in (v2,v3,v4)]
    assert xs==sorted(xs,reverse=True) and 0<L<O<pi<o<q<1
    # Two independent singleton links yield the product of degree-2 coefficients.
    z=b**4*(16+96*c+24*q+96*O+24*L)/A
    assert 0<z<=16
    Q=ceilq(F(1,4)+F(3,4)*A*z/(24+F(13,9)*z)**2)
    assert o<Q<q
    return q,o,O,L,xs,Q
