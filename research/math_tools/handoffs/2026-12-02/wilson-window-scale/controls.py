"""A fixed gapless Ward spectrum, a gapped comparison, and exact thermal sensitivity."""

from fractions import Fraction as F

from windows import DEFAULT_A as A0, DEFAULT_C as C0, ladder, parameters, row_value, window


PREC=2**192


def ratio_power(x,k):
    """Return outward dyadic endpoints for x**k, keeping intermediate integers bounded."""
    def floor(q):
        return q.numerator//q.denominator
    def ceil(q):
        return -floor(-q)
    lo,hi=floor(x*PREC),ceil(x*PREC)
    left,right=PREC,PREC
    while k:
        if k%2:
            left,right=left*lo//PREC,(right*hi+PREC-1)//PREC
        lo,hi=lo*lo//PREC,(hi*hi+PREC-1)//PREC
        k//=2
    return F(left,PREC),F(right,PREC)


def signed_range(lo,hi,a,c,d):
    points=[lo,hi]+[z for z in (a,c) if lo<z<hi]
    values=[row_value(a,c,d,z) for z in points]
    return min(values),max(values)


def sparse_gapless(k,a,c,d):
    # Residual probability at x=1/32; atom i has 1-x=2^(-L_i), w_i=2^(-6 L_i).
    exponents=(6,12,24)
    base=signed_range(*ratio_power(F(1,32),k),a,c,d)
    known=sum(F(1,2**(6*ell)) for ell in exponents)
    tail=2*F(1,2**(6*48))
    lo,hi=[(1-known)*v for v in base]
    for ell in exponents:
        w=F(1,2**(6*ell))
        edges=ratio_power(1-F(1,2**ell),k)
        l,r=signed_range(*edges,a,c,d)
        lo+=w*l
        hi+=w*r
    return lo-2*tail,hi+2*tail


def main():
    a,c=A0,C0
    gamma,d,A,B=parameters(a,c)
    z=F(1,8)
    # L=N-4>=8. The mirrored x^2 contribution is at most x^6; the x moment increases.
    upper=A*(z*z+z**6)-B*z+B*a
    assert upper < -F(1,50) and (1-z)**2==F(49,64)
    print("single transition x=1/8, every N>=12: upper envelope/W1 < -49/3200")
    # A^(-5) uses 1-x, which is comparable to E at the endpoint.
    assert sum(F(1,2**(6*2**i)) for i in range(6)) < F(1,32)
    assert sparse_gapless(1,a,c,d)[1]<0 and row_value(a,c,d,F(1,32))<0
    times=ladder(gamma,7,62)
    signs=[]
    for k in times:
        lo,hi=sparse_gapless(k,a,c,d)
        signs.append("+" if lo>0 else "-" if hi<0 else "?")
    assert "?" not in signs and signs[0]=="+" and signs.count("-")>=2
    blocks=[]
    for k,sign in zip(times,signs):
        if blocks and blocks[-1][0]==sign:
            blocks[-1][2]=k
        else:
            blocks.append([sign,k,k])
    print("fixed gapless measure signed blocks on the integer ladder, through k="+str(times[-1]),blocks)
    # Telescoping the signed rows on an exact rational finite spectrum with unit mass.
    for x in (F(1,32),F(3,4),F(63,64)):
        total=F(0)
        first=window(a,x**times[0])
        for j,k in enumerate(times):
            value=row_value(a,c,d,x**k)
            total+=value/d**(j+1)
            if x**k<=a:
                break
        assert total<=-first
        print(f"x={x}, signed sum={float(total):.10g}, initial compact weight={float(first):.10g}")


if __name__=="__main__":
    main()
