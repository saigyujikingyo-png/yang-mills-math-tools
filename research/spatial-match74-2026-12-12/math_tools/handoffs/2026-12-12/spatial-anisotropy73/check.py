"""Exact checks for the slow block, spectral scale differences and tensor signs."""
from fractions import Fraction as Q
from random import Random

import response


def prod(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def axp(a,x,b,y):
    return [[a*i+b*j for i,j in zip(rx,ry)] for rx,ry in zip(x,y)]


def uniform(n,pairs):
    result = [[Q(0)]*n for _ in range(n)]
    for i,j,v in pairs:
        result[i][j] = Q(v)
    return result


def comm(a,b):
    return axp(1,prod(a,b),-1,prod(b,a))


def block(x,r):
    return [row[:r] for row in x[:r]]


def slow():
    """Compare (1125) against three unitary block rotations, without diagonalizing."""
    rng = Random(7311)
    cases = 0
    for n,r in ((4,2),(6,3),(7,2)):
        for trial in range(12):
            d = [0]*r+[rng.choice([-5,-2,-1,1,2,3,7]) for _ in range(n-r)]
            h = uniform(n, ((i,i,t) for i,t in enumerate(d)))
            R = uniform(n, ((i,i,Q(1,t)) for i,t in enumerate(d) if t))
            def sym():
                a=uniform(n,((i,j,Q(rng.randint(-9,9),5)) for i in range(n)
                             for j in range(i,n)))
                return axp(1,a,1,list(zip(*a)))
            v,w,u=sym(),sym(),sym()
            rv=prod(R,v)
            vr=prod(v,R)
            b=block(v,r)
            c=block(axp(1,w,-1,prod(v,rv)),r)
            z=block(prod(vr,rv),r)
            m=axp(1,u,-1,axp(1,prod(vr,w),1,prod(w,rv)))
            m=block(axp(1,m,1,prod(prod(vr,v),rv)),r)
            m=axp(1,m,Q(-1,2),axp(1,prod(z,b),1,prod(b,z)))
            terms = [h,v,w,u]
            # Conjugate the series by exp(t**k S_k) with S_k off diagonal.
            for k in (1,2,3):
                s=uniform(n,[])
                for i in range(r,n):
                    for j in range(r):
                        s[j][i]=terms[k][i][j]/d[i]
                        s[i][j]=-s[j][i]
                old=terms
                terms=old[:]
                for i in range(4):
                    f=old[i]
                    for a in range(1,(3-i)//k+1):
                        f=axp(Q(1,a),comm(f,s),0,f)
                        j=i+k*a
                        terms[j]=axp(1,terms[j],1,f)
                assert all(terms[k][i][j]==0 for i in range(r,n) for j in range(r))
            assert [block(t,r) for t in terms[1:]] == [b,c,m]
            cases+=1
    print("Degenerate normalization and signed reduced resolvent:",cases)


def arctan(n):
    # Even number of terms, last term negative.
    a=sum(Q((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(24))
    return a,a+Q(1,49*n**49)


def scales():
    w=(3,-48,81)
    v=[sum(Q(t,i**k) for i,t in enumerate(w,1)) for k in range(1,6)]
    assert v[1:4]==[0,0,1]
    # Single-size term would be incorrect without the size difference.
    assert v[0]!=0 and v[4]!=0
    # A two-size filter after taking the tensor difference.
    assert Q(4,3)*Q(1,4)-Q(1,3)==0 and Q(4,3)-Q(1,3)==1
    assert Q(1,4)*Q(2,3)+Q(5,12)*Q(1,3)==Q(11,36)
    # Orthogonalization costs. Exact second term for the log readout.
    assert Q(11*8,72)*Q(1,4)==Q(11,36)
    a,b=arctan(5)
    c,d=arctan(239)
    p=16*a-4*d
    q=16*b-4*c
    low=sum(Q(2,(2*k+1)*3**(2*k+1)) for k in range(32))
    high=low+Q(9,4*65*3**65)
    assert Q("0.0407250505")<11*Q("1.8977794156")*low/(36*q*q)
    assert 11*Q("1.8977794260")*high/(36*p*p)<Q("0.0407250508")
    print("Scale coefficient",float(11*Q("1.8977794156")*low/(36*q*q)),
          float(11*Q("1.8977794260")*high/(36*p*p)))
    # Radius, Casimir and the two collinear colors.
    g2lo,g2hi=Q("-0.0014488846952871"),Q("-0.0014488846952870")
    g3lo,g3hi=Q("0.0127900860560560"),Q("0.0127900860560561")
    slo=(g3lo/2-g2hi)*Q("5.621068")
    shi=(g3hi/2-g2lo)*Q("5.621120")
    assert Q("0.04409125")<slo<shi<Q("0.04409167")
    print("Fourth tensor difference",float(slo),float(shi))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('This check needs Python assertions.')
    scales()
    slow()
    response.main()
    print("spatial-anisotropy73 passed")
