"""Outward interval composition of the tensor and scalar spectral coefficients."""
from heat import F, I, pi
from decimal import Decimal, localcontext


def span(a,b):
    return I(I.rat(F(a)).a,I.rat(F(b)).b)


def parse(spec):
    return tuple(span(*v.split(',')) for v in spec.split())


# RADIAL (same inputs can be enlarged without changing the identities).
ground=parse("""
4.116719734879705,4.116719734879708
3.9014424755213,3.9014424755214
1.312322747375,1.312322747379
18.348702,18.348709
1.1076714,1.1076718
8.813637,8.813642
""")
tensor=parse("""
6.01449916070493,6.01449916070497
5.989313256531,5.989313256536
3.0004227044,3.0004227049
41.623160,41.623259
4.380340,4.380357
""")
scalar=parse("""
6.386358222817852,6.386358222817854
6.5506440589517,6.5506440589520
4.8369147706,4.8369147710
56.120014,56.120045
8.156606,8.156615
30.26595,30.26597
""")
E=tensor+(span('25.13880','25.13890'),)
T=tensor+(span('19.51771','19.51780'),)
D,A2,B2,Wstar=parse("""
0.1505233062938386,0.1505233062938387
-0.0014488846952871,-0.0014488846952870
0.0127900860560560,0.0127900860560561
0.67073348764700395834413810666,0.67073348764700395834413810667
""")
B=B2/2
W=Wstar-32*B/3


def coeffs(target):
    e,m,p,r4,G,U = [x-y for x,y in zip(target,ground)]
    val=W*e/12+B*r4+(A2-B)*U-8*D**3*G
    return e,-2*D*m,-4*D**2*p,11*e/(36*pi*pi),val


def lines(x):
    with localcontext() as ctx:
        ctx.prec=18
        return " ".join(str(Decimal(t.numerator)/Decimal(t.denominator)) for t in x.both())


def profiles():
    print('W',lines(W))
    for label,target in (('E',E),('T',T),('A',scalar)):
        print(label)
        for q in coeffs(target):
            print(lines(q))
    # A local scalar plaquette lower bound. Matrix element q is for unit cross product.
    assert 2**2>F(158,100)**3
    assert F(158,100)**2*F('1.4419333')**2/F(27,2) > F('0.38')
    assert F(158,100)*(F('6.4')-scalar[0].both()[1])>F(1,50)


if __name__=='__main__':
    profiles()
