"""Square-integrable Gaussian tests: distinct tangential slots and radial/same-edge trade."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,prod
import json

def mul(q,v):
    a,b,c,d=q
    x,y,z,w=v
    return (a*x-b*y-c*z-d*w,a*y+b*x+c*w-d*z,a*z-b*w+c*x+d*y,a*w+b*z-c*y+d*x)
def conj(q):return (q[0],-q[1],-q[2],-q[3])
def face(x):
    a,b,c,d=x
    return mul(mul(a,b),mul(conj(c),conj(d)))[0]
def tangent():
    cases=0
    units=[tuple(F(z,3) for z in u) for u in [(2,2,1,0),(-2,1,0,2),(1,2,0,-2),(0,1,2,2),(3,0,0,0)]]
    for i in range(10):
        x=[units[(i*(k+1)+k*k)%5] for k in range(4)]
        if i>=5:x[0]=conj(x[0]);x[-1]=mul(x[-1],units[0])
        p=face(x)
        for k in range(1,5):
            for subset in combinations(range(4),k):
                val=F(0)
                for axes in product(range(1,4),repeat=k):
                    v=list(x)
                    for edge,axis in zip(subset,axes):
                        v[edge]=mul(x[edge],tuple(int(j==axis) for j in range(4)))
                    val+=face(v)**2
                assert val==[None,1-p*p,2+p*p,7-p*p,20+p*p][k]
                cases+=1
    return cases
def coefficient(t):
    m=1-3*t/2
    s=t/(4*t+6)
    c=3*s*t/(3*t+12)
    l=2*t*(2*s+c)/(3*t+12)
    return 2*(12+28*t+20*t*t+(6-4*t+t*t)*m*m)+8*(2*s+c)/t+24*m*m/(2+3*t)+l/t**2
def proof():
    # Ascending powers after clearing the positive denominator.
    c=[37472,-526308,1317942,3746502,2248092,309150,3150,19575,4050]
    def den(t):return 150*(t+4)**2*(2*t+3)*(3*t+2)
    target=F(1203,25)
    # Both expressions become polynomials of degree <= 8 after cancellation.
    for i in range(1,11):
        t=F(i,20)
        assert (coefficient(t)-target)*den(t)==sum(q*t**j for j,q in enumerate(c))
    minima=[]
    for h in range(4):
        # t=(h+x)/8, 0<=x<=1
        a=[sum(F(c[k]*comb(k,j)*h**(k-j),8**k) for k in range(j,9)) for j in range(9)]
        bern=[sum(a[j]*F(comb(i,j),comb(8,j)) for j in range(i+1)) for i in range(9)]
        assert min(bern)>0
        minima.append(str(min(bern)))
    assert min(map(F,minima))==F(1695252029,16777216)
    return dict(poly=c,positive_minima=minima,limit=str(target))
def checks():
    for b in [F(i,16) for i in range(32,513)]:
        t=1/b
        m=1-3*t/2
        v=(b-F(3,2))/(b+2)
        g=8*b*(1-2*v*m+v*v)+16*v*v+16*b*(1-m*m)+48+128*t+128*t*t
        assert (379-2*g)*(b+2)*b*b==(b-2)*(107*b*b+440*b+256)
        assert (196/(b+2)-64*t-64*t*t)*(b+2)*b*b==132*(b-2)**2+336*(b-2)+16
        s=1/(4+6*b)
        l=2*(2*s+3*s/(3+12*b))/(3+12*b)
        assert (486*b*b*l-19)*(4+6*b)*(3+12*b)**2==18*(b-2)*(384*b*b+190*b+19)
    for b,x,y in product([F(2),F(32),F('2.299188')],range(-5,6),range(-3,5)):
        assert (2*b+3)*(2*b*x*x+3*(x-y)**2)-6*b*y*y==((2*b+3)*x-3*y)**2
    return 481
if __name__=='__main__':
    b=[F('2.299188'),F('2.510363')]
    vals=[coefficient(1/x) for x in b]
    assert vals[0]>F('60.08518') and vals[1]>F('57.59487')
    limits=[F('.02028515')/vals[0],F('.01820387')/vals[0]]
    assert limits[0]<F('.000337607') and limits[1]<F('.000302969')
    print(json.dumps(dict(hessians=tangent(),uniform=proof(),errata=checks(),
        denominators=list(map(float,vals)),old_Q_caps=list(map(float,limits))),indent=2))

