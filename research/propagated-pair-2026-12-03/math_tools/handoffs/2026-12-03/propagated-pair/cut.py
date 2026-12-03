"""Independent audit of the single-link likelihood, angular sign and seven-edge normalisations."""
from fractions import Fraction as F
from math import factorial, pi, cos, sin, exp, sqrt, tanh
from itertools import product
import json

def z(s):
    values=[(s*s/4)**j/(factorial(j)*factorial(j+1)) for j in range(61)]
    vals=[2*j*t/s for j,t in enumerate(values)]
    r=s*s/(4*61*62)
    return sum(values),sum(values)+values[-1]*r/(1-r),sum(vals)

def rational():
    eu=F(271829,100000)
    assert sum(F(1,factorial(k)) for k in range(14))+F(2,factorial(14))<eu
    assert F(2718,1000)<sum(F(1,factorial(k)) for k in range(9))
    out=[]
    for b in (F('2.299188'),F('2.510363')):
        s=5*b
        Zb0,Zb1,db=z(b)
        Zs,_,_=z(s)
        Zt,Zt1,_=z(6*b)
        def expbound(x):
            r=x/101
            return sum(x**j/factorial(j) for j in range(100))+x**100/factorial(100)/(1-r)
        R=Zb0*Zs/Zt1
        ku=expbound(s)/Zs
        d2=max((eu/z(F(1))[0])**2,ku*ku/(F(2718,1000)*s))
        a=F(31415,10000)**2*(db/Zb1)**4*R**7/(32*d2)
        assert a>F(4,10**9)
        assert expbound(6*b)/Zt<76
        out.append(dict(beta=str(b),floor_1e13=int(10**13*a)))
    d=F(1,1000)
    x=F(981,1000)
    assert (120-x/(1-x*x))**2*(1-x*x)>16**2 and 120-x/(1-x*x)>0
    b=F(49,50)
    assert 1-b*b>F(19,100)**2
    assert F(99,100)**2<F(71,10)**2*(1-F(99,100)**2)
    assert 1+F(71,190)<F(14,10) and F(14,10)*expbound(F(13,10))<8
    assert 2*8*F(1,10)**15/F(9,10)<F(2,10**14)
    assert F(12,100)*expbound(F(12,100))<F(14,100)
    assert 2*F(16,255)*F(86,100)>F(1,10)
    assert 76**2*128*(1-b)**3<9*F(31415,10000)**2/4
    assert eu**31*20<10**15
    c=F(4,10**9)
    assert c/10-F(2,10**14)>c/20
    assert c*c*d*F(1,10**15)/1200>F(1,10**38)
    assert c*c/(4*1960*3*1200)>F(5,10**25)
    return out

def signed():
    count=0
    # Integrate each half-angle separately. No Monte Carlo and no finite-temperature normalisation.
    for u in (-.98,-.6,0.,.6,.98):
        for a,b in ((0.,0.),(15.,0.),(-15.,0.),(0.,15.),(9.,12.),(9.,-12.)):
            sn=0.
            e2=0.
            for j in range(4096):
                th=pi*(j+.5)/4096
                t=u+.001*cos(th)
                ratio=sqrt((1-t*t)/(1-u*u))*exp(a*(t-u)+b*(sqrt(1-t*t)-sqrt(1-u*u)))
                weight=sin(th)*pi/4096
                psi=-sin(16*th)
                sn+=psi*(1 if j<2048 else -1)*weight*ratio
                e2+=psi**2*weight*ratio
            assert sn>.1 and e2<3
            count+=1
    return count

def conditioned():
    # Nonuniform marginals on one binary edge, electric kernel with row sum 2Z.
    # The raw two-sided sum must retain W. The repeated test uses the reflected p_+.
    n=0
    for l,r in product(range(1,7),repeat=2):
        p=[F(l,7),F(7-l,7)]
        q=[F(r,7),F(7-r,7)]
        E=[[F(3),F(1)],[F(1),F(3)]]
        g=[F(2),F(-1)]
        H=[(3*g[i]-g[1-i])/2 for i in range(2)]
        J=sum(p[i]*q[j]*E[i][j] for i,j in product(range(2),repeat=2))
        for Y in ([F(1),F(-1)],[F(1,4),F(1,3)]):
            cross=sum(p[i]*q[j]*E[i][j]*H[i]/(2*p[i])*Y[j]/J for i,j in product(range(2),repeat=2))
            gram=sum(p[i]*q[j]*E[i][j]*H[i]*H[j]/(4*p[i]*q[j]*J) for i,j in product(range(2),repeat=2))
            assert cross==2*sum(q[j]*Y[j]*g[j] for j in range(2))/J
            assert gram==sum(H[i]*g[i] for i in range(2))/J
            n+=1
    return n

if __name__=='__main__':
    print(json.dumps(dict(limits=rational(),angular_diagnostics=signed(),conditional_costs=conditioned()),indent=2))
