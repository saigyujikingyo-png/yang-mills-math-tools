"""Three-link score and opposite-staple audit. Rational checks supplement the analytic inequalities."""
from fractions import Fraction as F
from math import prod
from itertools import product
import json

def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def inv(x):return (x[0],-x[1],-x[2],-x[3])
def word(z):return mul(mul(z[0],z[1]),z[2])
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def check_transport():
    units=[tuple(F(i,3) for i in t) for t in [(2,2,1,0),(0,1,2,-2),(1,2,-2,0),(2,0,1,2)]]
    tests=0
    for z in product(units,repeat=3):
        w=word(z)
        for a in [(0,1,0,0),(0,0,1,0),(0,0,0,1),(0,1,-1,2)]:
            r=dot(a,a)
            prefix=(1,0,0,0)
            dv=[]
            for q in z:
                v=tuple(i/3 for i in mul(mul(mul(inv(prefix),a),prefix),q))
                assert dot(v,q)==0 and 9*dot(v,v)==r
                dv.append(v)
                prefix=mul(prefix,q)
            first=[F(0)]*4
            second=[-F(r,3)*w[j] for j in range(4)]
            for i in range(3):
                y=list(z);y[i]=dv[i]
                first=[x+t for x,t in zip(first,word(y))]
                for k in range(i):
                    y=list(z);y[i]=dv[i];y[k]=dv[k]
                    second=[x+2*t for x,t in zip(second,word(y))]
            assert tuple(first)==mul(a,w)
            assert tuple(second)==tuple(-r*x for x in w)
            tests+=1
    return tests
def C(b):return 48+128/b+128/(b*b)
def proof():
    w=F(68,157)
    assert w>F(3,8)
    assert 16*F(2)+C(F(2))==176 and 16*F(6)+C(F(6))<176
    assert 136+F(92,6)+F(128,36)<167
    n=0
    maxima=[F(0),F(0)]
    for j in range(321):
        b=2+F(j,80)
        mu=1-F(3,2)/b
        u=max(mu,w)
        for p in [u,(u+1)/2,F(1)]:
            D=3/(3+b*(2*p+F(2,3)))
            for h,v in enumerate([mu,u]):
                lam=b*v/(b+2)
                gain=2*lam*p-(1+2/b)*lam**2
                assert F(1,8)<=lam<=b*p/(b+2)
                assert gain>=p/4-F(1,32)
                d0=F(13,3)+4*p
                assert 3/d0-(F(6,7)-3*d0/49)==3*(d0-7)**2/(49*d0)
                assert p/4-F(1,32)+F(6,7)-3*d0/49==F(9,16)+(p-F(3,8))/196
                assert b*(gain+D)>F(9,8)
                cap=16*b+C(b)-8*b*(gain+D)
                assert cap<167
                maxima[h]=max(maxima[h],cap)
                n+=1
        assert 8*b*2/(4+6*b)>=2
        assert 128/b+16*b*mu**2/(b+2)>=16
        assert 48+128/b+8*b*mu**2==24+146/b+8*b
    assert 4*146*8>68**2
    assert F(19,486)/(167+F(19,486))==F(19,81181)
    den=[F(1203,25),F(66),F(92)]
    assert [int(F(334)*4/x) for x in den]==[27,20,14]
    return dict(rational=n,maxima=[str(x) for x in maxima],uniform=167,gate_den=334,
                half='19/81181',ceilings=[27,20,14])
if __name__=='__main__':print(json.dumps(dict(path_derivatives=check_transport(),budget=proof()),indent=2))
