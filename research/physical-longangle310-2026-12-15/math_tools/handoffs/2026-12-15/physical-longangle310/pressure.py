"""Exact rational and Gaussian integer tests of L1–8."""
from fractions import Fraction as F
from itertools import product
import math

def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,b*c+a*d

def power(x,j):
    y=1,0
    while j:
        if j&1:
            y=mul(x,y)
        x=mul(x,x)
        j//=2
    return y

def coeff(vs):
    out=[(1,0)]+[(0,0)]*len(vs)
    for z in vs:
        for j in range(len(out)-1,0,-1):
            x,y=mul(z,out[j-1])
            a,b=out[j]
            out[j]=a-x,b-y
    return out

def add(v):
    terms=list(v)
    return tuple(sum(a[i] for a in terms) for i in range(2))

def detcheck(vs):
    d=len(vs)
    orig=[add(power(r,j) for r in vs) for j in range(4*d+1)]
    f=[power(mul(z,(1-z[0],-z[1])),2) for z in vs]
    a=coeff(f)
    y=[add(mul(((-1)**p*math.comb(2*j,p),0),orig[2*j+p])
           for p in range(2*j+1)) for j in range(d+1)]
    for j in range(1,d+1):
        assert y[j]==add(power(z,j) for z in f)
        assert (0,0)==add([mul((j,0),a[j])]+[mul(y[p],a[j-p]) for p in range(1,j+1)])
    return d

def main():
    cases=tiny=0
    for n in (4,8,12,20,48,64):
        for k in (1,2,4*n,8*n,20*n,100*n):
            for a,b in product(range(-16,17),repeat=2):
                # z=(k+a+ib)/k. Multiply the inequality by k^(2n).
                m=((k+a)**2+b*b)**(n//2)
                r=power((k+a,b),n)[0]
                mist=(a*a+b*b)**(n//2)
                assert m*k**n<=2*r*k**n+3*(4*n)**n*m*mist
                if (4*n)**2*(a*a+b*b)<k*k:
                    assert m<=2*r
                    tiny+=1
                cases+=1
    filtered=0
    for a,b,c,d in product(range(-3,4),repeat=4):
        filtered+=detcheck([(a,b),(c,d),(1,0),(0,0),(1,0)])
    for i in range(1,21):
        assert coeff([(0,0)]*i+[(0,1),(1,1)])[:3]==coeff([(0,1),(1,1)])
    shifts=0
    for r0,q,z in product(range(1,26),range(1,23),range(-7,8)):
        T=F(r0,3)
        u=F(z,30)
        t=T/q
        s=t*(1+u)
        for kap in [F(1),F(1,2)]:
            U,V=kap*t,2*kap*T*(1+u)
            x,y=kap*(s-t*u),kap*(-t*u-s)
            assert x==U and y/V==1/(2*q*(1+u))-F(1,q)
            assert kap*T-q*x==0 and kap*T-q*y==V
            b1,b2=(F(7,5),F(7,10)) if kap==1 else (F(7,10),F(7,5))
            assert b1*s*T==b2*V*U
            shifts+=1
    print("L2–3 exact two-way seams",shifts,"L6–7 filtered moments",filtered,
          "L8 complex tests",cases,"near one",tiny)

if __name__=="__main__":
    main()
