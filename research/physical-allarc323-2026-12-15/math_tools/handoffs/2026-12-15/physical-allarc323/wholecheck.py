"""Whole (W3), two-chord propagation, periodization and sharp P^2.
Rational arithmetic. This does not assume a finite-volume physical realization.
"""
from fractions import Fraction as F
from math import gcd

def geometry():
    ntested = 0
    for q in range(2, 75):
        for p in range(1, 1 + q//2):
            if gcd(p,q)>1:
                continue
            for eta in (F(p,q), F(p,q)+F(1,q**7)):
                t=[]
                for j in (0,p,2*p):
                    f,n=1-2*j*q,2*j*p
                    assert gcd(f,n)==1 and f%2==1
                    r=f*eta+n
                    assert r>0 and r<=F(1,2)+F(1,q**7)
                    t.append(-f/r)
                assert t[0]<0<t[1]<t[2]
                assert t[1]*2<=t[2]
                ntested+=1
    for q in range(50,2500):
        eta=F(1,q)
        t=[]
        for z in (F(3,5),F(3,4)):
            k=2*int(z/(2*eta))+1
            r=1-k*eta
            assert F(1,5)<r<F(1,2)
            t.append(k*eta/r)
        assert 1<t[0]<2<t[1]<4 and t[1]-t[0]>F(1,2)
        ntested+=1
    return ntested

def chords():
    # Unknown central value is bounded by two chords. Each endpoint
    # may independently miss the stipulated value by eps.
    n=0
    for a in range(1,9):
        for b in range(1,14):
            for c in range(1,11):
                for d in (F(0),F(1,900),F(1,40)):
                    for mask in range(8):
                        x,y,z=[d if mask>>j&1 else -d for j in range(3)]
                        upper=(b*x+a*y)/(a+b)+d
                        lower=((b+c)*(y-d)-b*z)/c
                        assert upper<=2*d and lower>=-(2+F(3*b,c))*d
                        n+=1
    return n

def tails():
    # A cloud with any amount of mass moving to infinity. The pointwise
    # lower bound uses the uniform reduction modulo the period, not tightness.
    n=0
    for m in range(3,50):
        for shift in range(2*m):
            centers=[F(2*i+1,2*m)-F(1,2) for i in range(m)]
            assert sum(x*x for x in centers)/m==F(m*m-1,12*m*m)
            for big in (0,1,10**9):
                pts=[x+((i+shift)%3-1)*big for i,x in enumerate(centers)]
                assert sum(x*x for x in pts)/m>=F(m*m-1,12*m*m)
                n+=1
    return n
if __name__=='__main__':
    print('whole rational W3',geometry(),'chords',chords(),'periodized tails',tails())
