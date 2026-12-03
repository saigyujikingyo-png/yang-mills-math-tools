"""Exact quaternion tests. Rational inputs use stereographic points on S^3."""
from fractions import Fraction as F
from random import Random

def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inner(x,y):return sum(a*b for a,b in zip(x,y))
def plus(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(x,s):return tuple(a*s for a in x)
def sub(x,y):return plus(x,scale(y,-1))
def conj(x):return tuple([x[0]]+[-a for a in x[1:]])


def unit(rng):
    v=[rng.randint(-6,6) for _ in range(3)]
    a=inner(v,v)
    x=tuple([F(1-a,1+a)]+[F(2*t,1+a) for t in v])
    assert inner(x,x)==1
    return x


def turn(q,L,R,H,rev=False):
    if inner(H,H)==0:
        A,B=L,R
    else:
        D=sub(L,R)
        D=sub(D,scale(H,inner(H,D)/inner(H,H)))
        A,B=scale(plus(H,D),F(1,2)),scale(sub(H,D),F(1,2))
    assert inner(A,A)==inner(B,B)>0
    if rev: A,B=B,A
    return scale(mul(mul(B,conj(q)),A),1/inner(A,A))


def run():
    rng=Random(911219)
    for i in range(96):
        L,R,q,U,V=[unit(rng) for _ in range(5)]
        H=plus(L,R)
        for j in range(4):
            H=plus(H,unit(rng))
        if i==0:H=scale(L,0)
        y=turn(q,L,R,H)
        assert inner(y,y)==1 and inner(H,q)==inner(H,y)
        assert turn(y,L,R,H,True)==q
        def action(z):return mul(mul(U,z),conj(V))
        assert turn(*map(action,(q,L,R,H)))==action(y)
        if i==1:R=scale(L,-1)
        assert turn(q,L,R,plus(L,R))==mul(mul(R,conj(q)),L)
    print("96 exact quaternion rotations, inverse, covariance and electric limits")
    for m in (2,3,4,7,11):
        xs=[unit(rng) for j in range(m+1)]
        def increments():return [mul(xs[j+1],conj(xs[j])) for j in range(m)]
        e=increments()
        for j in range(m):
            assert increments()[0]==e[j]
            for i in range(1,m):
                xs[i]=turn(xs[i],xs[i-1],xs[i+1],plus(xs[i-1],xs[i+1]))
    print("five exact noncommuting electric sweeps")


if __name__=="__main__":
    run()
