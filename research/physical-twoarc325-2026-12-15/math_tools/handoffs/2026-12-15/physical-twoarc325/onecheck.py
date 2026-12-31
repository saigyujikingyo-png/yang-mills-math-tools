"""Finite checks for One L1--L7. No spectral or Wilson input is inferred."""
from fractions import Fraction as Q
from itertools import product
from math import gcd
from random import Random


def twice(p, t):
    a = [0] * (len(p)+2)
    for j,c in enumerate(p):
        a[j] += t*t*c
        a[j+1] -= 2*t*c
        a[j+2] += c
    return a


def check_poly(xs, ys, l, extra=()):
    p=[1]
    for y in (*ys, *extra):
        p=twice(p,y)
    a=sum(p[i]*(sum(x**(l+i) for x in xs)-sum(y**(l+i) for y in ys))
          for i in range(len(p)))
    b=sum(x**l * prod_sq(x,(*ys,*extra)) for x in xs)
    assert a==b and b>=0
    for c in range(1,6):
        assert sum(abs(v)*c**i for i,v in enumerate(p))==prod_sq(-c,(*ys,*extra))


def prod_sq(x, ys):
    ans=1
    for y in ys:
        ans *= (x-y)**2
    return ans


def location():
    n=0
    for d in range(1,4):
        for ys in product((0, 2, 7, Q(15,2)),repeat=d):
            for l in (2,4,10,22):
                for dx in (0,1,Q(1,2**12)):
                    xs=[y+dx for y in ys]+[Q(1,2),2]
                    check_poly(xs,ys,l,extra=(3,))
                    n+=1
    return n


def group():
    # First isolate a small group beside a near-coincident pair.
    # With variable l the error from a remote large root can swamp it.
    n=0
    for b in range(5,18):
        Y=2**b
        small=Q(9)
        large=Q(Y,2)
        for h in (3,5,9):
            def weight(x,zs):
                return (x/small)**(8*b)*prod_sq(x,zs)/prod_sq(small,zs)
            err=Q(1,Y**h)
            np=large+err
            r1=weight(np,[large])
            if b>=9:
                assert r1>1
            for mult in (1,2,3):
                actual=[small+err]*mult+[np,1,1]
                other=[large,np]
                p=[small]*mult+[large]
                assert weight(np,other)==weight(large,other)==0
                assert abs(sum(weight(z,other) for z in actual)-sum(weight(z,other) for z in p)) < Q(1,200)
                n+=1
    return n


def geometry():
    count=0
    for Y in range(500,9501):
        q=Y//5 | 1
        s=(q,q+2,q+4)
        assert all(gcd(i,j)==1 for i in s for j in s if i!=j)
        assert q*(q+2)*(q+4)>Y*Y
        count+=1
    # Horizontal shear w=(t, Y/D), lattice v=(0,Y).
    # D*w-v=(Dt,0) reinterpreted as one column.
    for D,t,Y in product(range(2,35),range(1,12),range(101,207,5)):
        w=(t,Q(Y,D))
        c=(D*w[0],D*w[1]-Y)
        assert c[1]==0 and w[1]*c[0]==t*Y and Q(w[0],c[0])==Q(1,D)
        count+=1
    return count


def residue():
    rng=Random(121021731)
    for _ in range(500):
        q=rng.randrange(2,60)
        mass=rng.randrange(0,100)
        base=[rng.randrange(5,60) for _ in range(3)]
        errors=[[rng.randrange(-4,5) for _ in base] for j in range(q)]
        for i in range(len(base)):
            p=[v[i]+base[i]+int(i==0 and j==0)*mass
               for j,v in enumerate(errors)]
            for j in range(q):
                assert q*p[j]-sum(p)-(q*int(j==0)-1)*int(i==0)*mass==(
                    q*errors[j][i]-sum(r[i] for r in errors))
    return 500


if __name__=='__main__':
    print("polynomial moments",location(),"cluster transfer",group(),
          "odd moduli & basis",geometry(),"row corrections",residue())
