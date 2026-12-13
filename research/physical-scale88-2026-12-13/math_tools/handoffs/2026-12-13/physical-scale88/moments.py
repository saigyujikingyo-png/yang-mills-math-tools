"""Exact signed moment, positivity and horizon checks for (26)-(35)."""
from fractions import Fraction as F
from random import Random
from math import comb, factorial


def es(v,h):
    out=[F(1)]+[F(0)]*h
    for x in v:
        for j in range(h,0,-1):
            out[j] += x*out[j-1]
    return out[h]


def poly(roots):
    a=[F(1)]
    for r in roots:
        a=[x-y*r for x,y in zip(a+[0],[0]+a)]
    return a


def resolvent(r,roots):
    a=poly(roots)
    p=[F(1)]
    for z in roots:
        for i in range(1,len(r)):
            if len(p)==i:
                p.append(F(0))
            p[i] += p[i-1]*z
    b=[sum(x*r[n-i] for i,x in enumerate(a[:n+1])) for n in range(len(r))]
    for n,v in enumerate(p):
        assert 0<=v<=comb(n+len(roots)-1,n)
    return b, [sum(p[n-j]*b[j] for j in range(n+1)) for n in range(len(r))]


def check():
    rng=Random(8831)
    scored=0
    for h in range(2,10):
        k=h-1
        for trial in range(8):
            def col():
                return sorted([F(rng.randint(1,32),32) for _ in range(k)]
                            +[F(rng.randint(0,3),1024) for _ in range(5)], reverse=True)
            u,v=col(),col()
            err=max(es(u,h),es(v,h))
            assert err<1
            for w in (u,v):
                assert sum(w)<h and sum(t**h for t in w[k:])<=es(w,h)
                assert es([t*t for t in w],h)<=es(w,h)**2
            for spectator in (True,False):
                a=[(x,x**(2*h)) for x in u]
                if spectator:
                    b=[(x,x**(2*h)) for x in v]+[(F(j,13),F(1+j,96)) for j in range(9)]
                    roots=u[:k]*2
                else:
                    b=[(x,(-1)**(i+trial)*x**h) for i,x in enumerate(v)]
                    roots=u[:k]+v[:k]
                r=[sum(mass*z**j for z,mass in a)-sum(mass*z**j for z,mass in b)
                   for j in range(6*h+1)]
                eps=max(err,max(map(abs,r[:2*k+1])))
                numer,recovered=resolvent(r,roots)
                assert recovered==r
                assert max(map(abs,numer))<=(2+4**k)*eps
                assert max(map(abs,r))<=2**(10*h-1)*eps
                scored+=1
            d=max(abs(sum(x**j for x in u)-sum(x**j for x in v))
                  for j in range(1,h+1))
            assert abs(es(u,h)-es(v,h))<=4**h*d
    # Without spectator positivity, an arbitrary signed second measure can
    # agree in all 2k+1 input moments and still disagree in the next one.
    for k in range(1,12):
        b=2*k+1
        for j in range(b+1):
            s=sum((-1)**i*comb(b,i)*F(i+1,b+1)**j for i in range(b+1))
            assert s==(0 if j<b else -F(factorial(b),(b+1)**b))
    print("signed and positive recurrences",scored,"signed tail failures",11)

    rows=0
    for h in range(2,35):
        for t in (1,F(5,4),h):
            for i in (1,11,19,20,31,41,73,96,99,100):
                X=4*h+F(4*h*i,100)
                n=-(-(X-2*h)//1)
                jump=(X-2*h)/n
                assert 0<jump<=1 and n<=6*h
                assert t<=2*h and 2*h+2*(h-1)*jump<=4*h
                assert 1<=2*t<=4*h and 1<=X/2<=4*h
                rows+=1
    print("two orientations and shear sampling domains",rows)


if __name__=="__main__":
    check()
