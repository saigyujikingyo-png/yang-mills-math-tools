"""Independent finite checks for oriented transport, the square factor and conditioning."""
from fractions import Fraction as F
from math import gcd, prod, cos, sin, log, exp, pi
from cmath import exp as zexp
from itertools import product
from random import Random

def slant():
    count=0
    for p in range(2,145):
        for b in range(1,p):
            if gcd(p,b)!=1:continue
            a=pow(b,-1,p)
            m=(a*b-1)//p
            x,y,z=p+7,p+3,2*p+5
            col=(x*p,0,0)
            col2=(b*x,y,z)
            u=tuple(-m*i+a*j for i,j in zip(col,col2))
            v=tuple(-b*i+p*j for i,j in zip(col,col2))
            assert a*b-p*m==1 and u==(x,a*y,a*z) and v==(0,p*y,p*z)
            for j in (1,2,3,4):
                q=p*j
                assert (1+j*p)%q==1
            count+=1
    return count

def squares():
    count=0
    for n in range(2,36):
        a=[1+(j*j+2*j+1)%11 for j in range(n)]
        den=sum(a)**2
        c=[sum(x*y for x,y in zip(a,a[j:])) for j in range(n)]
        assert c[0]+2*sum(c[1:])==den
        for m in range(1,n):
            tail=2*sum(c[m:])/den
            for j in range(-4,20):
                t=pi*j/19
                raw=abs(sum(x*zexp(1j*t*i) for i,x in enumerate(a)))**2/den
                cut=(c[0]+2*sum(c[k]*cos(k*t) for k in range(1,m)))/den+tail
                assert -1e-13<=cut-raw<=2*tail+1e-13 and cut<=1+1e-13
                # analytic square factor, uniform growth in horizontal strip
                t=complex(t, j/500)
                f=sum(x*zexp(1j*t*(i-(n-1)/2)) for i,x in enumerate(a))/sum(a)
                assert abs(f)<=exp((n-1)/2*abs(t.imag))+1e-14
                count+=1
    return count

def subgrid():
    rng=Random(309)
    count=0
    for n in range(3,27):
        for q in range(1,n+1):
            p=[rng.randrange(1,25) for _ in range(n)]
            r=[rng.randrange(1,25) for _ in range(n)]
            a,b=sum(p),sum(r)
            total=sum(abs(F(i,a)-F(j,b)) for i,j in zip(p,r))
            cond=F()
            for v in range(q):
                u,t=sum(p[v::q]),sum(r[v::q])
                cond+=F(u,a)*sum(abs(F(i,u)-F(j,t)) for i,j in zip(p[v::q],r[v::q]))
            assert cond<=2*total
            count+=1
    return count

def moments():
    count=0
    for i in range(1,31):
        for j in range(1,22):
            for t in (F(1,3), F(2,5),F(5,7)):
                p=[t,1-t]
                r=F(j,23)
                q=[r,1-r]
                u=[i,-2*i]
                v=[j-4,4*j]
                second=sum(a*b*(x+y)**2 for a,x in zip(p,u) for b,y in zip(q,v))
                var=lambda a,x:a[0]*a[1]*(x[0]-x[1])**2
                mu=sum(a*x for a,x in zip(p+q,u+v))
                assert second==mu*mu+var(p,u)+var(q,v)
                count+=1
    return count

if __name__=='__main__':
    a=[g() for g in (slant,squares,subgrid,moments)]
    print('SL seams, square, condition, independent',*a,'total',sum(a))
