"""Finite algebra and numerical checks for O4, O6, O8, O13 and O16–22."""
from fractions import Fraction as F
from itertools import product
from math import atan, cos, exp, isclose, log, pi, sin, sqrt
import cmath
from random import Random

def ant(u,y):
    return 2*sqrt(y)-2*u*atan(sqrt(y)/u)

def simpson(f,n=512):
    return (f(0)+f(1)+sum((4 if i%2 else 2)*f(i/n) for i in range(1,n)))/(3*n)

def integrate(f,a,b,n=512):
    return (b-a)*simpson(lambda t:f(a+t*(b-a)),n)

def coefficient():
    # v=exp(t), use a symmetric interval and leave the far right tail
    # to pure exponential decay. Relative error test away from the endpoints.
    count=0
    for p in (1.0001,1.002,1.125,1.2,1.5,2,3,9,31):
        c=cos(pi/(2*p))
        y=(p-1)/(2*p)
        integral=integrate(lambda t:exp(t*(1+y))/(1+exp(t))**2,-96,96,4096)
        assert isclose(2*p*integral/(pi*c),(p-1)/(c*c),rel_tol=5e-11)
        count+=1
    return count

def fee_checks():
    # D takes decreasing step values. O5 by differences and integrated O4
    # by a different variable, v=u^2, with an exact primitive for the density.
    def prim(x):
        return atan(x)-x/(1+x*x)
    nb=0
    for p,a,r in product((1,1.05,1.25,1.5,2,2.2,3),(.5,1,2),(1.1,1.25,2,3)):
        b=r*a
        for x in (.5,2,8):
            phi=(ant(a**p,x)-ant(b**p,x))/pi
            diff=integrate(lambda w:w**(p-1)*2*p/pi*prim(sqrt(x)/w**p),a,b)
            assert abs(phi-diff)<1.e-9
            nb+=1
    return nb

def sharp():
    c=2/pi
    count=0
    for j in range(-70,71):
        tau=pi*j/143
        for l in (-32,-5,-.5,0,.5,5,32):
            t=cmath.exp(1j*tau)
            w=c*c*(l-cmath.log(t))**2/t
            x=t.real*w.real
            assert x>=-1 and isclose(x,c*c*((l*cos(tau)-tau*sin(tau))**2-tau*tau),abs_tol=1e-11)
            count+=1
    for i in range(1,1001):
        d=c/i
        rhs=d*i*i+d/sin((pi/2)*d/(1+d))**2
        assert rhs<=2*c*i+2
        assert abs(cos(pi/(2+2*d))-sin((pi/2)*d/(1+d)))<1e-15
    for i in (1,4,64,512):
        u=i
        w=100*i
        v=log(1+exp(-u)/w)+u-log(1+1/w)
        ratio=sqrt(w/(1+w))*v/u*c
        assert 0<c-ratio<2/i
    return count

def adaptive():
    count=0
    rng=Random(1729)
    for _ in range(10000):
        u=100*rng.random()
        d=rng.random()**3
        S=1+100*rng.random()
        delta=min(1.,exp(-u/4)+sqrt(d)/S)
        p=1+delta
        c=sin(pi*delta/(2*p))
        assert c>=.5*delta and delta>=sqrt(d)/S and delta>=exp(-u/4)
        assert c*exp(u-u/(4*p))>=.5*exp(u/2)
        assert delta*d/(c*c)<=4*S*sqrt(d)
        count+=1
    return count

def rational():
    # Construct increasing real lists at three lengths with exact comparison.
    # Moving the vacuum term checks Q, not only Q=0.
    rng=Random(316)
    examples=0
    for n in (5,9,20,40):
        for _ in range(20):
            t0=F(1,4)
            times=(F(1),F(2),F(3))
            Q=F(1,500)
            b=F(5,3)
            # Each W=U+tQ is a centered multiple of a denominator or its inverse.
            numbers=sorted(rng.randrange(-20,21) for i in range(n))
            mean=sum(numbers,F())/n
            arrays=[]
            for t in times:
                arrays.append([(F(k)-mean)/(100*t) for k in numbers])
            rows=[]
            for i,t in enumerate(times):
                a=b*t0/t+t*Q
                f=arrays[i]
                rows.append(([v+a for v in f],a))
                for j,s in enumerate(times):
                    if s<=t:
                        continue
                    g=arrays[j]
                    R=(s-t0)/(t-t0)
                    L=(R-1)*(b+(t+s-2*t0)*Q)
                    L2=(R-1)*b
                    df=[R*y+L-x for x,y in zip(f,g)]
                    dg=[R*x+L2-y for x,y in zip(f,g)]
                    assert min(df+dg)>0
                    rows.extend([(df,L),(dg,L2)])
                    vv=sum(x*x for x in f)
                    ww=sum(y*y for y in g)
                    fg=sum(x*y for x,y in zip(f,g))
                    assert fg*fg<=vv*ww
                    assert n*a*L>=vv-R*fg
                    assert n*L*L2>=R*(vv+ww)-(1+R*R)*fg
                    examples+=1
            for p,P in rows:
                for q,S in rows:
                    G=sum((x-P)*(y-S) for x,y in zip(p,q))
                    assert G+n*P*S==sum(x*y for x,y in zip(p,q))>=0
    r=F(7,3)
    old=(1-r**2/F(64))/(r-1)
    new=2*(1-r/F(8))/(r-1)
    assert (old,new)==(F(527,768),F(17,16))
    assert new-old==(1-r/F(8))**2/(r-1)
    return examples

def steps():
    rng=Random(139)
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))/len(x)
    def sub(x,y):
        return tuple(a-b for a,b in zip(x,y))
    def norm2(x):
        return dot(x,x)
    def tr(x,i,j,p):
        v=list(x)
        v[i],v[j]=x[i]+p*(x[j]-x[i]),x[j]+p*(x[i]-x[j])
        return tuple(v)
    for k in range(240):
        n=3+k%5
        f=tuple(F(rng.randrange(-7,8)) for i in range(n))
        x=f
        cost=loss=other=0
        for _ in range(2+k%11):
            i,j=rng.sample(range(n),2)
            p=F(rng.randrange(1,8),8)
            y=tr(x,i,j,p)
            loss+=norm2(x)-norm2(y)
            cost+=dot(f,sub(f,tr(f,i,j,p)))/(1-max(0,2*p-1))
            g=tr(f,i,j,F(1,2))
            other+=norm2(sub(f,g))*p/(1-p)
            x=y
        D=2*dot(f,sub(f,x))
        assert D==norm2(sub(f,x))+loss
        assert D*norm2(f)<=cost*(4*norm2(f)-D)
        assert D<=4*other
    # Stationary nonhomogeneous paths on equally likely states. Permute
    # two states only when they have at least one common report value.
    for k in range(320):
        n=17+k%5
        u=[rng.randrange(5) for _ in range(n)]
        a=[tuple(v if rng.random()<.85 else rng.randrange(5)
                 for j in range(3)) for v in u]
        err=[sum((v==i)!=(t==i) for v,row in zip(u,a) for t in row)
             for i in range(5)]
        perm=list(range(n))
        b=3+k%23
        for _ in range(b):
            for i in rng.sample(range(n),n):
                j=rng.randrange(n)
                if any(x==y for x,y in zip(a[perm[i]],a[perm[j]])):
                    perm[i],perm[j]=perm[j],perm[i]
                    break
        for i in range(5):
            misses=sum(v==i and u[w]!=i for v,w in zip(u,perm))
            assert misses<=min(u.count(i),b*err[i])
        z=rng.sample(range(-13,13),5)
        assert sum((z[v]-z[u[w]])**2 for v,w in zip(u,perm))<=4*sum(
            min(u.count(i),b*err[i])*z[i]**2 for i in range(5))
    return 240,320

if __name__=="__main__":
    print("OS1–6",steps())
    print("O6",coefficient(),"O4–5",fee_checks(),"O8",sharp(),"O13",adaptive(),"O16–22",rational())
