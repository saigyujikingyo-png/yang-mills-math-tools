"""Finite tests for DS1, DS4--7. DFT only as finite algebra, no continuum quadrature."""
from fractions import Fraction as Q
from itertools import product
from math import pi, exp, sqrt, sinh
from cmath import exp as cexp
from random import Random

def norm(z):
    return z.real*z.real+z.imag*z.imag

def w2(p,q):
    x=sorted(p)
    y=sorted(q)
    i=j=0
    r=0.0
    a,b=x[0][1],y[0][1]
    while i<len(x) and j<len(y):
        v=min(a,b)
        r+=v*(x[i][0]-y[j][0])**2
        a-=v
        b-=v
        if a==0:
            i+=1
            if i<len(x):
                a=x[i][1]
        if b==0:
            j+=1
            if j<len(y):
                b=y[j][1]
    return sqrt(r)

def check(n,j,d,alpha,h):
    # 2-state positive real semigroup in the probability basis of counting measure
    c=1/sqrt(1+alpha**2)
    s=c*alpha
    mu=[j,j-d]
    p=[1/(1+exp(-d)),exp(-d)/(1+exp(-d))]
    q=[sqrt(x) for x in p]
    xy=list(product(range(2),repeat=2))
    v=[[c,s],[-s,c]]
    U=[[v[i][x]*v[i][y] for i in (0,1)] for x,y in xy]
    def lift(z):
        return [a*z[0]+b*z[1] for a,b in U]
    f=lift(q)
    g=lift([u*z for u,z in zip(mu,q)])
    b=lift([u**2*z for u,z in zip(mu,q)])
    assert min(f)>0
    score=[y/x for x,y in zip(f,g)]
    errors=[abs(sum(u**k*x*x for u,x in zip(score,f))-sum(u**k*x for u,x in zip(mu,p))) for k in (0,1,2)]
    diff=lift([2*sinh(h*u/2)*x/h for u,x in zip(mu,q)])
    errors.append(abs(sum((g[i]-diff[i])**2 for i in range(4))-
                      sum(x*(2*sinh(h*u/2)/h-u)**2 for u,x in zip(mu,p))))
    y=range(-n//2+1,n//2+1)
    W=[(1-(u/(n//2+1))**2)**2 for u in y]
    L=sqrt(sum(t*t for t in W))
    W=[t/L for t in W]
    k={a:sum(w*cexp(-2j*pi*a*u/n) for u,w in zip(y,W))/sqrt(n) for a in y}
    def shift(l):
        return k[(l+n//2)%n-n//2]
    def vec(r):
        return [sqrt(x)*shift(r-z) for z,x in zip(mu,p)]
    rows=[lift(vec(r)) for r in y]
    marks=[lift([z*t for z,t in zip(mu,vec(r))]) for r in y]
    def D(a,b):
        return abs(a[0]-b[0])+2*abs(a[1]-b[1])+abs(a[2]-b[2])
    def gram(i):
        return (sum(norm(t[i]) for t in rows),
                sum(t[i]*w[i].conjugate() for w,t in zip(rows,marks)),
                sum(norm(t[i]) for t in marks))
    residual=0
    deficit=0
    for i in range(4):
        e=gram(i)
        old=(f[i]**2,g[i]*f[i],g[i]**2)
        residual+=D(e,old)
        deficit+=sum(norm(b[i]-score[i]*a[i])/(1+score[i]**2) for a,b in zip(rows,marks))
    assert deficit<=residual+1e-12
    K=4 if n!=15 else 1
    trunc=lambda u:max(-K,min(K,u))
    cost=sum(norm(b[i]-trunc(r)*a[i]) for a,b,r in zip(rows,marks,y) for i in range(4))
    expected=sum((z-trunc(r))**2*norm(shift(r-z))*x for z,x in zip(mu,p) for r in y)
    errors.append(abs(cost-expected))
    for a,r in zip(rows,y):
        errors.append(abs(sum(map(norm,a))-sum(map(norm,vec(r)))))
    angle=sum(norm(t[i])*(score[i]-trunc(r))**2/(1+score[i]**2)
              for r,t in zip(y,rows) for i in range(4))
    assert angle<=2*(cost+residual)+1e-12
    B=K+1
    tail=[i for i in range(4) if abs(score[i])>B]
    mass=sum(gram(i)[0] for i in tail)
    assert mass<=(1+B*B)*angle+1e-12
    assert sum(g[i]**2 for i in tail)<=2*cost+2*K*K*mass+residual+1e-12
    dist=w2(list(zip(score,[x*x for x in f])),list(zip(mu,p)))
    assert max(errors)<1e-12
    return max(errors),len(tail),dist,sum(abs(t*t-x*z) for x,t,z in zip(f,g,b))

def exact():
    r=Random(314)
    for _ in range(12000):
        x,y,z,t=[Q(r.randrange(-24,25),r.randrange(1,14)) for _ in range(4)]
        assert (x-y*z)**2 <= (1+z*z)*(x*x+y*y)
        assert (t-z)**2*y*y <= 2*((x-t*y)**2+(x-z*y)**2)
        if abs(t)<=4 and abs(z)>=5:
            assert (t-z)**2*26>=1+z*z
    print("DS7 rational projections",12000)

if __name__=='__main__':
    exact()
    results=[check(n,j,d,a,h) for n,j,d,a,h in
             product((15,27,39),(-1,0,1,2),(1,2,3),(0.01,0.3,0.8,1.,2.,21.),(.05,.25))]
    e,t,w,s=zip(*results)
    assert sum(t)>0 and max(w)>.5
    print('DS1--6 cases',len(results),'max Plancherel and score errors',max(e),
          'finite W2 discrepancy',max(w),'tail records',sum(t),'DS5 defect',max(s))
