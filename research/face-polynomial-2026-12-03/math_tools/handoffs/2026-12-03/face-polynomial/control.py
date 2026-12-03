"""Exact row checks and replayable synthetic controls. No fitting or optimization on archive."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import isqrt, factorial, ceil, log, cosh, exp, sqrt, pi, sin
import argparse,json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def root(q):
    a=10**20
    b=isqrt(q.numerator*a*a//q.denominator)
    return F(b+int(b*b*q.denominator!=q.numerator*a*a),a)

def expup(x):
    # Exponential upper bound, by reduction, geometric tail and squaring.
    assert x>=0
    steps=0
    while x>1:
        x/=2
        steps+=1
    ans=sum(x**i/factorial(i) for i in range(23))+x**23/factorial(23)/(1-x/24)
    return ans**(1<<steps)

def cutoff(M,beta,eps):
    assert M>=1 and beta>=0 and 0<eps<=1
    choices=[F(i,20) for i in range(21,65)]
    def start(t):
        b=float(beta)
        y=log(float(t))
        j=0
        while True:
            l=(2*j+1)*(2*j+2)*(4*j+3)//6
            if log(6*M*l)+log(j+2)/2+b*(cosh(y)-1+(cosh(4*y)-1)/2)-(j+1)*y<=log(eps.numerator)-log(eps.denominator):return j,t
            j+=1
    j,t=min(map(start,choices))
    x=beta*((t+1/t)/2-1+((t**4+t**-4)/2-1)/2)
    u=root(F(j+2))*expup(x)/t**(j+1)
    l=(2*j+1)*(2*j+2)*(4*j+3)//6
    assert u<=1 and 6*M*l*u<=eps
    return [M,str(beta),str(eps),j,str(t),ceil(10**12*6*M*l*u/eps)]

def pairs():
    total=0
    for x,y,z in product(range(-7,8),repeat=3):
        a=x*x-2*y*y+z*z
        b=2*y*(x-z)
        area=x*z-y*y
        v=x*x+y*y
        w=y*y+z*z
        q=a*a+b*b
        assert q==(v-w)**2+4*area*area
        assert q==(v+w)**2-4*(x*y+y*z)**2
        assert q>=4*area*area
        total+=1
    return total

def cycles():
    count=0
    for n in range(3,8):
        for x in product((-1,0,1),repeat=n):
            D=sum(t*t for t in x)
            if not D:continue
            def c(k):return sum(x[j]*x[(j+k)%n] for j in range(n))
            for j in range(1,n):
                area=sum(x[i]*x[(i+j+1)%n]-x[(i+1)%n]*x[(i+j)%n] for i in range(n))
                assert area==c(j+1)-c(j-1)
                assert area**2<=4*(D**2-c(1)**2)
                count+=1
    return count

def h(z):return ((z+1)*(z+2)*(2*z+3))//6
def mixed():
    cases=0
    for n in range(1,8):
        for j in (0,1,4,9):
            u=F(1,17*n*h(2*j))
            val=0
            for word in product(range(4),repeat=n):
                if not any(word):continue
                val+=h(2*j)**sum(x!=0 for x in word)*u**sum((0,1,1,2)[x] for x in word)
                cases+=1
            assert val==(1+h(2*j)*(2*u+u*u))**n-1
            assert val<=6*n*h(2*j)*u
    return cases

def moments(a):
    if any(k%2 for k in a):return F(0)
    v=F(1)
    for k in a:
        for j in range(k//2):v*=F(2*j+1,2)
    return v/factorial(1+sum(a)//2)

def exact_haar():
    # x_0^2 as a multiplier in the low-degree 1,x_0,...,x_3 basis on S^3.
    idx=[(0,)*4]+[tuple(int(i==j) for j in range(4)) for i in range(4)]
    diag=[]
    for p in idx:
        for q in idx:
            z=tuple(a+b for a,b in zip(p,q))
            den=moments(z)
            num=moments((z[0]+2,*z[1:]))
            if p==q:diag.append(num/den)
            else:assert num==den==0
    assert diag==[F(1,4),F(1,2),F(1,6),F(1,6),F(1,6)]
    # Real test Z = (p^2 - q^2, 2pq) on three disjoint Haar plaquettes.
    v2,v4=F(1,4),F(1,8)
    # v^T Z v - w^T Z w, v=2(p,q), w=2(q,r), divided by 4
    gain=2*v4+2*v2**2-(v2**2-v4)
    assert gain==F(7,16)
    return [[str(x) for x in diag],str(gain)]

def bare():
    rows=[]
    for beta in [F(2),F('2.299188'),F('2.510363'),F(3),F(32),F(10**7)]:
        c=3*beta**2/((4+6*beta)*(3+12*beta))
        lam=(beta-F(3,2))/(beta+2)
        b=4*beta*(1-2*lam*(1-F(3,2)/beta)+lam**2)+8*lam**2+24+64/beta+64/beta**2
        assert b==44-49/(beta+2)+64/beta+64/beta**2 <80 and c>=F(1,36)
        q=c/(b+c)
        assert q>=F(1,2881)
        for n in (1,2,4):
            l=max(1,isqrt(int(beta*F(1,2881)**n/60)))
            f=F(1,2881)**(2*n)/123120
            t=F(2,513)*F(1,2881)**n/beta if l==1 else f
            assert t>=f
            rows.append([str(beta),n,l,str(q),str(t)])
    return rows

def profiles():
    import numpy as np
    rng=np.random.default_rng(120312)
    worst=0.
    for k in (2,3,5,8,12,17,32,64):
        r=np.arange(k)[None,:]-np.arange(k)[:,None]
        b=np.where(r%2!=0,2/(pi*np.where(r==0,1,r)),0)
        assert np.linalg.norm(b,ord=2)<=1+2.e-14 and np.max(abs(b+b.T))==0
        for _ in range(9):
            a=rng.normal(size=k+1)
            x,y=a[:-1],a[1:]
            H=np.outer(x,x)-np.outer(y,y)
            v=np.abs(np.linalg.eigvalsh(H)).sum()
            u=np.linalg.norm(x-y)*np.linalg.norm(x+y)
            worst=max(worst,abs(v-u)/(1+u))
            assert v>=2*abs(x@b@y)-1.e-10
    assert worst<1.e-11
    out=[]
    for d in (0.,.01,.1,1.,4.):
        c=lambda r:exp(-d*r*r/2)
        w=lambda k:2/pi*sum((1-r/k)*(c(r-1)-c(r+1))/r for r in range(1,k,2))
        ans=2/pi*(1-2*sum(c(2*j)/(4*j*j-1) for j in range(1,1001))) if d else 0.
        seq=[w(n) for n in (4,16,128,4096)]
        assert max(seq)<=ans+1.e-13 and ans-seq[-1]<.001
        out.append([d,round((1-c(2))/2,9),*[round(a,9) for a in seq],round(ans,9)])
    return out

def data():
    assert sum(F(2**i,factorial(i)) for i in range(7))>F(125,17)
    q=F(1,2881)
    return dict(triples=pairs(),cycles=cycles(),mixed=mixed(),haar=exact_haar(),bare=bare(),profiles=profiles(),
                cutoff=[cutoff(6*n**3,b,e) for n,b in [(4,F('2.299188')),(6,F('2.510363')),(12,F('2.299188')),(32,F(8)),(128,F(32)),(4096,F(64))]
                        for e in [F(1,1000000),q**2/3600,q**8/3600]])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--cut',nargs=3,metavar=('M','BETA','EPS'))
    a=p.parse_args()
    if a.cut:print(cutoff(int(a.cut[0]),F(a.cut[1]),F(a.cut[2])))
    else:print(json.dumps(data(),indent=2))

