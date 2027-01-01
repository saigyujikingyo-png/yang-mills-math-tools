"""Finite positive kernels, one-sided path change and common-stencil tests."""
from math import ceil, pi, cos, log, exp, sqrt, cosh, isclose
import itertools as it
import numpy as np

def same(x,y):
    assert isclose(float(x),float(y),abs_tol=1e-9,rel_tol=1e-10),(x,y)

def paths(seed):
    rng=np.random.default_rng(seed)
    N=4
    P=np.array([1,3,9,27,81])
    def step():
        a=rng.uniform(.2,2.,(3,3))
        return a/a.sum(axis=0)
    def trial():
        return [rng.uniform(.2,1.8,3) for i in P]
    def exact():
        H=trial()
        b=np.zeros(N+1)
        v=0
        Z=H[-1].sum()
        for i in range(N,0,-1):
            H[i-1]=step()@H[i]
            b[i]=log(H[i-1][0])/float(P[i-1])**4
            H[i-1]/=H[i-1][0]
            v=81*v+b[i]
        same(log(Z),v+log(H[0].sum()))
        return Z,H[0].sum(),b,H[-1]
    zs,js,b,_=exact()
    zb,jb,c,last=exact()
    c=c/16
    B=(2*P[:-1]).astype(float)**4
    cost=16*log(zs)-log(zb)
    same(cost,B@(b[1:]-c[1:])+16*log(js)-log(jb))
    H=trial(); H[-1]=last
    J=H[0].sum()
    R=[]; T=[]; r=[]; g=trial()
    for i in range(N):
        M=step()*H[i+1][None,:]
        R.append(M/M.sum(axis=1)[:,None])
        T.append(step().T)
        r.append(np.log(M.sum(axis=1)/H[i])-B[i]*b[i+1])
    mgf=0.; eq=0.; et=0.; kl=0.; telescope=0.
    rows=[]
    for x in it.product(range(3),repeat=N+1):
        a=h=H[0][x[0]]/J; val=0.
        for i in range(N):
            a*=R[i][x[i],x[i+1]]
            h*=T[i][x[i],x[i+1]]
            val+=r[i][x[i]]
        eq+=a*val; et+=h*val
        rows.append((a,h,val))
        kl+=h*log(h/a)
        mgf+=a*exp(val)
        telescope+=a*(g[0][x[0]]-g[-1][x[-1]]-sum(
            g[i][x[i]]-R[i][x[i]]@g[i+1] for i in range(N)))
    same(telescope,0)
    same(log(zb),log(J)+B@b[1:]+log(mgf))
    assert log(mgf)>=max(eq,et-kl)-1e-9 and kl>0
    same(log(mgf)-eq,sum(a*log(mgf/exp(v)) for a,h,v in rows))
    same(log(mgf)-et+kl,sum(h*log(h*mgf/(a*exp(v))) for a,h,v in rows))

def det():
    for p,w,l in it.product([5,8,11,19],[1,2,3],[.05,.75,4.]):
        u=l+4
        rho=(sqrt(u)-sqrt(l))/(sqrt(u)+sqrt(l))
        k=ceil(p/w)
        def lam(t):
            return [l+2-2*cos(2*pi*w*i/t) for i in range(t)]
        def mean(t,f):
            return sum(map(f,lam(t)))/t
        for i in range(k):
            f=lambda a:((a-(u+l)/2)/2)**i
            same(mean(p,f),mean(2*p,f))
        if p%w==0:
            assert abs(mean(p,lambda x:f(x)*((x-(u+l)/2)/2))-
                       mean(2*p,lambda x:f(x)*((x-(u+l)/2)/2)))>1e-9
        assert abs(mean(p,log)-mean(2*p,log))/2<=2*rho**k/(k*(1-rho))+1e-12
    scaled=[]
    for p in [5,10,20,40]:
        t=1/p
        d=lambda n:sum(log(2*cosh(t)-2*cos(2*pi*i/n)) for i in range(n))/n
        scaled.append(p*abs(d(p)-d(2*p)))
    for x in scaled: same(x,log((1+exp(-1))/(1-exp(-1))))

def propagation():
    for k in range(1,12):
        a=[1+i*.5 for i in range(k)]
        eps=[exp(-4*i) for i in range(k)]
        mult=lambda m:(2*3**m)**4
        x=y=0
        for m in reversed(range(k)):
            x=a[m]*x+eps[m]
            y+=mult(m)*x
        z=sum(eps[j]*sum(mult(m)*np.prod(a[m:j]) for m in range(j+1)) for j in range(k))
        same(y,z)

if __name__=='__main__':
    for i in range(10): paths(i)
    det(); propagation()
    print("RG3-5: 10 paired flows, 243 paths each. WD1: 36 common stencils, 4 gap losses. WD3: 11 depths.")
