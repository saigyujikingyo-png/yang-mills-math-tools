"""Finite checks for SU, UW and QR. Does not sample four-dimensional fields."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import exp, log, pi, sqrt
from pathlib import Path
import re
import numpy as np

counts = Counter()
rng = np.random.default_rng(134501)


def ok(name, cond):
    if not np.all(cond):
        raise AssertionError(name)
    counts[name] += int(np.size(cond))


def near(name, a, b):
    ok(name, np.isclose(a, b, atol=3e-10, rtol=3e-9))


def kernel(n):
    x = rng.uniform(.01, 1.0, size=(n, n))
    h = (x+x.T)/(2*n)+np.diag(rng.uniform(-.9, .6, size=n))
    w, u = np.linalg.eigh(h)
    w = w - w[-1]
    def mat(t):
        res = (u*np.exp(t*w))@u.T
        ok("positive", res > 0)
        return res
    return mat, -w, u


def swap(a, b, eq, fails):
    # axes are x1,y1,x2,y2
    K = np.trace(a@b)
    g = np.sqrt(np.diag(a@b)/K)
    P = (a*b)/K
    F = P[:, :, None, None]*P[None, None, :, :]
    ac = a[:, :, None, None]*a[None, None, :, :]
    bc = b[:, :, None, None]*b[None, None, :, :]
    S = (0, 3, 2, 1)
    r = ac.transpose(S)/ac
    r2 = bc.transpose(S)/bc
    near("density", F.transpose(S), F*r*r2)
    Fd = F*r
    sqrt_r = np.sqrt(r)
    K2 = np.linalg.norm(a@b)**2
    near("glued", Fd.sum()*K*K, K2)
    mid = (F*sqrt_r).sum()*K
    ok("RA18", mid <= g@a@b@g+1e-10 <= 1+2e-10)
    gap = K/2*(F*sqrt_r*(1-sqrt_r)**2).sum()
    residual = mid-K2/K-gap
    if not eq:
        fails.append(abs(residual))
        return
    near("SU4", residual, 0)
    near("symmetry", (F*r*sqrt_r).sum(), mid/K)
    for eta, z in product((.03,.22,.67,.92),(.25,1.,2.,11.,100.)):
        ub = 2*(1-K2/K)/((1-eta)**2*z)+K2/(K*K*eta**2)
        ok("SU5", F[K*sqrt_r>=z].sum() <= ub+2e-10)
        ok("SU6", np.sum(F*np.minimum(1.,r*K*K/z**2)) <= ub+2e-10)


def window(mat, E, vec, v, w, R):
    T = mat(v)
    S = mat(w)
    U = mat(R)
    k = np.trace(T)
    g = np.sqrt(U.diagonal()/np.trace(U))
    A = np.sqrt(T.diagonal()/k)
    gap = T-S
    N = abs(gap)
    b = np.linalg.norm(N@g)
    d = 1-np.trace(T@S)/k
    ok("lower overlap", A@np.minimum(T,S)@A >= 1-d-1e-10)
    ok("UW1", b<=2*np.linalg.norm(A-g)+2*sqrt(1-(1-d)**2)+1.e-10)
    ok("UW2", b<=4*sqrt(2*d)+1.e-10)
    ep = np.exp(-v*E)-np.exp(-w*E)
    for alpha in (.01,.17,.4,exp(-1)-exp(-2),.75):
        p = ep>=alpha
        sub = vec[:,p]
        hit=(N@N@g > b*alpha*g)
        op = np.linalg.norm(sub[~hit,:],2)**2 if np.any(~hit) and np.any(p) else 0.
        ok("UW4", max(np.sum(g[hit]**2),op) <= b/alpha+1e-9)
        if not p.any():
            continue
        Psi=sub@rng.normal(size=(p.sum(),7))
        F0=np.linalg.norm(Psi,axis=1)/np.linalg.norm(Psi)
        ok("UW6", g@F0<=b/alpha+1.e-9)
        ok("UW6", np.sum(F0**4/g**2)>=(alpha/b)**2-1.e-9)
    ok("UW5", np.all(ep[(E>=2/w)&(E<=1/v)]>=exp(-1)-exp(-2)-1.e-10))


def families():
    fails=[]
    for n in range(2,10):
        for trial in range(7):
            mat, E, vec=kernel(n)
            for s in (.04,.65,2.5):
                a = mat(s)
                swap(a,a,True,fails)
                swap(a,mat(3*s),False,fails)
            for v,w in ((.05,.10),(.03,3.),(.5,10.),(.001,100.)):
                window(mat,E,vec,v,w,v+.5*w)
    ok("unequal fails", max(fails)>.01)
    print("unequal-arc maximum error of a false SU4 %.5g"%max(fails))


def spikes():
    # Same eigenvalues. Evaluate contractions in O(1) for two vector types.
    for h in (8,17,256,2**14,2**28):
        for c in (.5,1/h):
            for s,R in ((1.,2.),(1.,4.),(.7,1.)):
                zh=h+np.expm1(c*R)
                a,b=np.expm1(c*s),np.expm1(c*(R-s))
                for loc in (False,True):
                    d=(1-1/h if loc else 1/h)
                    l=(1-d)/(h-1)
                    r=np.array([sqrt(d),sqrt(l)])
                    g=np.sqrt((1+(zh-h)*r**2)/zh)
                    m=1+a*(r[0]*g[0]+(h-1)*r[1]*g[1])**2
                    # Enumerate equality patterns of [x,y,x',y'] including state 0.
                    eu=ey=coll=low=ery=el1=0.
                    for xx in product(range(5),repeat=4):
                        ids=list(dict.fromkeys(i for i in xx if i))
                        if ids != list(range(1,len(ids)+1)):
                            continue
                        mult=1
                        for k in ids:
                            mult*=h-k
                        x,y,z,w=xx
                        def v(i,j,a):
                            return (i==j)+a*r[int(i!=0)]*r[int(j!=0)]
                        den=v(x,y,a)*v(z,w,a)
                        mass=mult*den*v(x,y,b)*v(z,w,b)/zh**2
                        ratio=v(x,w,a)*v(z,y,a)/den
                        Y=zh*sqrt(ratio)
                        test=v(x,z,a)/g[int(x!=0)]/g[int(z!=0)]
                        el1+=mass*abs(Y-test)
                        eu+=mass
                        ey+=mass*Y
                        ery+=mass*Y**2
                        low+=mass*Y*(ratio<=.25)
                        coll+=mass*Y*(x==z)
                    near("partition",eu,1)
                    near("ratio2",ery,h+np.expm1(2*c*R))
                    if h==2**28:
                        ok("SU10/SU14", max(el1,abs(ey-m),abs(coll-1),abs(low-m+1))<.001)
                        if not loc:
                            near("same spectrum",m,1+a)
                        if loc:
                            ok("localized",m-1<=a*(exp(c*R/2)+sqrt(1+(zh-h)*l))**2/h+1e-15)
                    if c==.5 and s==1 and R==2 and h==2**28:
                        print("localized", loc,"m, EY, trimmed, collision, L1",
                              *(round(t,11) for t in (m,ey,low,coll,el1)))

def reports():
    for n in range(2,12):
        for _ in range(8):
            # Joint law of input x, target e and output t.
            r=rng.uniform(.01,1,(n,4))
            r/=r.sum()
            k=rng.uniform(.01,1,(n,7))
            k/=k.sum(axis=1,keepdims=True)
            P=r[:,:,None]*k[:,None,:]
            v=P.sum(axis=(1,2))
            m=P.sum(axis=(0,1))
            e=P.sum(axis=(0,2))
            post=P.sum(axis=0)
            C=post/e[:,None]
            true=P/post[None,:,:]
            i=np.log(r/v[:,None]/e[None,:])[:,:,None]
            it=np.log(C/m[None,:])[None,:,:]
            cond=np.log(true/(P.sum(axis=1)/m[None,:])[:,None,:])
            near("QR1 chain",i,it+cond)
            dec=rng.uniform(.01,1,(n,7))
            dec/=dec.sum(axis=0)
            Z=np.log(true/dec[:,None,:])
            near("QR1 decoder",(P*np.exp(i-it-Z)).sum(),1.)
            B=k.max(axis=0).sum()
            ok("QR2",(P*np.exp(i-Z)).sum()<=B+1e-10)
            q=rng.uniform(.01,1,7)
            q/=q.sum()
            cost=np.log(C.max(axis=0)/q)
            ok("QR3",(P*np.exp(i-Z-cost)).sum()<=1+1e-10)
            near("QR4 control",(P*C[None,:,:]/k[:,None,:]).sum(),1.)
            near("QR4 control",(P*q/m).sum(),1.)
            ok("QR5",(P*it).sum()<=log(B)+1e-10)
            near("QR9",(P*(i-it)).sum(),(P*Z).sum()-(P*np.log((P.sum(axis=1)/m)[:,None,:]/dec[:,None,:])).sum())
    for s in (.01,.5,1.,4.,10.):
        # Rectangular envelope, tails exact, no Gaussian quadrature.
        B=1+2/sqrt(2*pi)/s
        near("QR6",B,1+sqrt(2/pi)/s)
        for _ in range(21):
            u=rng.standard_normal(6)
            p=rng.uniform(.1,1.,size=6)
            p/=p.sum()
            b=p@(u*u)
            near("QR7",p@(.5*((u**2+s*s)/(b+s*s)-1+log(1+b/s**2))),log(1+b/s**2)/2)
    ok("QR8", (F(12,5)-F(9,16))**2>F(54,16))
    ok("QR8", (F(3)-F(9,16))**4>F(9*540,256))
    ok("QR8", F(12,5)**2/8==F(18,25))
    ok("QR8", (5-F(9,8))**2 > 2*F(12,5)**2)
    for _ in range(300):
        f=rng.uniform(-8,8,(10,8))
        p=rng.uniform(.1,1,(10,8))
        p/=p.sum(axis=1, keepdims=True)
        w=rng.uniform(.1,1,10)
        w/=w.sum()
        f=np.exp(f)
        f/=np.sum(f*p,axis=1,keepdims=True)
        den=w@p
        q=w@(p*f)
        l=np.ptp(np.log(f),axis=1)
        v=w@(l*l)
        ok("QR8 mixed",q@np.log(q/den)<=v/8+1e-10)
        ok("QR8 mixed",q@(np.log(q/den)**2)<=2*v+1e-10)


def caps():
    # S^3 first coordinate, integrate theta with a sine weight.
    theta=(np.arange(1500)+.5)*pi/1500
    x=np.cos(theta)
    p=2*np.sin(theta)**2/len(theta)
    near("sphere",p.sum(),1.)
    near("sphere",p@(x*x),.25)
    for n in (4,16,64,256,2**16,2**24):
        rho=n**(-.75)
        k=12*log(n)
        q=p*np.exp(k*(x-1))
        q/=q.sum()
        tau=q[x<.5].sum()
        ok("wrong cap",tau<exp(-k/4)/p[x>.75].sum())
        ok("QR11",n*rho*rho/4<1)
        lower=n*(2*rho/(3*pi*np.cosh(2)**2)-2*exp(4)*tau)
        upper=n*rho**2*(56+4*k*k*tau)/(1-rho)
        ok("QR12",upper>0)
        if n==2**24:
            # Omit common probability P(|Z|<=1) in lower until here.
            ok("separate",lower*(1-1.5*exp(-.5))>upper)
        for _ in range(25):
            z=rng.standard_normal(4)
            u=rng.normal(size=(3,4))
            u-=u.mean(axis=0)
            weights=rng.dirichlet(np.ones(3))
            ref=u.T@weights
            near("QR10",np.sum(ref**2),np.dot(ref,ref))
            ok("QR10", np.linalg.norm(ref)<=weights@np.linalg.norm(u,axis=1)+1e-10)
            ok("QR10",np.linalg.norm(ref-z)<=weights@np.linalg.norm(u-z,axis=1)+1e-10)


def docs():
    for path in Path(__file__).resolve().parent.glob("*.md"):
        for link in re.findall(r"\]\(([^)]+)\)",path.read_text()):
            ok("refs",(path.parent/link.split('#')[0]).is_file())


if __name__ == "__main__":
    families()
    spikes()
    reports()
    caps()
    docs()
    print("surgery134",sum(counts.values()),"finite comparisons",len(counts),"groups")
    print("No physical lower bound certified.")
