"""NOD. Finite tests only, no production-lattice data."""
import collections
from fractions import Fraction
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("Prebuilt Lean libraries required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    path = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    print(result.stdout, end="")
    result.check_returncode()
    proofs = re.findall(r"'Odd234\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Odd234\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 37
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)


err=collections.defaultdict(float)

counts=collections.Counter()

def check(label,x,y=0.,tol=3e-10):
    e=float(np.max(np.abs(np.asarray(x)-np.asarray(y))))
    assert np.isfinite(e) and e<tol,(label,e)
    err[label]=max(err[label],e)
    counts[label]+=1

def le(label,x,y,tol=3e-10):
    check(label,np.maximum(np.asarray(x)-np.asarray(y),0),tol=tol)

def four_corners(rng):
    # x,y,a0,a1,g0,g1. Different rest data for each of the two apertures.
    p=np.exp(rng.uniform(-5,5,size=(2,)*6))
    p/=p.sum()
    def marg(cols):
        return p.sum(axis=tuple(set(range(6))-set(cols)),keepdims=True)
    def info(x,y,a):
        return np.log(marg(x+y+a)*marg(a)/(marg(x+a)*marg(y+a)))
    X,Y,Z,G=[0],[1],[2,3],[4,5]
    J=info(X,Y,Z+G)
    J0=info(X,Y,Z)
    jp=J0-info(G,Y,Z)
    gap=float((p*J0).sum())
    upper=np.broadcast_to(J0,p.shape).copy()-info(G,Y,Z)
    Is=[]
    for i in (0,1):
        A=[2+i]
        D=Z+X+G[:i]
        g=[G[i]]
        q=info(g,Y,D)
        jp=jp+q
        L=info(g,[v for v in range(6) if v not in g+A],A)
        minus=info(g,[v for v in D if v not in A],A)+info(g,G[i+1:],D+Y)
        check("NOD5 shell",L,q+minus)
        upper+=L-minus
        ii=(p*L).sum(axis=tuple(set(range(6))-set(A)),keepdims=True)/marg(A)
        Is.append(ii)
    check("NOD5 two rows",J,jp)
    check("NOD5 four sides",J,upper)
    # Two private copies given the four public bits.
    idx=np.array(list(product(range(2),repeat=4)))
    x,y,u,v=idx.T
    marks=rng.integers(0,2,size=(2,2,2,2,2))
    pair=p/marg(Z+G)
    ll=pair[x,y]*pair[u,v]
    lx=pair[x,v]*pair[u,y]
    w=(ll-lx)/(ll+lx)
    check("NOD2 signs",w,-w[8*x+4*v+2*u+y])
    eta=np.sum(ll*(w-marks[x])**2,axis=0)
    errmark=float((eta*marg(Z+G)).sum())
    for t in (-1.,0.,.33,1.,2.):
        r0=pair.sum(1,keepdims=True)*pair.sum(0,keepdims=True)
        a=marks[:,None]*(J<=t)*pair/r0
        K=a[x,y]*a[x,v]*a[u,y]*a[u,v]*r0[x,y]*r0[u,v]
        low=(a*r0).sum(axis=(0,1))
        le("NOD3 Jensen",low**4,K.sum(axis=0))
        check("NOD3 odd cancellation",(w*K).sum(axis=0))
        le("NOD3 cap",K.sum(axis=0),math.exp(2*t)*eta)
        le("NOD3 truth",np.sum((J<=t)*p*marks[:,None]),math.exp(t/2)*errmark**.25)
        if t>0:
            le("NOD6 clipped union",np.sum(p*marks[:,None]),
               math.exp(t/2)*errmark**.25+(gap+8/math.e)/t+
               sum(np.sum(p*np.minimum(1,m/t)) for m in Is))

def project_group(p,groups):
    _,key=np.unique(groups,axis=0,return_inverse=True)
    key=key.ravel()
    R=np.eye(int(max(key)+1))[key]
    W=R/p.dot(R)[None,:]
    return W@(R.T*p[None,:])

def finite_projection(rng):
    # g0 and g1 are unobserved bits, two auxiliary independent heat noises.
    # Shell s, hidden private bit h, observed v0, v1, free n0, n1.
    rows=np.array(list(product((0,1),repeat=6)))
    s,h,v0,v1,n0,n1=rows.T
    u0,u1=v0^n0,v1^n1
    energy=rng.uniform(-1.5,1.5,(2,2,2,2))[s,h,u0,u1]
    e=math.exp(-rng.uniform(.05,2))
    base=(1+e*(-1.)**n0)*(1+e*(-1.)**n1)
    p=base*np.exp(energy)
    p/=p.sum()
    F=rng.normal(size=(2,2,2,2))[s,h,u0,u1]
    projection=project_group(p,rows[:,[0,2,3]])
    pred=project_group(p,rows[:,[2,3]])
    right=projection@F
    left=pred@F
    all_cols=[pred]
    for j in [1,4,5]:
        M=project_group(base, np.delete(rows,j,axis=1))
        C=np.exp(-energy[:,None])*(np.eye(len(s))-M)
        all_cols.append(C)
        check("NOD10 zero centre",projection@C)
    A=np.concatenate(all_cols,axis=1)
    residual=F-A@rng.normal(size=A.shape[1])
    check("NOD12 trial",p@(residual**2),
          p@((right-left)**2)+p@((pred@residual)**2)+
          p@((residual-projection@residual)**2))
    coeff=np.linalg.lstsq(A*np.sqrt(p[:,None]),F*np.sqrt(p),rcond=1e-11)[0]
    check("NOD13 infimum",F-A@coeff,right-left)

def heat_sphere(lam):
    # Haar on S^3 for q0=x. The class functions are expanded in U_l(x).
    # p(u|sign) proportional to exp(lam * sign * u0).
    n,L=100,21
    theta=np.pi*np.arange(1,n+1)/(n+1.)
    x=np.cos(theta)
    w=2*np.sin(theta)**2/(n+1.)
    U=np.ones((L,n))
    grad=np.zeros_like(U)
    U[1]=2*x
    grad[1]=2
    for j in range(2,L):
        U[j]=2*x*U[j-1]-U[j-2]
        grad[j]=2*U[j-1]+2*x*grad[j-1]-grad[j-2]
    p=np.exp(lam*x)
    p/=p@w
    coef=U@(p*w)
    check("NOD8 finite harmonic",coef@U,p)
    rates=np.arange(L)*(2+np.arange(L))
    def data(t):
        h=coef*np.exp(-rates*t)
        q=h@U
        q1=h@grad
        m=(q+q[::-1])/2
        m1=(q1-q1[::-1])/2
        I=(q*np.log(q/m))@w
        return I,(q*(1-x*x)*(q1/q-m1/m)**2)@w
    T=1.25
    tt,wt=np.polynomial.legendre.leggauss(96)
    Q=sum(a*T/2*data((1+t)*T/2)[1] for t,a in zip(tt,wt))
    check("NOD8 sphere dissipation",data(0)[0]-data(T)[0],Q)
    tail=sum((j+1)**2*math.exp(-2*j*(j+2)*T) for j in range(1,20))
    le("NOD9 one-site tail",data(T)[0],tail)
    le("NOD9 tail constant",tail,5*math.exp(-6*T))
    # D_e log p = -sign * lam * u_vector. Trial b=b0*v_vector;
    # a=c*sign*u_vector. Exact evaluation over n uses just z^3 and z^8.
    from numpy.polynomial import Polynomial as Poly
    z=Poly([0,1])
    b0,c=.25,-.48
    integrated=0.
    uncorrected=0.
    for sign in (-1,1):
        ps=np.exp(sign*lam*x)
        ps/=ps@w
        for xx,ww in zip(x,ps*w/2):
            A=-sign*(lam+c*math.exp(-lam*sign*xx))
            B=-b0+sign*c*math.exp(-lam*sign*xx)*z**3
            direct=(1-xx**2)*(A*A+2*A*B*z**3)+B**2*(.75+(.25-xx**2)*z**8)
            integral=0.
            for j,h in enumerate(direct.coef):
                integral+=h*((-math.expm1(-j*T)/j) if j else T)
            integrated+=ww*integral
            uncorrected+=ww*(lam**2*(1-xx**2))*T
    le("NOD11 group trial",Q,integrated)
    le("NOD11 uncorrected",Q,uncorrected)

def heat_moments():
    from functools import lru_cache
    @lru_cache(maxsize=None)
    def coeff(h):
        l=sum(h)
        p={}
        if l==0:
            return {0:Fraction(1)}
        for i,u in enumerate(h):
            if u<2:
                continue
            hh=list(h)
            hh[i]-=2
            for n,q in coeff(tuple(hh)).items():
                p[n]=p.get(n,Fraction())+u*(u-1)*q/(l*(l+2)-n)
        p[l*(l+2)]=int(not any(h[1:]))-sum(p.values(),Fraction())
        return p
    for h in product(range(9),repeat=4):
        if sum(h)>8:
            continue
        p=coeff(h)
        if any(x%2 for x in h):
            Haar=Fraction()
        else:
            Haar=Fraction(math.prod(math.prod(range(1,x,2)) for x in h),
                          math.prod(range(4,sum(h)+4,2)))
        assert p.get(0,0)==Haar and sum(p.values())==int(not any(h[1:]))
        counts["NOD15 rational moments"]+=1
    for z in (.01,.1,.25,.5,.8,.9,1.):
        def val(h):
            return sum(float(v)*z**m for m,v in coeff(h).items())
        check("NOD15 first",val((1,0,0,0)),z**3)
        check("NOD15 second",val((2,0,0,0)),(1+3*z**8)/4)
        for h in product(range(4),repeat=4):
            if sum(h)>5:
                continue
            check("NOD15 sphere",val(h),sum(val(tuple(np.add(h,d))) for d in 2*np.eye(4,dtype=int)))

def heatbath(rng):
    bits=np.array(list(product((0,1),repeat=8)))
    b=bits*2-1
    weights=rng.uniform(-1.,1.,size=8)
    B=np.array([4])
    p=np.exp((b*np.roll(b,1,axis=1))@weights+rng.uniform(-.8,.8)*b[:,0])
    p/=p.sum()
    def L(fix):
        return sum(project_group(p,b[:,sorted(set(range(i,8,2)).union(fix))]) for i in (0,1))/2
    P=L([])
    Ps=L(B)
    right=project_group(p,b[:,B])
    F=b[:,0]*(weights[0]*b[:,1]+weights[7]*b[:,-1])
    F=F-p@F
    G,Gr=F.copy(),F.copy()
    X,Xr=.1*F,.1*F
    for t in (.25,-.85,1.5):
        G=P@G
        Gr=Ps@Gr
        X+=t*G
        Xr+=t*Gr
        check("NOD18 propagation",G,Gr)
    check("NOD18 projection",right@X,right@F)
    check("NOD18 energy",p@(X**2),p@((right@F)**2)+p@((X-right@F)**2))
    for deg,delta in ((3,.25),(8,.1),(32,.01),(64,.01)):
        y=np.linspace(0,1-delta,240)
        coef=np.zeros(deg+1)
        coef[-1]=1
        q=np.polynomial.chebyshev.chebval(2*y/(1-delta)-1,coef)
        q/=np.polynomial.chebyshev.chebval((1+delta)/(1-delta),coef)
        le("NOD19 filter",q*q,4*math.exp(-4*deg*math.sqrt(delta)))

def scalar_tests():
    for k in (2,3,4,6,8,16,32):
        n=4*k
        theta=math.log(k)/(2*k)
        m=2*math.sinh(theta/2)
        Q=(2+m*m)*np.eye(n)-np.roll(np.eye(n),1,0)-np.roll(np.eye(n),-1,0)
        C=np.linalg.inv(Q)
        rho=2*k/(1+k*k)
        check("NOD20 correlation",C[0,n//2]/C[0,0],rho)
        ee=np.linalg.eigvalsh(Q)
        check("NOD20 gap",ee[0],m*m)
        check("NOD20 colour",(1-np.linalg.norm(Q[::2,1::2]/(2+m*m),ord=2))/2,m*m/(4+2*m*m))
        S=np.array([[1,rho],[rho,1]])
        R=np.array([[1,-rho],[-rho,1]])
        aff=np.linalg.det(S)**(-.25)*np.linalg.det(R)**(-.25)*np.linalg.det(
            (np.linalg.inv(S)+np.linalg.inv(R))/2)**(-.5)
        check("NOD21 affinity",aff,math.sqrt(1-rho*rho))
        le("NOD21 aggregate",aff**(k**3),math.exp(-k**3*rho**2/2))
    for side in (3,4):
        grid=np.array(list(product(range(side),repeat=4)))
        n=len(grid)
        diff=np.abs(grid[:,None,:]-grid[None,:,:])
        adj=(np.minimum(diff,side-diff).sum(2)==1).astype(float)
        A=(grid[:,0]==0)
        G=(grid[:,0]==1)&(grid[:,1]==0)
        S=(grid[:,0]==2)&(grid[:,1]==2)
        for m in (0.,.3,1.):
            Q=(8+m*m)*np.eye(n)-adj
            C=np.zeros_like(Q)
            C[np.ix_(~A,~A)]=np.linalg.inv(Q[np.ix_(~A,~A)])
            def logd(M,keep):
                return np.linalg.slogdet(M[np.ix_(keep,keep)])[1]
            twoI=logd(C,G)+logd(C,S)-logd(C,G|S)
            rows=[~(A|G),~(A|S),~A,~(A|S|G)]
            check("NOD22 determinant",twoI,sum(a*logd(Q,d) for a,d in zip((1,1,-1,-1),rows)))
            j=np.arange(1,700)
            loops=np.zeros(len(j))
            for coeff,d in zip((-1,-1,1,1),rows):
                eig=np.linalg.eigvalsh(adj[np.ix_(d,d)])/(8+m*m)
                loops+=coeff*(eig[:,None]**j[None,:]).sum(axis=0)
            le("NOD22 nonnegative",0,loops)
            check("NOD22 loops",twoI,(loops/j).sum())

def marked_mixtures(rng):
    for r in range(1,8):
        # Hidden labels 1..r give independent, equally distributed one-row readings.
        p=rng.uniform(size=r)
        p*=rng.uniform(.15,1.)/p.sum()
        q=rng.uniform(size=(r,6))
        q/=q.sum(axis=1)[:,None]
        joint=(q.T*p)@q
        for sel in product((0.,1.),repeat=6):
            sel=np.array(sel)
            low=q@sel
            check("NOD14a joint",sel@joint@sel,p@(low**2))
            le("NOD14b weighted",(p@low)**2,p.sum()*(sel@joint@sel))
        # Marginal tails alone do not square if the two row laws are swapped.
        a=np.array([.02,.98])
        le("NOD14b different laws",np.dot(a,1-a)/2+.2,a.mean()**2)

def quaternion_tests(rng):
    def unit():
        a=rng.normal(size=4)
        return a/np.linalg.norm(a)
    def inv(u):
        return np.r_[u[0],-u[1:]]
    def mul(x,y):
        a,b=x[1:],y[1:]
        return np.r_[x[0]*y[0]-a@b,x[0]*b+y[0]*a+np.cross(a,b)]
    def shift(x,g,h):
        return mul(mul(g,x),inv(h))
    def force(u,p,b):
        y=mul(u,inv(p.sum(axis=0)))
        return b*y[0],-b*y[1:]
    for _ in range(48):
        g,h,u,n=[unit() for _ in range(4)]
        v=mul(u,n)
        p=np.array([mul(unit(),mul(unit(),unit())) for _ in range(6)])
        b=rng.uniform(.1,1.1)
        z=rng.uniform(.1,.9)
        gp=np.array([shift(y,g,h) for y in p])
        gu=shift(u,g,h)
        gn=shift(n,h,h)
        gv=shift(v,g,h)
        check("NOD16 report",mul(gu,gn),gv)
        l,F=force(u,p,b)
        gl,GF=force(gu,gp,b)
        check("NOD16 six faces",gl,l)
        check("NOD16 adjoint",GF,shift(np.r_[0,F],g,g)[1:])
        def residual(y,V,P,score,local):
            a=mul(y-z**3*V,inv(P[0]))[1:]
            return score-math.exp(-local)*a
        r=residual(u,v,p,F,l)
        gr=residual(gu,gv,gp,GF,gl)
        check("NOD16 covariant trial",gr,shift(np.r_[0,r],g,g)[1:])
        for D in (2,4,8,12):
            trunc=sum((-l)**j/math.factorial(j) for j in range(D+1))
            bound=math.exp(6*b)*(6*b)**(D+1)/math.factorial(D+1)
            le("NOD16 exponential",abs(math.exp(-l)-trunc),bound)

def main():
    rng=np.random.default_rng(234001)
    for _ in range(100):
        four_corners(rng)
    for _ in range(12):
        finite_projection(rng)
        heatbath(rng)
    for lam in (.12,.25,.5,1.,1.75,2.5):
        heat_sphere(lam)
    heat_moments()
    scalar_tests()
    marked_mixtures(rng)
    quaternion_tests(rng)
    for name in sorted(counts):
        print(f"{name:32s} {counts[name]:5d} {err[name]:.4g}")
    print("maximum residual or excess over an upper bound",max(err.values()))

if __name__=="__main__":
    if sys.argv[1:] not in ([],["--lean"]):
        raise SystemExit("Usage: python3 -IB check.py [--lean]")
    main()
    if "--lean" in sys.argv:
        lean()

