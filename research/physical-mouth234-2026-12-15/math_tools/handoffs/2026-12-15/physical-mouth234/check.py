"""Offline checks of the MTX finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Mouth234\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Mouth234\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 37
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)




errors = []
def eq(x, y=0, tol=4.e-11):
    r = float(np.max(np.abs(np.asarray(x)-np.asarray(y))))
    errors.append(r)
    assert r < tol, (r, tol)


def segments(seed):
    """Check the two-direction transfer bounds with an actual PSD matrix."""
    rng = np.random.default_rng(seed)
    d = 5 + seed % 5
    R = rng.uniform(.04, 1, (d,d))
    K = R @ R.T
    K /= np.linalg.eigvalsh(K)[-1]
    h = K @ K
    z = np.sum(h*h)
    xi = rng.random(d) ** 3
    r = 1+seed%3
    parts = np.arange(d) % r
    for i in range(r):
        xi[parts == i] /= np.linalg.norm(xi[parts == i])
    P = h*h/z
    q = xi[:,None]*h*xi[None,:]/r
    for epsilon in [.005,.1,.4,1]:
        mark = (xi**2 >= epsilon*np.diag(K)/np.trace(K))
        F0 = rng.uniform(size=(d,d))
        for event in (F0,1-F0,F0>.8,F0<.04):
            p = np.sum(P*mark[:,None]*event)
            qf = np.sum(q*event)
            assert qf <= math.sqrt(epsilon)+math.sqrt(z*p)+1e-14
            assert p <= (P*(mark[:,None]!=mark[None,:])).sum()+r*np.trace(K)*qf/(epsilon*z)+1e-14


def chain(seed):
    """Probability table conditioned on fixed A; X,Y are exterior and G the mouth."""
    rng = np.random.default_rng(seed)
    n = 2+seed%4
    tab = np.exp(rng.uniform(-3, 3, (n,n,n,n)))
    tab /= tab.sum()
    def m(indices):
        return tab.sum(axis=tuple(i for i in range(4) if i not in indices), keepdims=True)
    def info(a,b,c):
        return np.log(m(a+b+c)*m(c)/(m(a+c)*m(b+c)))
    x,y,g,h=(tuple([i]) for i in range(4))
    J = info(x,y,g+h)
    G = info(x,y,())
    L0,L1=info(g,x+y+h,()),info(h,x+y+g,())
    lost = [info(g,x,()),info(g,h,x+y),info(h,x+g,()),info(h,(),x+y+g),
            info(g+h,y,())]
    eq(J,G+L0+L1-sum(lost))
    for val in lost+[G,L0,L1,J]:
        eq((tab*np.exp(-val)).sum(),1)
        assert (tab*np.maximum(0,-val)).sum() <= 1/math.e


def rational():
    """All entries below are rational, including the correction and the adjoint."""
    count = 0
    for jj,jd,dd in product(range(-5,6),repeat=3):
        assert -jj-2*jd-dd+jj+2*jd == -dd
    for h,g in product(range(-6,7),repeat=2):
        for j in range(1,21):
            a=F(j,21)
            l=a/(1-a)
            assert 2*a*h*g-a*(1-a)*g*g-l*h*h == -l*(h-(1-a)*g)**2
            count+=1
    assert count==3380
    for n in range(1,10):
        for k in range(n+1,19):
            a,b=F(k,5),F(n,5)
            l=a/b-1
            assert l/(1+l)*a*a-l*b*b==(a-b)**2
    # EXI9: signs cannot be discarded for the signed inlet.
    assert F(4,10)**2/F(14,10)+F(4,10)**2/F(6,10)==F(8,21)>F(1,6)
    # Telescope the unnormalized three hidden-coordinate density.
    for z in range(1,28):
        vals = list(product(range(3),repeat=3))
        w={x:F(1+sum((i+z)*(y+z)**2 for i,y in enumerate(x))%29) for x in vals}
        u={x:F((x[0]*7+x[1]+z*x[2])%13-6) for x in vals}
        m=sum(w[x]*u[x] for x in vals)/sum(w.values())
        raw={x:w[x]*(u[x]-m) for x in vals}
        cur=raw.copy()
        acc={x:F(0) for x in vals}
        for i in range(3):
            nxt={x:sum(cur[x[:i]+(j,)+x[i+1:]] for j in range(3))/3 for x in vals}
            diff={x:(cur[x]-nxt[x])/w[x] for x in vals}
            for x in vals:
                assert sum(diff[y]*w[y] for y in (x[:i]+(j,)+x[i+1:] for j in range(3)))==0
                acc[x]+=diff[x]
            cur=nxt
        assert all(u[x]-m==acc[x] for x in vals)
    print("MTX12/15/19 rational",1331,count,"private telescopes",27*27)


def quaternion(r, g):
    s = np.dot(r[1:],g[1:])
    return np.r_[r[0]*g[0]-s,r[0]*g[1:]+g[0]*r[1:]+np.cross(r[1:],g[1:])]


def group_check(seed):
    rng=np.random.default_rng(seed)
    u,v,z=rng.normal(size=(3,4))
    u,v,z=(x/np.linalg.norm(x) for x in (u,v,z))
    kappa=lambda x: 2+float(x@z)
    w=lambda x: 2+float(x[1])
    T=lambda x,y: w(x)*kappa(quaternion(x*np.array([1,-1,-1,-1]), y))
    for i in range(1,4):
        def move(x,s):
            t=np.zeros(4)
            t[0],t[i]=math.cos(s),math.sin(s)
            return quaternion(t,x)
        # Independent second derivatives of theta by exact cosine identities.
        J=lambda s: T(move(u,s),v)
        D=lambda s: T(u,move(v,s))
        E=lambda s: T(move(u,s),move(v,s))
        eq(E(.37)/w(move(u,.37)),E(0)/w(u))
        # w and kappa affine so J has frequency up to 2.
        def deriv2(f):
            v0=f(0)
            v1=(f(math.pi/2)+f(-math.pi/2))/2
            v2=f(math.pi)
            c1=(v0-v2)/2
            c2=(v0+v2-2*v1)/4
            return -c1-4*c2
        jd=(T(move(u,math.pi/2),move(v,math.pi/2))-
            T(move(u,-math.pi/2),move(v,math.pi/2))-
            T(move(u,math.pi/2),move(v,-math.pi/2))+
            T(move(u,-math.pi/2),move(v,-math.pi/2)))/4
        # J may have harmonic 2, evaluate JD by differentiating D then J at 0.
        def dv(s):
            x=move(u,s)
            return (T(x,move(v,math.pi/2))-T(x,move(v,-math.pi/2)))/2
        jd_direct=(dv(math.pi/2)-dv(-math.pi/2))/2
        eq(jd,jd_direct)
        jd=dv(math.pi/4)-dv(-math.pi/4)+(1-math.sqrt(2))*jd_direct
        eq(-deriv2(E)+deriv2(J)+2*jd,-deriv2(D))

def heat(seed):
    """Radial heat on S^3, density p(x|S) linear in first two characters.
    Feynman--Kac lower with all s points quadrature, no simulated posterior data.
    """
    a = np.arange(1,121)*math.pi/121
    x=np.cos(a)
    wt=2*np.sin(a)**2/121
    eq(wt.sum(),1)
    p=(seed%7+1)/9.
    amp=(-.55-.003*seed, .36+.003*seed)
    amp2=(.025*(seed%4),-.03*(seed%3))
    avg=(p*amp[0]+(1-p)*amp[1],p*amp2[0]+(1-p)*amp2[1])
    def score(s,c,d):
        y=c*np.exp(-3*s)
        z=d*np.exp(-8*s)
        f = 1+y*x+z*(4*x*x-1)
        return f,(y+8*z*x)/f
    def info(t):
        f0,_=score(t,*avg)
        return sum(pp*wt@(f*np.log(f/f0)) for pp,f in
                   zip((p,1-p),(score(t,c,d)[0] for c,d in zip(amp,amp2))))
    T=1.1+.076*seed
    nodes,omega=np.polynomial.legendre.leggauss(70)
    t=T*(nodes+1)/2
    costs=0
    for s,h in zip(t,omega*T/2):
        g,j=score(s,*avg)
        for pr,c,d in zip((p,1-p),amp,amp2):
            f,k=score(s,c,d)
            costs+=h*pr*wt@(f*(1-x*x)*(k-j)**2)
            eq(wt@f,1)
    eq(info(0)-info(T),costs)
    assert info(T)<=5*math.exp(-6*T)
    # Exact lower test in a separate radial model: choose bias difference
    # equal to gradient of linear x. Feynman--Kac via Jacobi eigensystem,
    # integrated independently with Gauss nodes; only discretisation floats.
    n=28
    basis=np.sin(np.arange(1,n+1)[:,None]*a[None,:])/np.sin(a)
    eq((basis*wt)@basis.T,np.eye(n))
    zeta=.3+.1*seed
    pot=(.1+seed/20)**2*(1-x*x)
    lim=np.arange(n)*(np.arange(n)+2)
    P=(basis*(wt*pot))@basis.T
    mat=np.diag(lim)+zeta*P
    vals,Q=np.linalg.eigh(mat)
    coeff=lambda u: Q@(np.exp(-u*vals)*Q[0])
    h0=coeff(T)@basis
    assert min(h0)>0 and max(h0)<=1+1e-12
    # b = m_+ - gradient(a*x) fixed for a single S, h by spectral evolution.
    # Source (phi F-phi b-C) here is exact by choosing the conditional means.
    input0=score(0,*avg)[0]
    total=0.
    for s,h in zip(t,omega*T/2):
        z=coeff(T-s)
        field=z@basis
        dif=((mat@z)-lim*z)@basis
        eq(dif,zeta*pot*field)
        total+=h*wt@(score(s,*avg)[0]*dif)
    eq(1-wt@(input0*h0),total)
    # Non-optimal phi=1 gives 1-zeta E W <= exact,
    # and a small smooth perturbation must not improve MTX22 either.
    for u in (-.02*min(h0),0,.03*min(h0)):
        loss=0.
        for s,h in zip(t,omega*T/2):
            z=coeff(T-s)
            field=z@basis+u*(T-s)*x
            assert min(field)>0
            dif=((mat@z)-lim*z)@basis+u*(-1-3*(T-s))*x
            loss+=h*wt@(score(s,*avg)[0]*np.maximum(0,zeta*pot*field-dif))
        result=wt@(input0*(h0+u*T*x))-loss
        assert result<=wt@(input0*h0)+2.e-12
        if u==0: eq(result,wt@(input0*h0))
        else: assert result < wt@(input0*h0)-1.e-4*min(h0)


def volume():
    """Haar triangular counts and the rare-cap normalizer."""
    v=F(1)
    for m in range(1,161):
        v*=F(2*m+1,2*m+4)
        assert v==F(math.comb(2*m+2,m+1),4**(m+1))*F(2,m+2)*2
    for l,y,z in product(range(2,14),range(3,7),range(3,6)):
        edges={(a,j,b,c) for a in range(3) for j in range(0 if a==0 else 1,l)
               for b in range(y) for c in range(z)}
        assert len(edges)==(3*l-2)*y*z
        forest={e for e in edges if e[0]==0 and e[1]<l-1}
        assert len(edges-forest)==(2*l-1)*y*z
        known={e for e in edges if e[0]==0}
        new=0
        for j in range(l-1):
            for a,b,c in product((1,2),range(y),range(z)):
                f={(0,j,b,c),(0,j,(b+(a==1))%y,(c+(a==2))%z),(a,j,b,c),(a,j+1,b,c)}
                fresh=f.intersection(edges)-known
                assert fresh=={(a,j+1,b,c)}
                known.update(fresh)
                new+=1
        assert known==edges and new==2*(l-1)*y*z
    print("MTX27/30 exact cap ratios",160,"Haar layouts",144)


def calibration():
    for T in np.linspace(1.,6.,60):
        # Sum up to 32. The omitted geometric tail is not used for proof.
        h=np.arange(1,33)
        xx=np.arange(1,193)*math.pi/193
        wt=2*np.sin(xx)**2/193
        f=1+((h+1)*np.exp(-h*(h+2)*T))@(np.sin(np.outer(h+1,xx))/np.sin(xx))
        eq(f@wt,1)
        assert f.min()>0
        d=5*math.exp(-3*T)
        u=math.log((1+d)/(1-d))
        e=max(5*math.exp(-6*T),u*u/8)
        for lam in [.05,.5,1.,1.1,3.,9.,21.]:
            logmg=math.log((f**(1+lam))@wt)/(1+lam)
            assert logmg<=lam*e+1.e-14
    print("MTX16/17 heat moments",420)


if __name__=="__main__":
    assert set(sys.argv[1:])<= {"--lean"}
    for i in range(96):
        chain(i)
        segments(i)
        group_check(i)
    print("MTX3/4 finite",96,"quaternion derivatives",288)
    rational()
    for i in range(20):
        heat(i)
    print("MTX21/23 radial",20,"variations",60)
    volume()
    calibration()
    if "--lean" in sys.argv:
        lean()
    print("MTX max floating defect",format(max(errors),".3g"),"ok")
