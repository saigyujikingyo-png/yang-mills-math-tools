"""Independent deterministic finite checks for TW. No Wilson sampling."""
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
    results = re.findall(r"'Twins225\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Twins225\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 58
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)




# TW2--18, 22--25.  Coordinates in R^4, six different left rotations.
def mul(x,y):
    return np.r_[x[0]*y[0] - x[1:]@y[1:],
                 x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:],y[1:])]


def inv(x):
    return np.r_[x[0],-x[1:]]


def exponential(axis,t):
    return np.r_[math.cos(t),math.sin(t)*axis]


def lmul(q,x,y,which):
    return mul(q,x),mul(inv(q) if which else q,y)


def axes():
    rng=np.random.default_rng(225001)
    def sphere(n):
        q=rng.standard_normal(n)
        return q/np.linalg.norm(q)
    c=0
    for _ in range(160):
        x,y,h,j,a=sphere(4),sphere(4),sphere(4),sphere(4),sphere(3)
        b=-mul(mul(h,np.r_[0.,a]),inv(h))[1:]
        t=rng.uniform(-np.pi,np.pi)
        g=exponential(a,t)
        xx,yy=mul(g,x),mul(exponential(b,t),y)
        close(yy,mul(h,mul(inv(g),mul(inv(h),y))))
        close(np.linalg.norm(xx-x),np.linalg.norm(yy-y))
        # On S^3 the two rotations are conjugate to a swap by endpoint gauges.
        A,B=mul(inv(y),yy),mul(inv(xx),x)
        l=np.r_[0.,A[1:]+B[1:]]
        l/=np.linalg.norm(l)
        k=mul(mul(xx,l),inv(y))
        close(xx,mul(mul(k,y),inv(l)))
        close(yy,mul(mul(inv(k),x),l))
        O=np.array([mul(mul(h,v),inv(h))[1:] for v in np.eye(4)[1:]]).T
        Q=np.array([mul(mul(j,v),inv(j))[1:] for v in np.eye(4)[1:]]).T
        u=np.linalg.svd(O-Q)[2][-1,:]
        close(O@u,Q@u)
        close(a@u+b@(O@u),0)
        for m in (1,2,3,13,17,43):
            z=mul(exponential(a,(m+1)*t/2),x)
            z=mul(exponential(a,(m-1)*t/2),z)
            w=mul(exponential(b,(m+1)*t/2),y)
            w=mul(exponential(-b,(m-1)*t/2),w)
            close(z,mul(exponential(a,m*t),x))
            close(w,yy)
            c+=1
    w=np.array([np.r_[e,sgn*e] for e in np.eye(3) for sgn in (1,-1)])
    close(w.T@w,2*np.eye(6))
    w=np.array([np.r_[m*e,-e] for e in np.eye(3) for m in (1,2)])
    close(np.linalg.eigvalsh(w.T@w/6),
          np.repeat((7+np.array([-1,1])*np.sqrt(45))/12,3))
    # A single simultaneous gauge swap fails when the target is also a source.
    x,y=np.eye(4)[:2]
    assert np.linalg.norm(x-mul(x,inv(y)))>1
    def mt(i):
        a,b=divmod(i,2)
        return 2*b+(a^b)
    def col(v,i):
        r=mt(i)
        for j in range(4):
            if v[j]%2:
                r^=i^j
        return r
    faces=0
    for v in product(range(4),repeat=4):
        assert len({col(v,i) for i in range(4)})==4
        for i in range(4):
            for j in range(i):
                a=list(v)
                b=list(v)
                a[i]=(a[i]+1)%4
                b[j]=(b[j]+1)%4
                assert len({col(v,i),col(v,j),col(a,j),col(b,i)})==4
                assert (sum(a)-sum(v))%2==1
                faces+=1
    print("TW2--18,22--25 simultaneous rotations",c,"faces",faces)


def envelope():
    # Check the actual, unnormalised one-dimensional proposal incl. BOTH tails.
    rng=np.random.default_rng(225021)
    count=0
    tails=0
    ratio=0.
    for R in (0.,.1,1.,3.,50.,200.,1e3,1e4,3e5):
        for r in (0.,.001,.3,1.,R/8,R*.6,R):
            if r>R:continue
            m=math.ceil(math.sqrt((1+R)/(1+r)))
            h=(1+R)**(-.5)
            for b in (.15,.5,.75,1.):
                B=b*R
                for a in (.35,1.):
                    A=a*r
                    for alpha in (0.,math.pi,.09,rng.uniform(-math.pi,math.pi)):
                        d=A*(1-math.cos(alpha))
                        J=math.ceil(8*math.pi*math.sqrt(1+d))
                        end=math.pi if B<R/2 or R<1 else min(math.pi,J*h)
                        edges=np.minimum(end,np.arange(math.ceil(end/h)+1)*h)
                        t0=(edges[1:]+edges[:-1])/2
                        center=np.r_[-t0[::-1],t0]
                        widths=np.r_[np.diff(edges)[::-1],np.diff(edges)]
                        def L(t):return A*np.cos(m*t-alpha)+B*np.cos(t)
                        def grad(t):return -m*A*np.sin(m*t-alpha)-B*np.sin(t)
                        dr=widths[:,None]*np.linspace(-.5,.5,11)[None,:]
                        x=center[:,None]+dr
                        logdiff=L(center)[:,None]+.625+grad(center)[:,None]*dr-L(x)
                        assert logdiff.min()>-1e-8 and logdiff.max()<1.25+1e-8
                        # Compare analytical envelope integrals, scaled by a common peak.
                        a0,w0=np.polynomial.legendre.leggauss(12)
                        peak=L(center).max()
                        initial=np.exp(L(center[:,None]+widths[:,None]*a0/2)-peak)
                        exact=widths@(initial@w0)/2
                        slope=widths*grad(center)/2
                        wgt=np.divide(np.sinh(slope),slope,out=np.ones_like(slope),where=slope!=0.)
                        upper=widths@(np.exp(L(center)+.625-peak)*wgt)
                        if end<math.pi:
                            tails+=1
                            xx=np.linspace(end,math.pi,181)
                            bd=A+B-(2*J*xx/h-J*J)/(2*math.pi**2)
                            assert max(np.max(L(xx)-bd),np.max(L(-xx)-bd))<1e-8
                            tail=2*math.pi**2*h/J*math.exp(A+B-J**2/(2*math.pi**2)-peak)
                            assert tail<=exact+1e-10
                            upper+=tail
                        ratio=max(ratio,upper/exact)
                        assert 1<=upper/exact<=math.exp(1.25)+1+1e-8
                        dmin=r+R-L(x)
                        if B>=R/2 and R>=1:
                            assert d-34*dmin.min()<1e-8
                        assert len(center)<=400*math.sqrt(1+dmin.min())
                        count+=1
    print("TW19--21 envelopes",count,"with tails",tails,"largest area ratio",format(ratio,'.8f'))


def rational():
    count=0
    for R in range(81):
        for r in range(R+1):
            m=math.isqrt((1+R)//(1+r))
            if m*m*(1+r)<1+R:m+=1
            gap=min(m*m*(4+r),4+R)
            assert 1+F(r+3*R,4+r)<=5*F(1+R,1+r)
            assert 2*max(m*m*r,R)+(m*m*r+R)<=13*gap
            assert 5+F(10*max(m*m*r,R)+2*(4*m*m*r+R),gap)<=79
            assert 1<=m*m*F(1+r,1+R)<=4
            count+=1
    # Exact repeated-angle polynomial by Chebyshev recurrence and binomial sum.
    k=0
    for x in (F(0),F(1,13),F(1,2),F(13,17),F(99,100),F(1)):
        T=[F(1),2*x-1]
        for n in range(2,81):
            T.append((4*x-2)*T[-1]-T[-2])
        partial=F(1)
        for n in range(1,81):
            partial+=2*T[n]
            assert abs(partial)<=2*n+1 and partial**2*(1-x)<=1
            u=[F(math.comb(2*n,i),4**n) for i in range(2*n+1)]
            s=sum(u[i]*T[abs(i-n)] for i in range(2*n+1))
            assert s==x**n
            for d in sorted({1,max(1,n//4),n,n+1}):
                q=sum(u[i]*(T[abs(i-n)] if abs(i-n)<d else 1)
                      for i in range(2*n+1))
                assert 0<=q-s<=2*sum(u[i] for i in range(2*n+1) if abs(i-n)>=d)
                k+=1
    print("TW6,17,25 rational force pairs",count,"TW36,42 polynomial truncations",k)

def shells():
    # Inhomogeneous Gibbs chains. Explicit masks test shell and prefix rules.
    # The last calculation below has two copies and a paired parity update.
    rng=np.random.default_rng(225031)
    n=12
    g=np.arange(1<<n)
    bit=((g[:,None]>>np.arange(n))&1).astype(float)
    def given(y,p,ids):
        mask=sum(1<<int(i) for i in ids)
        index=g & mask
        mass=np.bincount(index,p)
        return np.bincount(index,p*y)[index]/mass[index]
    checks=0
    count=0
    for rep in range(5):
        h=rng.normal(scale=.36,size=n)
        bond=.4+.91*rng.random(n-1)
        spin=2*bit-1
        p=np.exp(spin@h+(spin[:,1:]*spin[:,:-1])@bond)
        p/=p.sum()
        def average(y,stay):
            return given(y,p,stay)
        def left(y,i):
            return average(y,[j for j in range(n) if j!=i])
        independent=left(bit[:,0],0)
        for keep in ((),(0,),(1,),(9,),(10,11)):
            # Source at the left endpoint. Extra coordinates 10 and 11 serve
            # as independently imposed remote walls.
            d=6
            f=independent-average(independent,keep)
            def move(y,wall,c):
                active=[j for j in range(n) if j%4==c and j not in wall]
                return average(y,[j for j in range(n) if j not in active])
            def step(y,wall):
                return sum(move(y,wall,c) for c in range(4))/4
            other=set(keep)|{10,11}
            ext=np.column_stack([average(f,set(keep)|set(range(s+1,n)))
                                 for s in range(1,d+2)])
            for s in range(1,d+2):
                close(ext[:,s-1],average(f,set(keep)|{s+1}))
            V=p@(ext**2)
            gram=ext.T@(p[:,None]*ext)
            close(gram,V[np.maximum.outer(np.arange(d+1),np.arange(d+1))])
            close((p*f)@ext,V)
            assert np.max(np.diff(V))<=1e-12
            y=f
            for j in range(1,d+1):
                y1=step(y,keep)
                close(y1,step(y,other))
                close((p*y1)@ext[:,j:],V[j:])
                y=y1
                checks+=1
            for c in range(5):
                update=step if c==4 else (lambda y,wall:move(y,wall,c))
                delta=ext-np.column_stack([update(vec,keep) for vec in ext.T])
                E=ext.T@(p[:,None]*delta)
                close(E,np.diag(E.diagonal()))
                assert min(np.linalg.eigvalsh(gram-E))>=-1e-11
                assert np.max(E.diagonal()[:-1]+E.diagonal()[1:]+np.diff(V))<1e-11
                if min(V[:d])>1e-11:
                    coeff=1/V[:d]
                    close(coeff@V[:d],d)
                    assert coeff@gram[:d,:d]@coeff <= d*d/V[d-1]+1e-6
                    assert coeff@E[:d,:d]@coeff <= (1+1e-9)/V[d-1]
                    count+=1
    print("TW27--37 exact finite-state sums",len(g),"states",checks,
          "propagation checks",count,"nondegenerate charge tests")

    # Two-replica finite analogue with conserved parity on one route,
    # broken by independent refresh on other routes.
    counts=0
    for r in (1.,2.,5.,11.):
        z=(2*bit-1).reshape(len(g),6,2)
        energy=r*(z[:,:-1,:]*z[:,1:,:]).sum(axis=(1,2))/8
        p=np.exp(energy)
        p/=p.sum()
        src=(z[:,1,0]-p@z[:,1,0])
        H=np.array([given(src,p,range(2*(s+1),12)) for s in (1,2,3,4)])
        def local(y,c,coin):
            for i in range(c,6,2):
                m=3<<(2*i)
                base=g & ~m
                yy=given(y,p,[u for u in range(n) if u//2!=i])
                parity=((g>>(2*i))^(g>>(2*i+1))) & 1
                code=base|(parity<<(2*i))
                mass=np.bincount(code,p)
                paired=np.bincount(code,p*y)[code]/mass[code]
                y=coin*yy+(1-coin)*paired
            return y
        for coin in (1/84,.1,.5,1.):
            for c in (0,1):
                KH=np.array([local(h,c,coin) for h in H])
                PH=np.array([local(h,c,1.) for h in H])
                a=((H-KH)*p)@H.T
                b=((H-PH)*p)@H.T
                close(a,np.diag(a.diagonal()))
                assert np.min(np.linalg.eigvalsh(a-coin*b))>=-1e-11
                assert np.min(np.linalg.eigvalsh(b-a))>=-1e-11
                counts+=1
    print("TW26,32 twin tests",counts)


def gaussian():
    cnt=0
    for d in (2,3,5,9,16,31,62,91):
        t=math.exp(-math.log(d)/d)
        eta=2*t/(1+t*t)
        I=np.eye(4*d)
        S=np.roll(I,1,axis=0)
        M=I-eta*(S+S.T)/2
        G=np.linalg.inv(M)
        j=np.arange(4*d)
        close(G[0]/G[0,0],(t**j+t**(4*d-j))/(1+t**(4*d)))
        # Work directly on the linear sector with conditional means.
        P=0
        for c in range(4):
            F=I.copy()
            F[c::4,:]=eta*(S+S.T)[c::4,:]/2
            close(F@F,F)
            close(F@G,G@F.T)
            P+=F/4
        close(P,I-M/4)
        lam=1-np.linalg.eigvalsh(M)/4
        for ell in (1,d,d*d,3*d*d):
            y=np.linalg.matrix_power(P,ell)@G[:,0]/G[0,0]
            close(y[0],np.average(lam**ell,weights=1/(1-lam)))
            assert y[0]<=math.exp(-ell*(1-eta)/4)+1.e-10
            cnt+=1
    for d in (10**2,10**4,10**8,10**12,10**24,10**48):
        s=math.log(d)/d
        gap=2*math.sinh(s/2)**2/math.cosh(s)
        assert gap*d*d>.499*math.log(d)**2
    print("TW44 Gaussian finite spectra",cnt,"large d lower estimates",6)


def series():
    for d in range(4,105):
        D=d*d
        mx=0.
        for i in range(1,4):
            l=(d-1)//i
            t=np.linspace(.0,math.pi/2,313)
            x=np.cos(t)**2
            b=np.sinc((2*l+1)*t/math.pi)/np.sinc(t/math.pi)
            for gamma in (.21,1.,5.):
                for alpha in (i-.5,i):
                    u=b**(2*i)*(gamma+D*(1-x))**alpha
                    assert u.max()<=(gamma+D/(2*l+1)**2)**alpha+1.e-9
                mx=max(mx,float(np.max(u)))
        # First D+1 terms plus geometrically controlled tail (not a fit).
        j=np.arange(D+1,dtype=float)
        w=(j+1)/(D+1)**2 * (D/(D+1))**j
        u=w@((1+j)**(-1.5))+(1-w.sum())*(D+1)**(-1.5)
        assert u <=3*(D+1)**(-1.5)
    print("TW38--41 n=4..104, real multipliers",101*3*313*3*2)



def bounded_ring():
    # TW47: sum out the iid four labels. Test genuine bounded spin sources.
    total=0
    for d in (2,3,4):
        n=4*d
        s=2*((np.arange(1<<n)[:,None]>>np.arange(n))&1)-1
        for t in (.2,.57,.87,d**(-1/d)):
            phase=(1+t*s*np.roll(s,-1,axis=1)).prod(axis=1)/((1+t**n)*len(s))
            close(phase.sum(),1)
            eta=2*t/(1+t*t)
            field=eta*(s[:,-1]+s[:,1])/4
            close((s[:,0]/2*phase).sum(),0.)
            idx=np.arange(1<<n)^1
            true=s[:,0]*(phase-phase[idx])/(phase+phase[idx])/2
            close(field,true)
            assert np.max(np.abs(field))<=.5
            j=np.arange(n)
            corr=(t**j+t**(n-j))/(1+t**n)
            close((s[:,0]*phase)@s,corr)
            close((field*phase)@s[:,d+1],.5*corr[d+1])
            total+=len(s)
    print("TW47 bounded sources",total)


def tables():
    # Real-time exponents can be enormous. Stop the recursive expansion as
    # soon as u_{j+1}>d^2. Compare logs when direct powers would underflow.
    count=0
    diffs=0
    for d in [2,4,16,17,37,120,3030,5000]+[int(10**k) for k in range(4,121,2)]:
        D=d*d
        Dlog=2*math.log(d)
        u=256.
        msum=0
        rsum=0.
        J=0
        while u<=D:
            n=int(D/u)
            log_next=math.sqrt(u)
            nn=int(D*math.exp(-log_next)) if log_next<=Dlog else 0
            m=int(d*u**(-.25))
            assert n>nn and (m+1)**2/(n-nn)>=(1-1e-12)*log_next
            assert (1+2*n)*u>=D*(1-1e-12)
            if d<=3030:
                x=np.linspace(0,1,121)
                val=np.zeros(len(x))
                dn=n-nn
                b0=math.exp(math.lgamma(2*dn+1)-2*math.lgamma(dn+1)-dn*math.log(4))
                c=b0
                for j in range(1,min(m,dn)+1):
                    c*=(dn-j+1)/(dn+j)
                    val+=2*c*(np.cos(2*j*np.arccos(np.sqrt(x)))-1)
                assert np.max(np.abs(1+val-x**dn))<=4*math.exp(-log_next)+2.e-9
                diffs+=len(x)
            msum+=m
            J+=1
            rsum+=u**(-.25)
            if not nn:break
            u=math.exp(log_next)
        assert 3*msum<=d and rsum<=1/3
        count+=1
    # TW48 only asserts an asymptotic obstruction. Check analytic bounds
    # along large scales using exact or logarithmic coordinates.
    gaps=0
    for i in range(1,66):
        a=i*i
        logw=1.e6*a*i
        logd=logw
        b=16*math.sqrt(a*logw)
        assert b<logw/4 and b*b/(16*a)>=15.9*logw
        assert logw-2.01*b>logw/2 and 2*logd>=logw
        gaps+=1
    print("TW45--48 time tables",count,"polynomial values",diffs,"large-gap controls",gaps)


if __name__=='__main__':
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit('usage: check.py [--lean]')
    axes()
    rational()
    envelope()
    shells()
    gaussian()
    series()
    bounded_ring()
    tables()
    if '--lean' in sys.argv:
        lean()
