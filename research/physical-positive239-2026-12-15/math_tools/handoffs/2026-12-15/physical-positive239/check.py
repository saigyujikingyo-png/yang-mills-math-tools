"""Offline checks of the POS finite estimates. No production sampling."""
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
    results = re.findall(r"'Positive239\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Positive239\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 57
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)






def close(a, b, tol=2.e-10):
    err = np.max(np.abs(np.asarray(a)-np.asarray(b)))
    residuals.append(err)
    assert err <= tol, (a,b,err)


def heat(H, s):
    w,v = np.linalg.eigh(H)
    return (v * np.exp(-s*w)) @ v.T


def split(x):
    # The top score after subtracting the runner-up.
    if len(x) == 1:
        return np.maximum(x,0)
    t = np.maximum(x,0)
    return np.maximum(0., t-np.partition(t, -2)[-2])


def finite_lattice():
    tests = loss = 0
    for d in range(1, 5):
        pts = np.array(list(product(range(-1,3),repeat=d)), dtype=float)
        image = np.array([split(x) for x in pts])
        err = np.sum((image[:,None]-image[None,:])**2,axis=2)
        base = np.sum((pts[:,None]-pts[None,:])**2,axis=2)
        assert np.all(err <= 2*base)
        tests += pts.shape[0]**2
        x = np.maximum(0.,pts)
        assert np.all(((x-image)**2).sum(axis=1) <= x.sum(axis=1)**2 - (x*x).sum(axis=1))
        assert np.all((image>0).sum(axis=1) <= 1)
        loss += len(x)
    print("POS16-17 lattice map", tests, "pointwise",loss)


def disjoint():
    # Nonconstant positive reference eigenvectors and leakage to a complement.
    rng = np.random.default_rng(2391)
    count = energy = 0
    for d in (8, 17, 32, 71, 96):
        for j in range(14):
            G = rng.uniform(size=(d,d)) / (d * 8)
            G = (G+G.T)*.5
            H = np.diag(G.sum(axis=1)+rng.uniform(0,.8,d))-G
            H -= np.eye(d)*np.linalg.eigvalsh(H)[0]
            r = d-j%d//2
            L = H[:r,:r]
            eig = np.linalg.eigvalsh(L)
            for time in (.1, .6, 1.,1.97):
                B = heat(L,time)
                e = np.exp(-time*eig)
                assert B.min() >= -1.e-12
                u = np.linalg.norm(B,axis=0)
                D = u@u
                f = B/u
                p = u*u/D
                a = (eig*e**2).sum()/D
                R = D/np.max(e**2)
                close(np.sum(e**2),D)
                close(np.diag(f.T@L@f)@p,a)
                close(p@(f.T@f)**2@p, np.sum(e**4)/D**2)
                assert p@(f.T@f)@p <= 1/R+1.e-12
                c = max(3,int(R//8))
                S = f[:,rng.choice(r,c,p=p)]
                C = np.array([split(x) for x in S])
                close(C.T@C,np.diag(np.sum(C*C,axis=0)))
                assert np.trace(C.T@L@C) <= 2*np.trace(S.T@L@S) + 1.e-12
                for _ in range(4):
                    v = rng.normal(size=c)
                    X = C.T@L@C
                    assert v@X@v <= 2*np.dot(v*v,np.diag(X))+1.e-12
                    energy += 1
                count += 1
    print("POS12-18 heat and restriction", count, "forms",energy)


def half_normal():
    # Adaptive-free deterministic Gauss integration, used for calibration.
    u, weights = np.polynomial.legendre.leggauss(200)
    v = 6*(1+u)
    w = weights*6
    F = np.array([math.erf(x/math.sqrt(2.)) for x in v])
    b = lambda x: math.sqrt(2/math.pi)*np.exp(-x*x/2)
    count = 0
    for m in (2,3,9,13,30,48,137,1000,50000):
        score = m*(w*b(v)*F**(m-1))
        close(score.sum(),1.,tol=3.e-9)
        mean = v@score
        close(mean,m*(m-1)*np.sum(w*b(v)**2*F**(m-2)),tol=4.e-8)
        assert mean <= math.sqrt(2*math.log(2*m))
        for d in np.arange(1,60)/128:
            tail = m*np.sum(w*b(v+d)*F**(m-1))
            assert 1.-tail <= d*mean+2.e-9
            count += 1
    print("POS24 half-normal gap",count)


def kernels():
    rng = np.random.default_rng(2392)
    count=exact=lifted=0
    for d in range(2,8):
        A = rng.random((d,d))/d
        A = .5*(A+A.T)
        H = np.diag(A.sum(axis=1)+rng.random(d))-A
        H -= np.linalg.eigvalsh(H)[0]*np.eye(d)
        E,V = np.linalg.eigh(H)
        for k in (2,4,9):
            N=4*k
            S=heat(H,1./k)
            pows=[np.eye(d)]
            for j in range(N):
                pows.append(pows[-1]@S)
            K=np.trace(pows[-1])
            p=np.diag(pows[-1])/K
            X=K*K/np.trace(pows[-1]@pows[-1])
            phi=V*np.sqrt(np.exp(-4*E)/K)
            n0=phi/np.sqrt(p)[:,None]
            close(p@((n0@n0.T)**2)@p,1/X)
            price = k*np.trace(phi.T@(np.eye(d)-S)@phi)
            assert price <= .5*math.log(np.trace(pows[2*k])/K)+1.e-10
            # Compare both scalar routes for DEN18 at every integer lag.
            radial = n0@n0.T
            for lag in range(1,N):
                truth = pows[lag]*pows[N-lag]/K
                gain = (radial*truth).sum()
                intermediate = (radial*pows[lag]*pows[N]).sum()/K
                ratio = np.trace(pows[N]@pows[lag])/K
                assert gain >= intermediate-1.e-11
                assert intermediate >= ratio**2-1.e-11
                assert 2-2*gain <= 4*(1-ratio)+1.e-11
                assert 1-ratio <= lag*price/k+1.e-11
                close(truth.sum(axis=0),p)
            for bset in (np.arange(d),np.arange(1,d),np.arange(0,d,2)):
                B=phi[:,bset]
                pb=np.sum(B*B,axis=1)
                eps=1-pb.sum()
                W=B/np.sqrt(pb)[:,None]
                close(pb@((W@W.T)**2)@pb,np.sum((np.exp(-4*E[bset])/K)**2))
                for m in (2,5,11):
                    for trial in range(3):
                        g=rng.standard_normal(size=(len(bset),m))
                        scores=abs(W@g)
                        ind=np.argmax(scores,axis=1)
                        delta=.25
                        gate=np.array([np.minimum(1.,split(x)/delta) for x in scores])
                        for j in (1,k,2*k):
                            survival=lower=err=cost=0.
                            for i in range(m):
                                I=np.diag((ind==i).astype(float))
                                T=I@S@I
                                P=np.linalg.matrix_power(T,j)
                                survival+=np.trace(P@pows[N-j])/K
                                lower+=np.trace(B.T@I@P@I@B)
                                C=gate[:,i,None]*B
                                err+=np.linalg.norm(I@B-C)**2
                                cost+=np.trace(C.T@(np.eye(d)-S)@C)
                            assert lower <= survival+1.e-11
                            assert 1-survival <= eps + (np.sqrt(err)+np.sqrt(max(0,j*cost)))**2+1.e-10
                            if d<=4 and k==2 and j==k:
                                result=0.
                                for x in product(range(d),repeat=j+1):
                                    if all(ind[a]==ind[x[0]] for a in x):
                                        result+=math.prod(S[i,t] for i,t in zip(x,x[1:]))*pows[N-j][x[-1],x[0]]/K
                                close(result,survival)
                                exact+=1
                            # RR' for true conditional bridge, retaining identical A.
                            Q=pows[j]*pows[N-j]/K
                            for tag in set(np.arange(d)%2):
                                U=(np.arange(d)%2==tag)
                                q=Q[U]
                                gram=(q/q.sum(axis=0))@q.T
                                change=gram[ind[U,None]!=ind[U][None,:]].sum()
                                raw=q[ind[U,None]!=ind[None,:]].sum()
                                assert change<=2*raw+1.e-12
                                lifted+=1
                            count+=1
    print("POS20-41 positive kernels",count,"enumerated path tests",exact,"conditional bridges",lifted)


def mixtures():
    rng=np.random.default_rng(2393)
    count=0
    for m,d,h in product((2,5,15),(5,12,30),(2,5)):
        for _ in range(31):
            a=rng.random((d,h))
            a/=a.sum()
            q=rng.random((2*d,h))
            q/=q.sum(axis=0)
            pxy=q@a.T
            loss=rng.uniform(0,.3,size=d)
            tag=rng.integers(m,size=d)
            v=np.eye(m)[tag]
            Y=v*(1-loss[:,None])+loss[:,None]/m
            diff=pxy@(Y-1/m)
            bound=(a*(1-loss[:,None])).T@(v-1/m)
            assert abs(diff).sum() <= abs(bound).sum()+1.e-11
            assert np.linalg.norm(pxy@(v-1/m),1) <= abs(bound).sum()+2*loss@a.sum(axis=1)+1.e-11
            assert abs(pxy@(v-1/m)).sum() <= abs(bound).sum()+2*loss@a.sum(axis=1)+1.e-11
            count+=1
    print("POS30-44 weighted replacements",count)


def rational():
    n=0
    for m in range(1,129):
        for j in range(m+1):
            t=F(j,m)
            for k in range(1,20):
                assert (1-t**k)<=k*(1-t)
                n+=1
    print("POS28 scalar powers",n)



def phases():
    rng=np.random.default_rng(2396)
    checks=packing=0
    for m in (2,4,8,16,32,64,128,256):
        w=np.exp(2j*np.pi*np.arange(1,m,2)/m)
        for _ in range(12):
            v=rng.normal(size=(len(w),3))+1j*rng.normal(size=(len(w),3))
            v/=np.linalg.norm(v)
            tangent=rng.normal(size=v.shape)+1j*rng.normal(size=v.shape)
            tangent-=v*np.vdot(v,tangent).real
            mass=np.sum(abs(v)**2,axis=1)
            seed=rng.random()
            ell0=np.searchsorted(mass.cumsum(),seed)
            inv=pow(int(2*ell0+1),-1,m)
            g=(rng.normal(size=3)+1j*rng.normal(size=3))/np.sqrt(2)
            off=rng.random()
            def code(x):
                power=(abs(x)**2).sum(axis=1)
                ell=np.searchsorted((power/power.sum()).cumsum(),seed)
                assert ell==ell0
                return math.floor(m*((np.angle(g@x[ell])/(2*np.pi)+off)%1))*inv%m
            start=code(v)
            centers=[v, tangent/np.linalg.norm(tangent)]
            shifts=[]
            for j in range(m):
                a=(w**j)[:,None]*v
                assert code(a)==(start+j)%m
                shifts.append(a)
                checks+=1
            for z in centers:
                d=np.linalg.norm(np.array(shifts)-z,axis=(1,2))
                for j in range(1,int(math.log2(m))+1):
                    b=2**j
                    assert np.mean(d<1/b)<=6/b
                    assert np.mean(b*np.exp(-b*b*d*d))<=13
                    packing+=1
    print("DEN2 orbit positions",checks,"DEN16,19 balls",packing)


def dual(P):
    q=P.ndim-1
    z=P.sum(axis=tuple(range(1,q+1)),keepdims=True)
    cond=P/z
    d=-np.log(cond)
    for j in range(1,q+1):
        d+=np.log(P/P.sum(axis=j,keepdims=True))
    return d


def density():
    rng=np.random.default_rng(2397)
    tensor=0
    for q in range(2,6):
        shape=(3,)+(2,)*q
        for _ in range(119):
            P,Q=[np.exp(2*rng.normal(size=shape)) for _ in range(2)]
            P/=P.sum()
            Q/=Q.sum()
            delta=(q-1)*np.log(P/Q)
            Z=tuple(range(1,q+1))
            delta+=np.log(P.sum(axis=Z,keepdims=True)/Q.sum(axis=Z,keepdims=True))
            for j in Z:
                delta-=np.log(P.sum(axis=j,keepdims=True)/Q.sum(axis=j,keepdims=True))
            close(delta,dual(P)-dual(Q))
            assert (P*np.exp(-dual(P)/(q-1))).sum()<=1.+1.e-12
            for t in range(1,4):
                approx=np.zeros_like(P)
                for _ in range(t):
                    component=np.exp(rng.normal(size=(3,)+(1,)*q))
                    for j in Z:
                        factor=np.exp(rng.normal(size=(3,)+(1,)*(j-1)+(2,)+(1,)*(q-j)))
                        component=component*(factor/factor.sum(axis=j,keepdims=True))
                    approx+=component
                approx/=approx.sum()
                B=np.quantile(dual(P),rng.uniform(.15,.98))
                assert np.minimum(P,approx)[dual(P)>=B].sum() <= (t*np.exp(-B))**(1/q)+1.e-11
            tensor+=P.size
    parity=0
    for m,q,n in ((2,3,4),(2,5,3),(3,3,3),(4,3,3),(5,2,3),(11,2,2),(3,4,2)):
        freq={}
        rows=tuple(product(range(m),repeat=q))
        for t in range(m):
            ok=[row for row in rows if sum(row)%m==t]
            for sel in product(ok,repeat=n):
                key=tuple((row[j]-sel[0][j])%m for j in range(q-1) for row in sel[1:])
                groups=freq.setdefault(key,[set() for _ in range(q)])
                for j in range(q):
                    groups[j].add(tuple(row[j] for row in sel))
                parity+=1
        assert len(freq)==m**((n-1)*(q-1))
        assert all(all(len(s)==m for s in groups) for groups in freq.values())
        assert len(freq)*m**q==m**(n*(q-1)+1)
    print("DEN9 density entries",tensor,"exact parity arrays",parity)



def fusion():
    rng=np.random.default_rng(2398)
    pairs=entire=fusions=0
    for d in (4,6,8,14):
        U=np.eye(d)[(np.arange(d)+d//2)%d]
        for rep in range(22):
            # Positive transfer with arbitrary non-constant diagonal,
            # commuting with a half turn.
            H=rng.random((d,d))
            H=(H+H.T)/2
            H=(H+U@H@U)/2
            H=np.diag(H.sum(axis=1)+rng.random(d)*.5)-H
            H=(H+U@H@U)/2
            H=H-np.linalg.eigvalsh(H)[0]*np.eye(d)
            k=2+rep%4
            N=4*k
            S=heat(H,10**(-2+.1*rep)/k)
            power=[np.eye(d)]
            for i in range(N):
                power.append(S@power[-1])
            K=np.trace(power[N])
            h=np.sqrt(np.array([np.diag(P) for P in power]))
            directions=power[N//2]/h[N][:,None]
            p=h[N]**2/K
            alpha=np.linalg.norm(directions-directions@U,axis=1)/2
            coh=np.trace(power[N]@U)/K
            close(1-2*p@(alpha**2),coh)
            for i in range(k+1):
                assert np.min(power[k-i]@h[N-2*k]-h[N]) >= -1.e-12
                assert np.min((2*alpha*h[N])[:,None]*h[N-2*i][None,:]-
                              abs(power[N-i]@(np.eye(d)-U)))>=-1.e-10
                pairs+=1
            for cutoff in (0.,.001,.07,.4,.49,np.median(alpha),np.max(alpha)+.001):
                hit=np.diag((alpha<cutoff).astype(float))
                free=np.eye(d)-hit
                first=np.eye(d)
                con=np.zeros((d,d))
                raw=twist=0.
                for i in range(k+1):
                    fi=first@hit
                    con+=fi@power[k-i]
                    raw+=np.trace(fi@power[N-i])/K
                    twist+=np.trace(fi@power[N-i]@U)/K
                    first=first@free@S
                close(con,power[k]-np.linalg.matrix_power(free@S,k)@free)
                assert twist<=coh+1.e-11
                assert raw<=twist+2*cutoff*np.trace(power[N-2*k])/K+1.e-11
                # Full circular avoidance, all times charged only once.
                survive=np.trace(np.linalg.matrix_power(free@S,N))/K
                assert 1-survive<=4*raw+1.e-11
                entire+=1
            ev,v=np.linalg.eigh(power[N]/K)
            for s in (.03125,.25,1.,2.):
                ev0=np.maximum(ev,0)
                gamma_s=np.sum(ev0**(1+s))**(-1/s)
                prob=(np.linalg.norm(directions[:,None,:]-directions[None,:,:],axis=2)<=.5)@p
                wt=np.abs(directions@v)**2
                c=wt@(ev0**s)
                retained=ev0[None,:]**s<=4*c[:,None]
                assert (wt*retained).sum(axis=1).min()>=.75-1.e-12
                assert np.all(prob<=16*((wt*retained)@ev0)+1.e-10)
                loss=p@np.maximum(0,np.log(gamma_s*prob/16))
                assert loss<=np.log(5)/s+1.e-11
            for skip in range(3):
                P=v[:,:d-skip]@v[:,:d-skip].T
                W=directions@P
                t=np.sum(W**2,axis=1)
                c=(W@W.T)**2@p
                gamma=1./np.sum(ev[:d-skip]**2)
                close(c@p,1./gamma)
                norm=gamma/np.maximum(1,gamma*c)
                assert np.min(norm)>1-1.e-10 and np.max(norm*c)<=1+1.e-10
                ds=np.linalg.norm(directions[:,None,:]-directions[None,:,:],axis=2)
                near=ds<=.5
                for b in (2,7,17):
                    mask=(t[:,None]>=.75)&near
                    assert np.min((W@W.T)[mask],initial=.25)>=.25-1.e-11
                    score=(1+b*alpha[None,:]*np.exp(-(b*ds)**2))*(1+(norm[:,None]-1)*mask)
                    cost=np.log(b*gamma)-(b*ds)**2+np.log(np.maximum(alpha,1.e-300))[None,:]
                    cost-=np.log(gamma/norm)[:,None]+((t[:,None]<.75)+4*ds**2)*np.log(gamma)
                    assert np.all(np.log(score)>=cost-1.e-10)
                    fusions+=1
    print("DEN29-31 first hits",entire,"kernel comparisons",pairs,
          "DEN35-37 retained windows",fusions)


def smallballs():
    rng=np.random.default_rng(2399)
    total=rows=0
    for m in (2,4,8,16,32,64,128,256,512):
        for _ in range(48):
            modes=rng.integers(m,size=5)
            z=rng.normal(size=5)+1j*rng.normal(size=5)
            z/=np.linalg.norm(z)
            orbit=np.exp(2j*np.pi*np.outer(np.arange(m),modes)/m)*z
            alpha=np.linalg.norm(z-orbit[m//2])/2
            for shift in (0,.003,.03,.2,.5):
                center=z+shift*rng.normal(size=5)
                center/=np.linalg.norm(center)
                dist=np.sort(np.linalg.norm(orbit-center,axis=1))
                counts=(dist<=.5).sum()
                assert np.all(alpha*np.arange(1,counts+1)<=1+10*dist[:counts]*counts+1.e-10)
                total+=int(counts)
                for b in (2.,5.,25.,72.,128.,512.):
                    mean=alpha*b*np.exp(-(b*dist[:counts])**2).sum()/m
                    assert mean<=b/m+5*np.sqrt(np.pi)*counts/m+1.e-9
                    rows+=1
    print("DEN32 dyadic cardinalities",total,"DEN34 weighted orbit rows",rows)


if __name__=="__main__":
    assert sys.argv[1:] in ([],["--lean"])
    residuals=[]
    finite_lattice()
    disjoint()
    half_normal()
    kernels()
    mixtures()
    rational()
    phases()
    density()
    fusion()
    smallballs()
    print("POS residual %.4g" % max(residuals))
    if "--lean" in sys.argv[1:]:
        lean()
