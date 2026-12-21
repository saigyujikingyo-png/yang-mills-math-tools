"""Independent deterministic finite checks for ME. No Wilson sampling."""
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
    results = re.findall(r"'Window200\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window200\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 72
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)









def profile():
    # AW2--9, exact Schur data built on a unit mass grid.
    rng = np.random.default_rng(200047)
    nprofiles = 0
    for n in range(2, 11):
        for rep in range(18):
            lengths = rng.integers(1, 5, size=n)
            m = sum(lengths)
            slopes = np.zeros((m, n), dtype=object)
            i = 0
            for j, ell in enumerate(lengths):
                parts = [int(a) for a in rng.integers(1, 6, size=ell)]
                for p in parts:
                    slopes[i,j] = F(p, sum(parts))
                    i += 1
            q = np.array([F(int(x), 8*int(m)) for x in rng.integers(1,5,size=m+3)],dtype=object)
            c = np.array([F(int(x)*int(m), 3) for x in rng.integers(13,25,size=m)],dtype=object)
            phi = np.vstack([np.zeros(n, dtype=object), np.cumsum(slopes, axis=0),
                             np.ones((2,n), dtype=object)])
            A = slopes.T @ (c[:,None]*slopes) - phi.T @ (q[:,None]*phi)
            t = q @ phi
            z = A[0,0]
            w = np.array([F(1)],dtype=object)
            for j in range(1,n):
                assert all(A[:j,j] == -t[j])
                aa, tt = A[j,j], t[j]
                s = (z+tt)/(z+aa+2*tt)
                w = np.r_[w*(1-s),s]
                z0, z = z, (z*aa-tt**2)/(z+aa+2*tt)
                assert z0 > z >= 1 and sum(w) == 1 and min(w)>0
                assert all(A[:j+1,:j+1]@w==z)
                assert sum(1/A[i,i] for i in range(j+1)) <= 1/z
                nprofiles += 1
            direct = np.linalg.solve(A.astype(float),np.ones(n))
            assert np.allclose(direct, (w/z).astype(float), rtol=2e-13, atol=1e-17)
            # Unsupported non-neighbour Hessian pairs, with the ordered factor paid just once.
            H = rng.integers(0,5,size=(m+1,m+1))
            H = np.triu(H,1)
            H = H + H.T
            U = np.array([[int(H[:min(i,j)+1,max(i,j)+1:].sum()) for i in range(m)]
                          for j in range(m)],dtype=object)
            tw = np.array([int(x) for x in rng.integers(-6,7,size=n)],dtype=object)
            d = slopes @ tw
            cut = phi[:m+1] @ tw
            assert 2*(d@U@d) == (((cut[:,None]-cut)**2)*H).sum()
    for k in range(2,194,2):
        coeff = [F(2*k,3 if j%2 else 1) for j in range(k)]
        assert sum(1/t for t in coeff) == 1
        assert sum(coeff)/k**2 == F(4,3)
    print("AW  profiles", nprofiles, "Hessian pairs", 9*18, "oscillating cells",96)

def orientations():
    # Read-out by directly differentiating each of the four factors,
    # cross-checked against the two oriented versions of (AW15).
    rng = np.random.default_rng(200158)
    n = 4096

    def q(x, y):
        a,b,c,d = x.T
        e,f,g,h = y.T
        return np.stack((a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
                         a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e),axis=1)
    def rev(x):
        return x*np.array([1,-1,-1,-1])
    def dot(x, y):
        return (x*y).sum(axis=1)
    def quat():
        t = rng.normal(size=(n,4))
        return t / np.linalg.norm(t,axis=1)[:,None]
    def tangent(t):
        a = rng.normal(size=(n,4))
        a[:,0]=0
        return q(a,t)
    A,C,N,D = [quat() for _ in range(4)]
    dA,dC,dN,dD = map(tangent,(A,C,N,D))
    def top(x,y,z):
        return q(q(x,y),rev(z))
    B,u,v = top(C,N,D),dA,top(C,dN,D)
    z,zp = q(dC,rev(C)),q(dD,rev(D))
    exact = dot(dA,top(C,dN,D)) + (
        dot(dA,top(dC,N,D))+dot(dA,top(C,N,dD))+
        dot(A,top(dC,dN,D))+dot(A,top(C,dN,dD)))/4
    sides = 0
    for a,b,f,g,c in [(A,B,u,v,z),(rev(A),rev(B),rev(u),rev(v),zp)]:
        M = dot(f,q(c,b))-dot(g,q(c,a))
        E1 = 2*f-g-q(c,b)
        E2 = f-2*g-q(c,a)
        E = dot(E1,E1)+dot(E2,E2)
        G = dot(c,q(g,rev(b))-q(f,rev(a)))
        rhs = 5*(dot(f,f)+dot(g,g))/16 + (dot(c,c)+G)/8 - E/16
        assert np.max(abs(rhs-dot(f,g)/2-M/4))<2e-13
        sides += rhs
    err = np.max(abs(sides-exact))
    assert err < 2e-13
    print("AW  plaquettes with orientations",n,"max residual",format(err,'.3g'))

    # Per vertex, three of each sign. Each un-oriented edge is counted only once.
    for n in list(range(1,50))+[255,1024]:
        def z(t):
            return (-1)**t if 1<=t<=n else 0
        def a(t,w):
            return F(2*w-1,3)*z(t) + F(z(t)+z(t-1),6)
        S = [F(3,2)*sum(a(t,w)**2 for w in (1,-1)) for t in range(n+2)]
        T = sum(S)+n
        assert T == F(16*n-1,6)
        cost = F(0)
        for t in range(1,n+2):
            assert 3*(a(t,1)+a(t,-1))+z(t)-z(t-1)==0
            if t>n:
                continue
            ind = 0
            for w in (1,-1):
                f,g = a(t,w),a(t+1,w)
                ind += F(3,2)*w*(f*g+(f-g)*F(z(t),2))
            if 1<t<n:
                assert ind == F(10,3)
            cost += ind
        assert cost <= F(5,4)*T
        if n>=2:
            assert cost == F(10*n-7,3)
            assert F(5,4)-cost/T == F(51,4*(16*n-1))
        assert F(5,4)-cost/T < F(2,n)
        if n in [1,2,3,1024]:
            print("AW  extreme n",n,"cost",cost,"ratio",cost/T)

def check_close(a,b,e=2e-10):
    assert np.allclose(a,b,rtol=e,atol=e), (a,b)

def mineig(a):
    return np.linalg.eigvalsh((a+a.T)*.5)[0]

def root(a):
    l,Q = np.linalg.eigh((a+a.T)/2)
    assert l.min()>-1e-9
    return (Q*np.sqrt(np.maximum(l,0)))@Q.T


def plate():
    # Physical positive transfer S on one slice, auxiliary positive dynamics on
    # 2*n states. The auxiliary spectral extension is computed twice.
    rng = np.random.default_rng(200027)
    cnt,negative,wrong,glitch = 0,0,0,0
    for n in range(2,8):
        for rep in range(12):
            V = rng.normal(size=(n,n))
            S = V@V.T
            S = np.exp(-.7*(np.diag(S)[:,None]+np.diag(S)-2*S)/n)
            S = .8*S+.2*np.eye(n) if rep%3 else S+.4*np.eye(n)
            S /= np.linalg.eigvalsh(S)[-1]
            S2,S4 = S@S,np.linalg.matrix_power(S,4)
            K,R = np.trace(S4),np.trace(S2)/np.trace(S4)
            d = np.sqrt(np.diag(S4))
            pi = d**2/K
            F0 = math.sqrt(K)*S2/np.outer(d,d)
            feat = F0*np.sqrt(pi)
            A = feat@feat.T
            check_close(A,S4/np.outer(d,d))
            check_close(np.diag(A),1)
            assert pi@A@pi<=1/K+1e-10
            Aop = feat.T@(pi[:,None]*feat)
            check_close(Aop,S4/K)
            assert 1-K*np.sum(Aop**2)<=2*(R-1)+1e-12
            phi = 2/np.pi*np.arcsin(np.clip(A,0.,1.))
            np.fill_diagonal(phi,1.)
            phio = np.sqrt(np.outer(pi,pi))*phi
            assert np.sum((phio-Aop)**2)<=2*(1/K-np.sum(Aop**2))+1e-10
            a,Q = np.linalg.eigh(Aop)
            for j in range(1,n):
                e = 1-np.trace(Q[:,-j:].T@phio@Q[:,-j:])
                assert e<=a[:-j].sum()+math.sqrt(max(0.,2*j*(1/K-a@a)))+1e-9

            t = rng.uniform(.02,.98,n)
            rho = np.column_stack([pi*t,pi*(1-t)]).reshape(-1)
            J = np.repeat(np.eye(n),2,axis=0)
            B = rng.uniform(.1,2,(2*n,2*n))
            B = (B+B.T)*np.sqrt(np.outer(rho,rho))/5
            L = (np.diag(B.sum(axis=1))-B)/np.sqrt(np.outer(rho,rho))
            check_close(L@np.sqrt(rho),0)
            l,Q = np.linalg.eigh(L)
            def joint(c):
                return J.T@(((Q*np.exp(-c*l))@Q.T)*np.sqrt(np.outer(rho,rho)))@J
            s = joint(.24)
            c = 1.7
            m = joint(.24*c)
            check_close(m.sum(axis=1),pi)
            assert mineig(s-m)>-1e-11 and mineig(m-np.outer(pi,pi))>-1e-11
            # Conditional reset is not the full process.
            glitch += np.linalg.norm(joint(.48)-(s/pi)@s)>.000001
            mask = np.ones(n)
            if rep%2:
                mask[0]=0
            feat *= mask[:,None]
            K0 = feat@feat.T
            H0,Hs,Ht = (feat.T@P@feat for P in (np.diag(pi),s,m))
            assert mineig(Aop-H0)>-1e-10 and mineig(H0-Hs)>-1e-10
            mu = np.trace(Hs)
            q1,q2 = (np.linalg.eigvalsh(H) for H in (Hs,Ht))
            assert np.min(q2*K-np.maximum(q1*K,0)**c)>-1e-11
            for j in range(n):
                assert q2[:n-j].sum() >= max(mu-j/K,0.)**c-1e-9
            if n<=5:
                for k in range(1,4):
                    idx = np.array(list(product(range(n),repeat=k)))
                    idx1,idx2 = np.repeat(idx,len(idx),axis=0),np.tile(idx,(len(idx),1))
                    C = K0[idx1[:,:,None],idx2[:,None,:]]
                    det = np.linalg.det(C)
                    negative += np.min(det)<-1e-8
                    def area(q):
                        return (-1)**k * np.poly(q)[k] * math.factorial(k) if k<=len(q) else 0.
                    ds,de = area(q1),area(q2)
                    prob = m[idx1,idx2].prod(axis=1)
                    check_close(det@prob,de)
                    assert abs(det)@prob<=area(np.linalg.eigvalsh(H0))+1e-10
                    assert ds+1e-10 >= math.prod(max(mu-j/K,0.) for j in range(k))
                    assert de+1e-10 >= max(ds,0.)**c
                    cnt+=1

            M = 4+n
            ix,iy = divmod(rng.choice(n*n,M,p=m.reshape(-1)),n)
            D1,D2 = feat[ix],feat[iy]
            H = D1.T@D2/M
            def sv(d):
                return np.linalg.svd(d,compute_uv=False)
            def pad(d):
                return np.pad(sv(d),(0,M-len(d)))
            G1,G2 = D1@D1.T/M,D2@D2.T/M
            sig = sv(root(G1)@root(G2))
            check_close(pad(H),sig,3e-8)
            cross = D1@D2.T/M
            check_close(np.trace(cross),np.trace(H))
            wrong += np.linalg.norm(sig-sv(cross))>.000001
            for j in [1,2,4]:
                d0 = np.trace(H)-sv(H)[:j].sum()
                d1 = np.trace(Ht)-sv(Ht)[:j].sum()
                assert abs(d0-d1)<=abs(np.trace(H-Ht))+math.sqrt(j)*np.linalg.norm(H-Ht)+1e-10
            eps = 10**(-(rep%5)-4)
            def distorted(G):
                W = rng.uniform(-1,1,(M,M))
                W = G+eps*(W+W.T)/(2*M)
                m0,U0 = np.linalg.eigh(W)
                W = (U0*m0.clip(0))@U0.T
                assert np.linalg.norm(G-W)<eps+1e-10
                assert np.linalg.norm(root(G)-root(W),2)<math.sqrt(eps)+1e-10
                return W
            test = sv(root(distorted(G1))@root(distorted(G2)))
            assert np.max(abs(test-sig)) < 3*math.sqrt(eps)+1e-9
    assert min(negative,wrong,glitch)>0
    print('ME  transfers 72, exterior moments',cnt,'signed batches',negative,
          'wrong cross SVD',wrong,'reset unequal',glitch)

def cosets():
    # Quotient kets and independently changing the representatives are distinct.
    rng = np.random.default_rng(546)
    n,reps = 12,96
    a = np.arange(n)
    t = (a//3)*3+(a+1)%3
    flip = (a//6)*6+(a%6+3)%6
    shift = np.eye(n)[t]
    P = (np.eye(n)+shift+shift@shift)/3
    Pc = (np.eye(n)+np.eye(n)[flip])/2
    check_close(P@Pc,Pc@P)
    max_change,wrong = 0.,0
    for j in range(reps):
        B = rng.uniform(0,1,(n,n))
        B = B@B.T
        B = np.exp(-(np.diag(B)[:,None]+np.diag(B)-2*B))
        B += 2*np.eye(n)
        V = sum(C@B@C.T for C in [np.eye(n)[f] for g in [a,flip]
                                 for f in [g,t[g],t[t[g]]]])/6
        V /= np.linalg.eigvalsh(V)[-1]
        U = V@V@V@V
        U0,U1 = P@U@P,U-P@U@P
        check_close(V@P,P@V)
        check_close(U@Pc,Pc@U)
        X = np.trace(np.linalg.matrix_power(U,4))
        U3 = U@U@U
        pi = U*U3/X
        check_close(pi.sum(),1)
        id0 = rng.integers(0,5,(n,n))
        id0 = np.triu(id0)+np.triu(id0,1).T
        J = np.eye(5)[id0].transpose(2,0,1)
        M = J*U
        hit = J*V
        D = (V@V@hit@hit + V@hit@hit@V + hit@hit@V@V)/3
        H = D/U
        Hp = (P@D@P)/U0
        Dp = U*Hp
        assert Hp.min()>-1e-11 and np.max(Hp.sum(axis=0))<=1+1e-11
        check_close(P@Dp@P,P@D@P)
        check_close(P@(Hp*U1),0.)
        check_close((Hp*U1)@P,0.)
        check_close(U@(Dp-P@D@P)@U,U1@(Hp*U1)@U1)
        wrong += np.linalg.norm(P@(U*(P@H@P)-D)@P)>1e-7
        z,zp = ((U@A@U)/U3 for A in [D,Dp])
        check_close(X*np.sum(pi*J*(zp-z)),np.sum((U@M@U-P@U@M@U@P)*(Dp-D)))
        g1 = np.linalg.norm(U1,axis=1)
        e,f = rng.uniform(.1,1,(2,n))
        for item in Hp*U1:
            assert e@abs(U1@item@U1)@f<=np.linalg.norm(item,2)*(e@g1)*(g1@f)+1e-10

        Uc = Pc@U
        Xc = np.trace(np.linalg.matrix_power(Uc,4))
        assert X/2<=Xc+1e-10<=X+2e-10
        Uc3 = Uc@Uc@Uc
        pic = Uc*Uc3/Xc
        assert np.max(pi-4*pic)<1e-10
        # Average relative centre at fixed x with the true return weights.
        A0 = rng.uniform(size=(n,n))
        A0 = Pc@A0@Pc
        Y = U@(U*A0)@U
        ordinary = Y/U3
        quotient = Uc@(Uc*A0)@Uc/Uc3
        check_close((Y+Y[:,flip])/(U3+U3[:,flip]),quotient)
        max_change = max(max_change,np.max(abs(ordinary-quotient)))
        ic,ib = tuple(rng.integers(0,n,2))
        l,r = 2+j%5,3+j%5
        def bridge(U):
            power = lambda j: np.linalg.matrix_power(U,j)
            z = power(l+r+1)[ic,ib]
            D = power(r)[ic,:,None]*U*power(l)[None,:,ib]/z
            check_close(D.sum(),1.)
            return D,z
        q,t0 = bridge(U)
        qc,tc = bridge(Uc)
        assert np.max(q-qc*8*tc/t0)<1e-10
        for s in [.032,.28,4/7]:
            assert np.max(pi**(1-s)*q**s-(4*pic)**(1-s)*(8*qc*tc/t0)**s)<1e-9
    assert max_change>1e-5 and wrong==reps
    print("AW  quotient trials",reps,"unweighted failures",wrong,
          "largest difference for fixed vs resampled centre",format(max_change,'.5g'))

def prices():
    rng = np.random.default_rng(200053)
    ntest = 0
    def lo(B,p,b):
        low = np.zeros(len(p))
        high = B@p
        for _ in range(56):
            a = (low+high)/2
            big = (B/(a[:,None]+b[None,:]))@p>1
            low[big] = a[big]
            high[~big] = a[~big]
        return high
    for dim in range(2,11):
        for rep in range(13):
            p = rng.uniform(.07,1,dim)
            p /= sum(p)
            B = rng.uniform(.003,1,(dim,dim))**(1+(rep%3))
            if rep%3==0:
                B = np.sqrt(B*B.T)
            m = p@B@p
            a,b,Budget = B@p,np.zeros(dim),0.
            Pavg = np.zeros_like(B)
            rate = rng.uniform(0,.9)
            joint = np.outer(p,p)*(1-rate)+rate*np.diag(p)
            for step in range(1,9):
                aa = lo(B,p,b)
                bb = lo(B.T,p,aa)
                assert np.max(aa-a)<1e-11 and np.min(bb-b)>-1e-11
                c = p@(aa+bb)
                assert m-1e-11<=c<=m+p@(bb-b)+1e-11
                Budget += c-m
                assert Budget<=m+1e-10
                P = B/(aa[:,None]+bb)
                assert max(np.max(P@p),np.max(p@P))<1+1e-10
                check_close(np.sum(joint*B/P),c)
                Pavg += P
                assert np.sum(joint*B/Pavg)*step<=m*(1+1/step)+1e-10
                a,b = aa,bb
                # Direct row-competition fraction with ties.
                loss = (B[:,None,:]>=B[:,:,None])@p
                n0 = 3.
                for k in [1,5,20]:
                    u = np.sum(joint*(1-(1-loss)**k))
                    assert u**(1+n0)<=k*m*np.sum(joint*B**(-1/n0))**n0+1e-8
                ntest+=1
    print('ME  dual prices',ntest,'finite steps, competition bounds',3*ntest)

def signs():
    from itertools import combinations,permutations
    # Exact Gaussian signs on rank-two features via integration of angular cells.
    h = 46
    p = np.array([1,2,2,3,5,8,13],dtype=float)/34
    rad = np.array([0,0,1,5,13,20,23])
    a = rad*np.pi/h
    A = np.cos(a[:,None]-a)
    gram = A*np.sqrt(np.outer(p,p))
    ki = np.linalg.eigvalsh(gram)[-1]
    Z = np.sign(np.cos(a[:,None]-(np.arange(h)[None,:]+.5)*np.pi/h))
    Z = np.column_stack([Z,-Z])
    G0 = Z@Z.T/(2*h)
    theta = np.abs(rad[:,None]-rad)/h
    check_close(G0,1-2*theta)
    assert np.max(.5*A-G0)<=1e-10 and np.max(G0-A)<=1e-10
    pair = (Z[:,None,:]*Z[None,:,:]).reshape(len(p)**2,-1)
    cov = np.cov(pair,bias=True)
    upper = (G0[:,None,:,None]+G0[:,None,None,:]+G0[None,:,:,None]+G0[None,:,None,:])
    assert np.max(abs(cov)-upper.reshape(cov.shape))<1e-10
    for t in [.05,.1,.3,.5,.9]:
        R = np.diag(p)*t+(1-t)*np.outer(p,p)
        u = Z.T@R@Z
        z = np.mean(np.diag(u))
        assert np.var(np.diag(u)) <= 4*ki
        assert np.mean(u**2)<=ki+1e-12
        assert z>=.5*np.sum(R*A)-1e-12
    for r in range(2,9):
        # A fixed direction across all samples gives only rank one if F is constant.
        eig = np.linalg.eigvalsh(np.ones((r,r)))
        assert abs(eig[0])<1e-10
        X = np.array(list(product([-1,1],repeat=r)))
        check_close(X.T@X/len(X),np.eye(r))
    print("ME  angular checks",cov.size,"reset failures",7)

def budget():
    # Constants, spectral Jensen, lattice rounding and physical amplification.
    for B in (4096,5000,7919,100000):
        for t in range(2,150):
            for z in [0,1,B//2,B-1]:
                n = t*B+z
                b = n//B
                assert n*n<=4*(b*B)**2 and 4*b<=n
    for D in range(1,120):
        n,sigma = 9*D+11,F(9*D+16,2)
        powers = [F(k,2*n) for k in (5,15*(D+1),3*D,2)]
        a,b,c,d = powers
        assert sum(powers)==1 and (a+b)*F(6,5)==1+F(1,n)
        assert a/5==d/2==F(1,2*n)
        assert b/5==c*(1+F(1,D)) and c/D==d*F(3,2)
        assert a+b*F(3,5)+d==sigma/n
    L = np.linspace(0,1,1201)
    assert np.max((L-2*np.arcsin(L)/np.pi)**2-2*L*(1-L))<1e-10
    # Spectral tests sample laws. Use the maximal q consistent with ME43.
    rng = np.random.default_rng(488252)
    for _ in range(1800):
        v = rng.uniform(.001,1,10)
        v /= v.sum()
        w = np.exp(rng.uniform(-5,5,len(v)))
        t = np.exp(rng.uniform(-5,5))
        s = t/2
        m = v@(1/(1+s*w))
        q = m*(1+5*s)/(1+5*s*m)
        check_close(q/(1+5*s*(1-q)),m)
        assert np.exp(-(2+5*t)*(1-q)/q)<=v@np.exp(-t*w)+1e-10
        lam = np.exp(rng.uniform(-4,4))
        tail = v@(w>lam)
        assert tail<=(1+s*lam)/(s*lam)*(1-m)+1e-10
    assert F(35,128)-2*F(49,768)==F(7,48)
    assert F(49,768)*(2+F(8,5)*F(10,7))==F(21,64)-F(49,768)*F(6,7)==F(35,128)
    print("ME  Holder tables 119, spectral Jensen 1800")

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit("expected an optional --lean")
    for test in [profile,orientations,plate,cosets,prices,signs,budget]:
        test()
    if '--lean' in sys.argv:
        lean()
    print("ME + AW finite checks passed; no physical upper bound assumed verified")
