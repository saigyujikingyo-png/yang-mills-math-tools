"""Independent deterministic finite checks for SH. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import runpy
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
    results = re.findall(r"'Shellcost215\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Shellcost215\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 26
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)

def logterm(p, a=1.0, b=1.0):
    """On the supported cells only (all tests here have full support)."""
    return np.log(p)+np.log(a)-np.log(b)


def mass(p, keep):
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in keep), keepdims=True)


def info(p, a, b, c=()):
    ac, bc = tuple(a)+tuple(c), tuple(b)+tuple(c)
    return logterm(mass(p, ac+tuple(b)), mass(p, c), mass(p, ac)*mass(p, bc))


def mirror(rng):
    count = 0
    full = 0
    for dims in product((2, 3, 5, 7), repeat=4):
        g, y, d, e = dims
        for skew in (0.2, 1.9, 5.0):
            A, B, C0 = [np.exp(skew*rng.normal(size=sh))
                        for sh in ((g,y),(y,d),(d,4,e))]
            C = C0.sum(axis=1)
            M = A @ B @ C
            norm = np.linalg.norm(M)
            M /= norm
            A /= norm
            # Give the right arm an extra raw three-side readout at index 3.
            p = (M[:,None,None,None,:]*A[:,:,None,None,None]*
                 B[None,:,:,None,None]*C0[None,None,:,:,:])
            close(p.sum(),1)
            close(mass(p,[0,4]).reshape(g,e),M*M)
            L = info(p,[0,1],[2,3,4])
            H = info(p,[1],[2])
            J = info(p,[0],[4])
            I = info(p,[0],[3])
            a = np.sqrt(mass(p,[0]).reshape(g))
            c = np.sqrt(mass(p,[4]).reshape(e))
            alpha = a @ A
            zeta = C @ c
            q = alpha[:,None]*B*zeta[None,:]
            nu = A*a[:,None]/alpha[None,:]
            xi = C*c[None,:]/zeta[:,None]
            close(q.sum(),a@M@c)
            assert q.sum() <= 1 + 2.e-12
            r1 = logterm(nu[:,:,None,None,None],mass(p,[1]),mass(p,[0,1]))
            r2 = logterm(xi[None,None,:,None,:],mass(p,[2]),mass(p,[2,4]))
            r3 = logterm(q[None,:,:,None,None],1,mass(p,[1,2]))
            r4 = info(p,[1],[3],[0])
            r5 = info(p,[0,1],[2,4],[3])
            r6 = info(p,[1],[4],[0])
            r7 = info(p,[0,1],[2,3],[4])
            close(L-0.5*J-H,r1+r2+r3)
            close(I-2*H,2*(r1+r2+r3)-r4-r5-r6-r7)
            assert (p*np.exp((I-2*H)/10)).sum() <= 1+1.e-12
            assert (p*(I-2*H-2*(r1+r2+r3))).sum() <= 2.e-12
            for dlog in (r1,r2,r3,-r4,-r5,-r6,-r7):
                assert (p*np.exp(dlog)).sum() <= 1+3.e-12
            # Test SH17 directly when y separates g only on one arm.
            for sides in (([0],[2]),([0],[2,3,4]),([0,1],[2,4])):
                score = info(p,*sides)
                assert (p*np.exp((score-2*H)/10)).sum() <= 1+2.e-12
            count += 1
            full += p.size
    print("SH16-21,25 mirror arms, positive arrays / cells",count,full)
    assert count == 768


def local_box(w, a, l, r, plus):
    # Project to t,x. y,z translations are exact symmetries of the masks.
    def label(t,x,i):
        assert 0 <= t <= a and 0 <= x <= w
        if i in (2,3):
            if t==0:
                return 'g' if l<x<r else 'z'
            return 'd' if t==a or x in (0,w) else 'j'
        if i==1:
            if t==0:
                return 'g' if plus and l<=x<r else 'z'
            return 'd' if t==a else 'j'
        if i==0:
            return 'd' if x in (0,w) else 'j'
        raise AssertionError
    P, Q, nj = [],[],0
    hits, allg = {},set()
    for t,x in product(range(a+1),range(w+1)):
        for i in range(4):
            if i==0 and t==a or i==1 and x==w:
                continue
            if label(t,x,i)=='g':
                allg.add((t,x,i))
            for j in range(i+1,4):
                if j==1 and x==w:
                    continue
                edges = [(t,x,i),(t+(i==0),x+(i==1),j),
                         (t+(j==0),x+(j==1),i),(t,x,j)]
                ty = [label(*edge) for edge in edges]
                s = set(ty)
                nj += 1
                assert not {'g','d'} <= s
                if 'j' not in s:
                    continue
                if 'g' in s:
                    assert ty.count('g')==1 and i==0
                    g = edges[ty.index('g')]
                    hits[g] = hits.get(g,0)+1
                    P.append((t,x,i,j))
                if 'd' in s:
                    # Boundary d part must be a single cyclic interval.
                    assert 1 <= ty.count('d') <= 2
                    assert sum(c=='d' and ty[k-1]!='d' for k,c in enumerate(ty))==1
                    Q.append((t,x,i,j,ty.count('d')))
    assert set(hits)==allg and all(v==1 for v in hits.values())
    assert len(P)==2*(r-l-1)+plus*(r-l)
    assert len(Q)==6*a+3*w-8
    assert sum(row[-1]==2 for row in Q)==2
    return nj,len(P),len(Q)


def geometry():
    totals = np.zeros(3,dtype=np.int64)
    n=0
    for w in range(4,14):
        for a in range(3,10):
            for l in range(1,w-2):
                for r,plus in product(range(l+2,w),(False,True)):
                    totals+=local_box(w,a,l,r,plus)
                    n+=1
    print("SH5,9,22 projected layouts / faces / bottom / other",n,*totals)
    assert n==3080

def shell(rng):
    # x = current, j = adjacent, h = shell, d = other, c = outside prefix
    count = 0
    for n in (2,3,4,5):
        for _ in range(60):
            inner = rng.integers(1,12,(n,3,4,1,1)).astype(float)
            outer = rng.integers(1,12,(1,1,4,n,3)).astype(float)
            p=inner*outer
            p/=p.sum()
            close(info(p,[0],[2],[1])-info(p,[0],[3],[1,4]),
                  info(p,[0],[4],[1])+info(p,[0],[2],[1,3,4]))
            close(info(p,[0],[3,4],[1,2]),0.)
            w=rng.normal(size=(n,3,4,1,1))
            def pred(idx):
                return mass(p*w,idx)/mass(p,idx)
            dn = pred([1,3,4])-pred([1,4])
            dl = pred([1,2])-pred([1])
            close(np.sum(p*dl**2),np.sum(p*(dn**2+
                (pred([1,4])-pred([1]))**2+
                (pred([1,2])-pred([1,3,4]))**2)))
            count+=1
    print("SH2,3,8 conditional shell identities",count)


def qnorm(rng,n):
    q=rng.normal(size=(n,4))
    return q/np.linalg.norm(q,axis=1)[:,None]


def cuts(rng):
    total = 0
    for n in (1,2,3,6,10):
        d=n*4
        for beta in (0.,0.05,1.,2.3,16.,40.):
            for j in range(48):
                g=qnorm(rng,n).ravel()
                vp,vm=qnorm(rng,n).ravel(),qnorm(rng,n).ravel()
                h=beta*(vp+vm)
                b=1+beta
                A=rng.normal(size=(d,d))/math.sqrt(d)
                B=b*(A.T@A+0.8*np.eye(d))
                ev,R=np.linalg.eigh(B)
                C=(R*np.sqrt(ev))@R.T
                v=C@g
                w=np.linalg.solve(C,h)
                Y=rng.normal(size=d)
                close(h@g-0.5*np.sum((Y-v-w)**2),-0.5*(g@B@g+w@w+Y@Y)+Y@(v+w),3e-10)
                # The first leg has no staple from the hidden second leg.
                z=math.sqrt(beta)*(g+vp)
                close(beta*(g@vp)-0.5*np.sum((Y-z)**2),
                    -0.5*Y@Y-beta*n+Y@z,3e-11)
                close(np.sum(z*z),beta*(2*n+2*g@vp))
                err = h-2*beta*g
                assert err@err <= 4*beta*beta*(2*n-g@(vp+vm))+1.e-9
                M=rng.normal(size=(d,n))/d
                Gamma=M@M.T
                lhs = np.linalg.svd(M,compute_uv=False).sum()**2
                assert lhs <= np.trace(B)*np.trace(np.linalg.solve(B,Gamma))+1.e-9
                total += 1
    print("SH6,10,11,24 matrix and sphere completions",total)
    assert total==1440


def local_gaussian(rng):
    # Discrete +/-1 embedded as two antipodes. Integrate both independent
    # reports directly; compare every raw conditional MI in SH12--14.
    N,W = np.polynomial.hermite.hermgauss(34)
    N=N*np.sqrt(2)
    W=W*np.exp(N*N/2)/np.sqrt(np.pi)
    n=0
    worst=0.
    for _ in range(32):
        base=rng.uniform(.4,2.5,(2,2,3,3))
        p0=base.mean(axis=(2,3))[:,:,None,None]
        q0=base.mean(axis=(0,1))[None,None,:,:]
        U=np.array([-1.,1.])[:,None,None,None]
        V=np.array([-1.,1.])[None,:,None,None]
        h,g=rng.uniform(-.16,.16,(2,1,1,3,3))
        # A positive two-sided graph, with true correlated exteriors.
        p=p0[:,:1]*p0[:1]*q0*np.exp(U*h+V*g)
        p/=p.sum()
        b,c=rng.uniform(.28,.57,2)
        X=U*b+h/b
        Y=V*c+g/c
        # Axis order U,V,x,y. Integrate against plain Lebesgue
        # using Gaussian quadrature times the density ratios.
        def channel(s):
            return np.exp(-0.5*(N-s[...,None])**2)*W
        m=np.einsum('ijkl,ijklx,ijkly->ijxy',p,channel(X),channel(Y),optimize=True)
        close(m.sum(),1.,2e-12)
        def I(a,b,c=()):
            return (m*info(m,a,b,c)).sum()
        G=I([0],[1])
        J=I([2],[3])
        vals=[I([2],[3],C) for C in ([0],[1],[0,1])]
        residuals=[I([0],[1,3],[2]),I([1],[0,2],[3]),
                   J-G-I([2],[1],[0])-I([2],[3],[1]),
                   J-vals[0]-vals[1]+vals[2]-G]
        worst=max(worst,*map(abs,residuals))
        bound=(p*(h*h/(2*b*b)+g*g/(2*c*c))).sum()
        assert -1.e-10 <= J-G <= bound+1.e-10
        n+=1
    print("SH12--14 two lifts, cases / max residual",n,format(worst,'.3g'))
    assert n==32 and worst<5.e-11

def fcap(z):
    A=1+np.sqrt(1+z)
    return 2*np.log(A)-np.log(z)+2/A


def double_heat():
    # Lebesgue integrals by quadrature. Use 2x2 signs with nontrivial marginals.
    Wt,wt=np.polynomial.legendre.leggauss(15)
    g,ww=np.polynomial.hermite.hermgauss(36)
    g=g*np.sqrt(2)
    ww=ww*np.exp(0.5*g*g)/math.sqrt(math.pi)
    def observations(t,X):
        return ww*np.exp(-.5*(g-np.sqrt(t)*X[:,None])**2)
    def run(x,y,p):
        def heat(t,s):
            fx,fy=observations(t,x),observations(s,y)
            M=fx.T@p@fy
            mx=fx.T@(p*x[:,None])@fy/M
            my=fx.T@(p*y[None,:])@fy/M
            c=fx.T@(p*x[:,None]*y[None,:])@fy/M-mx*my
            u=mx-(M*mx).sum(axis=1,keepdims=True)/M.sum(axis=1,keepdims=True)
            v=my-(M*my).sum(axis=0,keepdims=True)/M.sum(axis=0,keepdims=True)
            return M,M/M.sum(axis=1,keepdims=True)/M.sum(axis=0,keepdims=True),u*v,c
        a=np.array([1.001,1.7,3.,8.,100.,1.e4])[:,None,None]
        M,r,uv,c=heat(1,1)
        D=((fcap(1/a)-fcap(r/a))*M).sum(axis=(1,2))
        assert 0 < D.min() and np.diff(D).min()>0
        L0=(np.log(r)*M).sum()
        base=0.
        tot=0.
        pos=0.
        for t,w in zip((Wt+1)*.5,wt*.5):
            for s,z1 in zip((Wt+1)*.5,wt*.5):
                M,r,uv,c=heat(t,s)
                z=r/a
                omega=(4+3*z)/((4+z)*np.sqrt(1+z))
                ell=z*(4+z)/(8*(1+z)**2.5)
                correction=uv+4*(1+z)/(4+z)*c
                close(1-omega**2,z**3/(4+z)**2/(1+z))
                loss=ell*correction**2
                cost=omega*c**2
                tot+=w*z1*((cost-loss)*M).sum(axis=(1,2))
                pos+=w*z1*(cost*M).sum(axis=(1,2))
                base+=w*z1*(M*c*c).sum()
        assert np.all(pos>=tot-1.e-12) and np.all(pos<=base+1.e-12)
        return max(abs(base-2*L0),np.max(np.abs(tot-2*D)))
    err,n=0.,0
    for s in (.25,.5,.75):
        for A in ([[11,3],[2,12]],[[3,9],[14,2]],[[1,36],[2,4]],[[14,10],[9,16]]):
            p=np.array(A)/np.sum(A)
            err=max(err,run(np.array([-.83,.91]),np.array([-s,s]),p))
            n+=6
    print("SH26--29 capped integrals / max residual",n,format(err,'.4g'))
    assert err<3.e-7

def hidden_sign(rng):
    # Four local labels for each underlying word, and one shared relative sign.
    n=0
    for i,j in product(range(1,11),range(1,11)):
        for _ in range(10):
            a = rng.integers(1,1000,size=(i,2,j,2)).astype(float)
            p = a+a[:,::-1,:,::-1]
            p/=p.sum()
            bar = (p+p[:,::-1])*0.5
            L=info(p,[0,1],[2,3])
            J=info(bar,[0,1],[2,3])
            close(L-J,np.log(p/bar))
            close(J,J[:,::-1])
            close(J,J[:,:,:,::-1])
            assert (L-J<=math.log(2)+1.e-12).all()
            D=(p*(L-J)).sum()
            close(D,(p*L-bar*J).sum())
            assert -1.e-12<=D<=math.log(2)+1.e-12
            n+=1
    print('SH30 relative centers', n)
    assert n==1000


def rare():
    # A soft multiplier caps events paid for by vanishing mass.
    for r in range(4,65):
        p=1/r
        eq=1-p
        # diag law: common atom 1-p, 2^(r^2) equiprobable rare atoms.
        K=eq*(-math.log(eq))+p*(math.log(r)+r*r*math.log(2))
        a=1+r
        d=fcap(1/a)-eq*fcap(1/(a*eq))
        tail_lo=-math.log(p)+r*r*math.log(2)
        if tail_lo<240:
            d-=p*fcap(math.exp(tail_lo)/a)
        else:
            assert 2*math.exp(-(tail_lo-math.log(a))/2)<1.e-47
        assert K>r*.69
        assert -1.e-12 < d <= p*fcap(1/a)-eq*math.log(eq)+1.e-11
    print("SH26 rare diagonal laws",61)


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--lean'])
    rng=np.random.default_rng(215)
    mirror(rng)
    geometry()
    shell(rng)
    cuts(rng)
    local_gaussian(rng)
    double_heat()
    hidden_sign(rng)
    rare()
    if '--lean' in sys.argv:
        lean()
