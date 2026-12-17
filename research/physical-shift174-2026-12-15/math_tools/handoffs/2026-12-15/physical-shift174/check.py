"""Independent deterministic finite checks for SF1–45. No Wilson sampling."""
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
    results = re.findall(r"'Shift174\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Shift174\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 28
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)




def near(x,y,t=3e-10):
    np.testing.assert_allclose(x,y,atol=t,rtol=t)


def reserve(rng):
    # Product of nonconstant one-dimensional calibrators.  The implicit
    # common displacement and all Jacobian columns are solved independently.
    count, err = 0,0.
    for N,M in product((1,3,5,9),(2,4,7,11)):
        size=N*M
        c=rng.uniform(-.25,.25,size)
        def energy(z):
            return z+c*np.sin(z)
        def psi(z):
            return 1+c*np.cos(z)
        def transform(z,v):
            lo,hi=-2.,2.
            target=energy(z).sum()+v.sum()
            for _ in range(58):
                a=(lo+hi)/2
                if energy(z+a+v).sum()>target:
                    hi=a
                else:
                    lo=a
            return z+v+(lo+hi)/2
        for case in range(12):
            z=rng.uniform(-2.,2.,size)
            p=rng.normal(size=M)/3
            v=np.tile(p/N,N)
            w=rng.uniform(-.3,.3,size)
            near(v@v,p@p/N)
            P=p.mean()
            near(v-(P/N),np.tile((p-P)/N,N))
            zz=transform(z,v)
            near(energy(zz).sum()-energy(z).sum(),p.sum())
            near(transform(zz,-v),z)
            near(transform(zz,w),transform(z,v+w))
            Q=psi(zz).sum()
            g=(psi(z)-psi(zz))/Q
            mat=np.eye(size)+g[None,:]
            near(np.linalg.det(mat),psi(z).sum()/Q)
            e=2e-5
            finite=(transform(z+e*w,v)-transform(z-e*w,v))/(2*e)
            err=max(err,float(np.max(abs(finite-mat@w))))
            near(finite,mat@w)
            # SF6: test against all simultaneous speeds, not just the mean.
            R=np.ones(size)/Q
            Rb=w+R*((1-psi(zz))@w)
            near((transform(z,v+e*w)-transform(z,v-e*w))/(2*e),Rb)
            near(psi(zz)@Rb,w.sum())
            # Evaluate all fields against a single random cotangent.
            L=rng.normal(size=size)
            B=L/psi(zz)
            d=w*(psi(zz)-1)
            Ro=R@L
            Bo=B.mean()
            P0=B.reshape(N,M).mean(axis=1)
            s=d.reshape(N,M).sum(axis=1)
            cross=sum((s[i]-s[j])*(P0[i]-P0[j])
                      for i in range(N) for j in range(i))/N
            inside=d@(B-np.repeat(P0,M))
            near(inside+cross,d@(B-Bo))
            near(Rb@L-w@B,w@(L-psi(zz)*B)+inside+cross-d.sum()*(Ro-Bo))
            a=rng.normal(size=M)
            b=rng.normal(size=M)
            b-=b.mean()
            Eb=np.tile(b/N,N)
            Rb=Eb+R*((1-psi(zz))@Eb)
            angle=float(rng.normal())
            c1=angle-B@np.tile(a/N,N)
            c2=B@np.tile((a-b-a.mean())/N,N)
            c3=a.sum()*(Bo-Ro)
            c4=Eb@B-Rb@L
            near(c1+c2+c3+c4,angle-Rb@L-a.sum()*Ro)
            count+=1
    print("SF5–15    implicit common reserve, all partner contrasts",
          count,"worst directional residual %.2g"%err)


def crossing():
    total=0
    for j,k in product(range(1,22),range(1,30)):
        cols=[]
        for t in range(1,k+1):
            weights=[F(1+(j+i*t)%13) for i in range(9)]
            length=[F(i+1,45) for i in range(9)]
            vel=[F((t*j+i*3)%9,7) for i in range(9)]
            cap=1/sum(l*l/p for l,p in zip(length,weights))
            g=[cap*l/p for l,p in zip(length,weights)]
            assert sum(a*b for a,b in zip(g,length))==1
            assert sum(a*a*p for a,p in zip(g,weights))==cap
            assert cap<=sum(weights)
            m=min(a*p/l for a,p,l in zip(vel,weights,length))
            v=sum(a*a*p for a,p in zip(vel,weights))
            cols.append((cap,v,m))
            total+=1
        C,V,M=map(sum,zip(*cols))
        assert M*M<=C*V
    # Periodic triangular pulses.  Same exponent as the smoothed SF26.
    for R,k in product(range(2,41),range(1,15)):
        width=F(1,R**k)
        assert width*R**k/(k+1)==F(1,k+1)
        assert width*(2*R/width)**2==4*R**(k+2)
    print("SF19–26   exact inverse cell weights, summed flux and pulse checks",total)


def cells(rng):
    # Δ=grad*grad on a finite four-torus. Treat the zero Fourier mode
    # explicitly rather than regularising the reciprocal at the origin.
    cases=0
    for ell in (2,4,6,8,10,12):
        shape=(ell,)*4
        symbol=np.array([np.exp(2j*np.pi*p/ell)-1 for p in np.indices(shape)])
        eig=np.sum(abs(symbol)**2,axis=0)
        inv=np.divide(1.,eig,out=np.zeros_like(eig),where=eig>0)
        def div(v):
            return np.sum(np.conj(symbol)*v,axis=0)
        def lift(x):
            return symbol*inv*x
        for _ in range(3):
            a0=rng.normal(size=shape)
            F0=rng.normal(size=(4,)+shape)
            a=np.fft.fftn(a0,norm="ortho")
            flux=np.fft.fftn(F0,axes=(1,2,3,4),norm="ortho")
            d=a-div(flux)
            for r in (.8,1.,1.6,3.,6.,20.):
                low=eig<=r**-2
                p=low*d
                J0=lift(a*(~low))
                J1=lift(low*div(flux))
                near(a-p,div(J0+J1))
                near(np.linalg.norm(J0+J1)**2,
                     np.linalg.norm(J0)**2+np.linalg.norm(J1)**2)
                assert np.linalg.norm(J0)<=r*np.linalg.norm(a)+1e-10
                assert np.linalg.norm(J1)<=np.linalg.norm(flux)+1e-10
                assert np.all(inv*(~low)<=2/(eig+r**-2)+1e-12)
                near(np.fft.ifftn(p,norm="ortho").real.sum(),a0.sum())
                cases+=1
    print("SF32–44   real 4D cell flux, low and high components",cases)

def quaternion(a,b):
    scalar=a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(axis=-1)
    vec=a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])
    return np.concatenate([scalar[...,None],vec],axis=-1)


def plaq(U,mu,nu):
    f=quaternion(U[mu],np.roll(U[nu],-1,axis=mu))
    g=quaternion(U[nu],np.roll(U[mu],-1,axis=nu))
    return 1-(f*g).sum(axis=-1)


def su2_local(rng):
    num=0
    for L in (4,8,12):
        U=rng.normal(size=(4,L,L,L,L,4))
        U/=np.linalg.norm(U,axis=-1,keepdims=True)
        W=rng.normal(size=U.shape)
        W[...,0]=0
        mag=np.linalg.norm(W,axis=-1,keepdims=True)
        for beta in (1.,2.299188,4.5):
            e=1e-5
            def tilt(t):
                R=np.cos(mag*t/np.sqrt(beta))*np.array([1.,0,0,0])
                R=R+W*np.sin(mag*t/np.sqrt(beta))/mag
                return quaternion(R,U)
            up,um=tilt(e),tilt(-e)
            energy=np.zeros((L,)*4)
            corner=np.zeros_like(energy)
            slope=np.zeros_like(energy)
            for mu in range(4):
                for nu in range(mu):
                    j,k=[i for i in range(4) if i not in (mu,nu)]
                    face=plaq(U,mu,nu)
                    df=(plaq(up,mu,nu)-plaq(um,mu,nu))*beta/(2*e)
                    energy+=beta*face
                    for b,c in product((0,1),repeat=2):
                        corner+=np.roll(face,(-b,-c),(j,k))*beta/4
                        slope+=np.roll(df,(-b,-c),(j,k))/4
                    num+=face.size
            near(corner.sum(),energy.sum())
            # Independent gradient by collecting each edge's forward and
            # backward plaquette staples.
            deriv=np.zeros_like(energy)
            dU=quaternion(W,U)/np.sqrt(beta)
            for mu in range(4):
                for nu in range(4):
                    if nu==mu:
                        continue
                    upath=quaternion(U[mu],np.roll(U[nu],-1,axis=mu))
                    vpath=quaternion(U[nu],np.roll(U[mu],-1,axis=nu))
                    first=quaternion(dU[mu],np.roll(U[nu],-1,axis=mu))
                    last=quaternion(U[nu],np.roll(dU[mu],-1,axis=nu))
                    deriv-=beta*((first*vpath).sum(axis=-1)
                                 +np.roll((upath*last).sum(axis=-1),1,axis=nu))
            near(slope.sum(),deriv.sum(),2e-7)
    print("SF32–33   SU(2) faces and cubical action on deterministic test fields",num)


def chessboard():
    # 2D Ising gauge square. The relation product of all plaquettes = 1
    # gives Z = product cosh(t_i) + product sinh(t_i).
    # Keep the local RP inequality separate from SF39 at a bare point.
    count=0
    for size in (4,8,16,32):
        for v in range(1,85):
            odds=[F((i*v+4)%17+1,19) for i in range(size)]
            mixed=1+math.prod(odds)
            assert mixed**size <= math.prod(1+x**size for x in odds)
            count+=1
    print("SF39–40   exact finite 2D Z2 chessboard sanity checks",count)


def scales():
    count=0
    for b,k in product(range(1,14),range(1,61)):
        L=F(2**(6*k))
        V=L**4
        d=F(1,b**6)
        r=F(2**(4*k)*b)
        assert r*r*d==V/r**4==F(2**(8*k),b**4)
        a=b**20*d
        for j in range(1,10):
            t=F(7**(3*j))
            assert a*t<=t**2+a**2/4
            count+=1
    print("SF44–45   exact optimisation and absorption",count)


def audit():
    here=Path(__file__).resolve().parent
    codes=[]
    for stem in ('FAMILY','CROSSING','BLOCKS'):
        s=(here/(stem+'.md')).read_text()
        codes.extend(int(x) for x in re.findall(r'\\tag\{SF(\d+)\}',s))
    assert codes==list(range(1,46)),codes
    for path in here.glob('*.md'):
        for target in re.findall(r'\]\(([^)]+)\)',path.read_text()):
            if '://' not in target:
                assert (here/target.split('#')[0]).is_file(), (path,target)
    print('SF1–45    numbers and local sources checked')


if __name__=='__main__':
    gen=np.random.default_rng(17412017)
    reserve(gen)
    crossing()
    cells(gen)
    su2_local(gen)
    chessboard()
    scales()
    audit()
    if '--lean' in sys.argv:
        lean()
    print('PASS finite checks only, no Wilson production ensemble.')
