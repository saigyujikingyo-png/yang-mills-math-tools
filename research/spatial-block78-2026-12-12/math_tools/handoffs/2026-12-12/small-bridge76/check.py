"""Recheck the scalar constants, finite block algebra and SU(2) flat path."""
from fractions import Fraction as F
from pathlib import Path
import os
import re
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(7601)


def exact():
    # d_b = sinh(b*w)/sinh(w), including the zero mode.
    for u in [F(0),F(1,10**6),F(1,75),F(1,2),F(4),F(12)]:
        d=[F(0),F(1)]
        for b in range(2,50):
            d.append((2+u)*d[-1]-d[-2])
            if not u:
                assert d[b]==b
            for k in range(1,b):
                v=d[k]*d[b-k]/d[b]
                assert 0<v<=F(k*(b-k),b)
                assert u*(u+4)*v*v<=1
    # Substitution m ~ (L/h)^1/2, V <= L^3, K <= C L^2, ell,T <= C L.
    for a in [F(0),F(1,50),F(1,9),F(1,7)]:
        b=(1+a)/2
        ex=[b-4*a,1-b-F(5,2)*a,2-3*b-2*a,2-2*b-4*a]
        assert min(ex)==(1-7*a)/2
        assert 2-b-3*a>0
        if a<=F(1,9):
            assert F(2,3)-6*a>=0 and 2-9*a>0
        if a==F(1,50):
            assert min(ex)==F(43,100)
            assert F(1,3)-10*a==F(2,15)
    print("exact tridiagonal cofactors and scaling powers verified")


def omega(x):
    return 2*np.arcsinh(np.sqrt(np.maximum(0,x))/2)


def determinant():
    # Jensen against the pinned reference, here without a chart restriction.
    for m in [2,4,9,16]:
        for n in [1,3,7]:
            eye=np.eye(n)
            step=2*np.eye(m-1)-np.eye(m-1,k=1)-np.eye(m-1,k=-1)
            kinetic=np.kron(step,eye)
            U=rng.normal(size=(n,n))
            U[n//2:]=0
            base=kinetic+np.kron(np.eye(m-1),U.T@U)
            inv=np.linalg.inv(base)
            lam=np.linalg.svd(U,compute_uv=False)
            w=2*np.arcsinh(lam/2)
            det=sum(np.log(np.sinh(m*x)/np.sinh(x)) if x>0 else np.log(m) for x in w)
            assert abs(det-np.linalg.slogdet(base)[1])<1e-9
            real=kinetic.copy()
            for j in range(m-1):
                s=slice(j*n,(j+1)*n)
                v=inv[s,s]
                assert np.linalg.norm(U@v,ord=2)<=.5000000001
                G=rng.normal(size=(n,n))
                G[j%(n+1):]=0
                real[s,s]+=G.T@G
                D=G-U
                charge=2*np.trace(D@v@U.T)+np.trace(D@v@D.T)
                assert abs(charge-np.trace(v@(G.T@G-U.T@U)))<1e-9
                assert charge<=np.sqrt(n)*np.linalg.norm(D)+m*np.linalg.norm(D)**2+1e-10
            assert np.linalg.slogdet(real)[1] <= det+np.trace(inv@(real-base))+1e-9
    print("noncommuting changing-rank block costs verified")


def adjoint(axis,angle):
    a=axis/np.linalg.norm(axis)
    return (np.cos(angle)*np.eye(3)+(1-np.cos(angle))*np.outer(a,a)
            +np.sin(angle)*np.cross(a,np.eye(3)).T)


def su2():
    # Rectangular, including an odd period. The holonomy is central at s=0,1.
    shape=(4,5,6)
    p=np.stack(np.meshgrid(*(2*np.pi*np.arange(n)/n for n in shape),indexing="ij"),axis=-1)
    def f(t):
        return omega(np.sum(2-2*np.cos(p+np.array([t/shape[0],0,0])),axis=-1)).sum()
    v=np.prod(shape)
    eye=np.eye(3*v)
    shifts=[np.roll(np.eye(v).reshape(*shape,v),-1,axis=i).reshape(v,v) for i in range(3)]
    ranks=[]
    for s in (0.,.18,.5,1.):
        Ts=[np.kron(shifts[i],adjoint(np.array([1.,2.,3.]),2*np.pi*s/shape[0])
                    if i==0 else np.eye(3)) for i in range(3)]
        x,y,z=[eye-t for t in Ts]
        o=np.zeros_like(x)
        C=np.block([[y,-x,o],[z,o,-x],[o,z,-y]])
        vals=np.linalg.svd(C,compute_uv=False)
        ranks.append(np.count_nonzero(vals>1e-9))
        total=np.arcsinh(vals/2).sum()
        assert abs(total-(f(0)+f(2*np.pi*s)+f(-2*np.pi*s)))<1e-8
    assert ranks==[6*(v-1),6*v-2,6*v-2,6*(v-1)]
    # Transform the two integrable endpoint singularities into bounded integrands.
    u,weights=np.polynomial.legendre.leggauss(60)
    y=np.pi*(u+1)/2
    s=(1-np.cos(y))/2
    ds=weights*np.pi*np.sin(y)/4
    W=2*np.array([f(2*np.pi*t)-f(0) for t in s])
    assert np.all(W>0)
    speed=np.sqrt(2*W)
    ell=np.sqrt(v)*np.pi/shape[0]
    dt=ell*ds/speed
    action=ell*np.dot(ds,speed)
    assert abs(action-np.dot(dt,W+speed**2/2))<1e-11
    print("SU(2) flat path ranks",ranks,"T*, action",dt.sum(),action)


def expq(a):
    r=np.linalg.norm(a,axis=-1,keepdims=True)
    return np.concatenate([np.cos(r),a*np.sinc(r/np.pi)],axis=-1)


def product(q,p):
    x=q[...,0:1]
    y=q[...,1:]
    z=p[...,0:1]
    w=p[...,1:]
    return np.concatenate([x*z-np.sum(y*w,axis=-1,keepdims=True),
                           x*w+z*y+np.cross(y,w)],axis=-1)


def curl_adjoint(w):
    z=np.zeros_like(w)
    for v,(i,j) in enumerate([(0,1),(0,2),(1,2)]):
        z[i]+=w[v]-np.roll(w[v],1,axis=j)
        z[j]+=np.roll(w[v],1,axis=i)-w[v]
    return z


def face(p):
    q=expq(p)
    out=[]
    for i,j in [(0,1),(0,2),(1,2)]:
        out.append(product(q[i],np.roll(q[j],-1,axis=i))
                  -product(q[j],np.roll(q[i],-1,axis=j)))
    return np.array(out)


def ramp():
    for shape in [(4,4,4),(4,5,17)]:
        L=max(shape)
        for scale in (0.,1e-6,.015,1.):
            t=rng.normal(size=(3,1,1,1,3))
            z=curl_adjoint(rng.normal(size=(3,*shape,3)))
            z=z/np.linalg.norm(z)
            p=t+scale*z
            p=p/(10*L*np.linalg.norm(p))
            assert np.linalg.norm(sum(p[i]-np.roll(p[i],1,axis=i) for i in range(3)))<1e-11
            base=np.linalg.norm(face(p))
            for s in np.linspace(0,1,9):
                assert np.linalg.norm(face(s*p))<=1.1*base+1e-12
    print("SU(2) radial endpoint checks passed")


def documents():
    for name in ("BLOCK.md","CENTRE.md","README.md"):
        data=(ROOT/name).read_text()
        assert data.count(r"\[")==data.count(r"\]")
        assert data.count(r"\(")==data.count(r"\)")
        for path in re.findall(r"\]\(([^)]+)\)",data):
            assert (ROOT/path).is_file(),path
    print("local links and math delimiters verified")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    exact()
    determinant()
    su2()
    ramp()
    documents()
