"""Finite genuine SU(2) Hessian and slice flux tests. Python 3 and NumPy."""
import argparse
from itertools import product, combinations
from pathlib import Path
import re
import numpy as np


def cross(x):
    m=np.zeros(x.shape[:-1]+(3,3))
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        m[...,i,j]=-x[...,k]
        m[...,j,i]=x[...,k]
    return m


def mul(x,y):
    return np.concatenate((x[0:1]*y[0:1]-x[1:]@y[1:],
                           x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:],y[1:])))


def exponential(x):
    r=np.linalg.norm(x)
    return np.r_[np.cos(r), np.sinc(r/np.pi)*x]


def adjoint(q):
    c=cross(q[1:])
    return np.eye(3)+2*q[0]*c+2*c@c


def grid(n):
    pts=list(product(range(n),repeat=4))
    shift=np.zeros((len(pts),4),dtype=int)
    for x,p in enumerate(pts):
        for i in range(4):
            y=list(p)
            y[i]=(y[i]+1)%n
            shift[x,i]=pts.index(tuple(y))
    return shift


def matrices(n, b):
    shift=grid(n)
    v=n**4
    g=np.zeros((12*v,3*v))
    h=np.zeros((12*v,12*v))
    j=np.zeros((v,4,3))
    B=[exponential(x) for x in b]
    P=np.zeros((4,4,3))
    def block(x,i):
        return slice(12*x+3*i,12*x+3*i+3)
    for x in range(v):
        for i in range(4):
            g[block(x,i),3*x:3*x+3]=np.eye(3)
            y=shift[x,i]
            g[block(x,i),3*y:3*y+3]=-adjoint(B[i])
        for i,l in combinations(range(4),2):
            origin=np.array([1.,0.,0.,0.])
            terms=[]
            for y,r,sgn in ((x,i,1),(shift[x,i],l,1),
                            (shift[x,l],i,-1),(x,l,-1)):
                if sgn<0:
                    origin=mul(origin,B[r]*[1,-1,-1,-1])
                terms.append((y,r,sgn*adjoint(origin)))
                if sgn>0:
                    origin=mul(origin,B[r])
            p=origin[1:]
            P[i,l]=p
            P[l,i]=-p
            for a,(y,r,m) in enumerate(terms):
                j[y,r]+=m.T@p
                h[block(y,r),block(y,r)]+=origin[0]*np.eye(3)
                for z,s,u in terms[a+1:]:
                    w=m.T@(origin[0]*np.eye(3)-cross(p))@u
                    h[block(y,r),block(z,s)]+=w
                    h[block(z,s),block(y,r)]+=w.T
    assert np.max(np.abs(j-j.mean(axis=0,keepdims=True)))<1e-13
    return g,h,j[0],P


def deriv(n,b,v):
    m=3*n**4
    d=np.zeros((m,m))
    for x,row in enumerate(grid(n)):
        for i,y in enumerate(row):
            d[3*x:3*x+3,3*y:3*y+3]-=2*cross(v[i])@adjoint(exponential(b[i]))
    return d+d.T


def check_ward():
    rng=np.random.default_rng(695)
    for n in (2,3):
        b=rng.standard_normal((4,3))*.067
        g,h,j,p=matrices(n,b)
        err=np.max(np.abs(g.T@h@g-.5*deriv(n,b,j)))
        assert err<1e-12,err
        delta=g.T@g
        L=h+g@g.T
        for i in range(4):
            idx=[12*x+3*i+j for x in range(n**4) for j in range(3)]
            sub=L[np.ix_(idx,idx)]-delta
            pred=.5*deriv(n,b,p[i])
            # For unit quaternions the symmetric part of P is scalar.
            for k in range(4):
                u=p[i,k]
                if not np.any(u):
                    continue
                shift=grid(n)
                comp=np.zeros_like(delta)
                for x,row in enumerate(shift):
                    comp[3*x:3*x+3,3*x:3*x+3]=np.eye(3)
                    y=row[k]
                    comp[3*x:3*x+3,3*y:3*y+3]=-adjoint(exponential(b[k]))
                pred+=(np.sqrt(1-u@u)-1)*(comp.T@comp)
            e=np.max(np.abs(sub-pred))
            assert e<1e-12,e
        print("SU(2) Ward n",n,"max error",f"{err:.3g}")


def check_flux():
    # Full logarithmic link chart. The Wilson factor may be omitted in
    # this divergence identity because it is invariant under vertex gauges.
    rng=np.random.default_rng(696)
    n=2
    v=n**4
    b=rng.normal(size=(4,3))*.02
    g,_,_,_=matrices(n,np.zeros_like(b))
    vertices=np.kron(np.linalg.qr(np.ones((v,1)),mode='complete')[0],np.eye(3))
    const=vertices[:,:3]
    high=vertices[:,3:]
    C=np.kron(np.ones((v,1))/np.sqrt(v),np.eye(12))
    Y=np.linalg.qr(np.c_[g@high,C],mode='complete')[0][:,high.shape[1]+12:]
    dot=g@high@rng.normal(size=(high.shape[1],Y.shape[1]))*.09
    coord=rng.normal(size=(Y.shape[1]+12,))*.125
    shift=grid(n)
    R=np.tile(np.array([adjoint(exponential(z)) for z in b]),(v,1,1))
    def evaluate(s,x):
        basis=np.c_[Y+s*dot,C]
        y=(basis@x).reshape(-1,3)
        t=np.linalg.norm(y,axis=1)
        mat=cross(y)
        rot=np.eye(3)+np.sinc(2*t/np.pi)[:,None,None]*2*mat
        rot+=2*np.sinc(t/np.pi)[:,None,None]**2*(mat@mat)
        J=np.eye(3)+np.sinc(t/np.pi)[:,None,None]**2*mat
        J+=((1-np.sinc(2*t/np.pi))/t**2)[:,None,None]*(mat@mat)
        inv=np.linalg.inv(J)
        X=np.zeros_like(g)
        for a,(e,z) in enumerate(zip(inv,shift.ravel())):
            i=a//4
            X[3*a:3*a+3,3*i:3*i+3]=e
            X[3*a:3*a+3,3*z:3*z+3]=-e@rot[a]@R[a]
        M=np.c_[X@high,basis]
        rhs=np.c_[dot@x[:-12],X@const]
        out=np.linalg.solve(M,rhs)
        p=out[:high.shape[1]]
        phi=(high@p[:,0]).reshape(v,3)
        xi=0.
        for j in range(3):
            y0=const[:,j].reshape(v,3)
            xi-=2*np.cross(y0,phi).ravel()@(high@p[:,j+1])
        logmu=np.linalg.slogdet(M)[1]+np.linalg.slogdet(J)[1].sum()
        return logmu,out[high.shape[1]:,0],xi
    base,u,xi=evaluate(0.,coord)
    hs=1e-5
    ds=(evaluate(hs,coord)[0]-evaluate(-hs,coord)[0])/(2*hs)
    div=0.
    for i,unit in enumerate(np.eye(len(coord))):
        a,x,_=evaluate(0.,coord+hs*unit)
        b0,y,_=evaluate(0.,coord-hs*unit)
        div+=(np.exp(a-base)*x[i]-np.exp(b0-base)*y[i])/(2*hs)
    assert abs(ds-div-xi)<5e-7,(ds,div,xi)
    assert abs(xi)>1e-6
    print("slice flux",len(coord),"difference",f"{ds-div:.9g}",
          "missing constant vertex",f"{xi:.9g}","error",f"{ds-div-xi:.2g}")


def check_shifts():
    # The 11 transverse coefficient is exactly (lambda-lambda_1)/lambda^2.
    # On each shifted grid remove p=0 before the shift.
    for n in (6,10,16,24):
        p=2*np.pi*np.arange(n)/n
        q=np.meshgrid(p,p,p,p,indexing="ij",sparse=True)
        d=sum(2-2*np.cos(z) for z in q[1:])
        a=2-2*np.cos(q[0])+d
        a[0,0,0,0]=np.inf
        ap=2*np.sin(q[0])
        app=2*np.cos(q[0])
        kpp=(d*(6*ap**2/a**4-2*app/a**3))/n**2
        c0=kpp.mean()
        c1=((np.cos(q[1])-1)*kpp).mean()
        assert abs(n*n*c0)<1 and abs(n**3*c1)<1
        print("shift n",n,"scaled constant and difference",
              f"{c0*n*n:.8g}",f"{c1*n**3:.8g}")


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--standalone",action="store_true")
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    nums=[]
    for name in root.glob("*.md"):
        text=name.read_text()
        nums.extend(map(int,re.findall(r"\\tag\{([0-9]+)\}",text)))
        for left,right in (("{","}"),(r"\[",r"\]"),(r"\(",r"\)")):
            assert text.count(left)==text.count(right),(name,left)
        for ref in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)",text):
            if ref.startswith(("http://","https://")) or (args.standalone and ref.startswith("../")):
                continue
            assert (root/ref.split("#")[0]).is_file(),(name,ref)
    assert sorted(nums)==list(range(929,956)),sorted(nums)
    check_ward()
    check_flux()
    check_shifts()
    print("bulk-nine69 checks passed",len(nums),"numbers")


if __name__ == "__main__":
    main()
