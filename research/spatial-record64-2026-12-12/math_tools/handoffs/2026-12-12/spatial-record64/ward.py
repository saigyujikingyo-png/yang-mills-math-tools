"""Proof constants, pressure check and the raw (unprojected) gauge identity."""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
import itertools

import numpy as np
import fieldcheck as fc


def ratio_lower(x):
    def bound(n):
        s=F(0)
        for k in range(36):
            s+=(x/2)**(n+2*k)/(factorial(k)*factorial(n+k))
        t=(x/2)**(n+72)/(factorial(36)*factorial(n+36))
        q=(x/2)**2/(37*(37+n))
        assert 0<q<1
        return s,s+t/(1-q)
    return bound(2)[0]/bound(1)[1]


def arithmetic():
    beta=F('2.299188')
    r,r6=F('.47916'),F('.865')
    assert ratio_lower(beta)>r and ratio_lower(6*beta)>r6
    a,b=F('1.633'),F('1.733')
    assert a*a>F(8,3) and b*b>3
    low=((3*r/2+r6/6)/(24*a+6*b))**2
    assert low>F('.00030') and low*865>F('.2595')
    assert low*865-F('.000459')/2>F('.2595')
    # Homogeneous quadratic identities checked at three slopes, in Q.
    for x in (-1,0,1):
        Q=F(4,15)-F(4,3)*x+F(8,3)*x*x
        assert Q-(F(1,4)-F(3,2)*x)**2==F((7-10*x)**2,240)
        assert Q-(F(1,2)-F(3,2)*x)**2==F((1+5*x)**2,60)
    # (48), via t^2 Z'' + 3t Z' = (t^2+k(k+2)) Z.
    for k in range(65):
        for j in range(80):
            a=k+2*j
            assert a*(a+2)-k*(k+2)==4*j*(j+k+1)
    return str(low)


def matching(tree):
    remaining={(tuple(x),i) for x in itertools.product(range(12),repeat=3)
               for i in range(3) if not tree[(1+i,0)+x]}
    assert len(remaining)==3457
    def incoming(v,i):
        w=list(v)
        w[2-i]=(w[2-i]-1)%12
        return tuple(w),i
    count=0
    for sweep in (True,False):
        for v in itertools.product(range(12),repeat=3):
            edges=[e for i in range(3) for e in [(v,i),incoming(v,i)] if e in remaining]
            while len({e[1] for e in edges})>=2:
                assert sweep
                e=edges.pop()
                f=next(w for w in edges if w[1]!=e[1])
                edges.remove(f)
                remaining.remove(e)
                remaining.remove(f)
                count+=1
    assert len(remaining)<=1728 and count>=865
    return count


def forces(u):
    """All eight outgoing forces at each vertex, normalized by beta."""
    out=[]
    for i in range(4):
        h=sum(sum(fc.staple(u,i,j)) for j in range(4) if j!=i)
        plus=fc.mul(h,u[i]*fc.CONJ)[...,1:]
        minus=fc.shift(fc.mul(h*fc.CONJ,u[i]),i,-1)[...,1:]
        out.append((plus,minus))
    return np.array(out)


def raw():
    digest=sha256()
    tree,_=fc.geometry()
    num=matching(tree)
    err=0.
    action=0.
    for c in range(8):
        for d in (16,48):
            data=(fc.DATA/('chain%d_draw%d.f32'%(c,d))).read_bytes()
            digest.update(data)
            a=np.frombuffer(data,'<f4').astype(float).reshape(fc.SHAPE+(4,4))
            u=np.moveaxis(a/np.linalg.norm(a,axis=-1,keepdims=True),-2,0)
            s=forces(u)
            err=max(err,np.abs(s.sum(axis=(0,1))).max())
            v,_=fc.gauge(u,tree)
            t=forces(v)
            err=max(err,np.abs(t.sum(axis=(0,1))).max())
            # Orthogonal adjoint action on both outgoing axes at a vertex.
            a0=np.einsum('i...c,i...c->i...',s[:,0],s[:,1])
            b0=np.einsum('i...c,i...c->i...',t[:,0],t[:,1])
            err=max(err,np.abs(a0-b0).max())
            for i,j in itertools.combinations(range(1,4),2):
                u0=(s[i,0]*s[j,0]).sum(axis=-1)
                v0=(t[i,0]*t[j,0]).sum(axis=-1)
                err=max(err,np.abs(u0-v0).max())
            # One-coordinate finite difference, using the full plaquette action.
            v=u.copy()
            e=(1+(c%3),3 if d==48 else 0,c,5,2)
            a=np.zeros(4)
            a[0]=np.cos(.37)
            a[1+c%3]=np.sin(.37)
            v[e]=fc.mul(a,u[e])
            diff=fc.plaquettes(v)
            v[e]=fc.mul(a*fc.CONJ,u[e])
            deriv=(diff-fc.plaquettes(v)).sum()/(2*np.sin(.37))
            action=max(action,abs(deriv-s[(e[0],0,*e[1:],c%3)]))
    assert digest.hexdigest()==fc.EXPECTED
    assert err<2e-12 and action<3.e-14
    return dict(match=num,inputs=16,vertices=16*6*12**3,frame_err=err,force_err=action)


if __name__=='__main__': print(arithmetic(),raw())
