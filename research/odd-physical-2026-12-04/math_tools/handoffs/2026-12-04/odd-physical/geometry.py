"""Independent support and time-reflection verification of the one-sided Wilson observer."""
from itertools import product
from math import prod
import numpy as np

def words(l,axis,z,moving):
    s=max(1,(l+4)//8);w=max(1,(l+2)//4);r=min(l//2,max(2,w))
    g=[0,0,z%l];g[1-axis]=moving%l
    def path(g,a,n):
        out=[]
        for _ in range(n):
            out.append((tuple(g),a))
            g[a]=(g[a]+1)%l
        return out
    top=g.copy();top[2]=(top[2]+r)%l
    right=g.copy();right[axis]=(right[axis]+w)%l
    return set(path(g.copy(),axis,w)+path(top,axis,w)),set(path(g.copy(),2,r)+path(right,2,r))

def plaquette(l,z,a):
    origin=(0,0,z%l);right=[0,0,z%l];right[a]=1
    up=(0,0,(z+1)%l)
    return {(origin,a),(tuple(right),2),(up,a),(origin,2)}

def conflicts():
    checked=0
    for l in range(4,35,2):
        s=max(1,(l+4)//8);r=min(l//2,max(2,(l+2)//4))
        for a,shift in product(range(2),(0,s,-s)):
            edges,vert=words(l,a,0,shift)
            for (p,j),(q,k) in product(edges,repeat=2):
                if p==q:continue
                assert j==k
                # Distinct released parallel edges cannot belong to the same elementary face.
                diff=[min((aa-bb)%l,(bb-aa)%l) for aa,bb in zip(p,q)]
                assert sum(diff)!=1 or diff[j]==1
            for b,d in product(range(2),range(l)):
                face=plaquette(l,d,b);hit=bool(face & edges)
                expected=shift==0 and a==b and d in {0,l-1,r,r-1}
                assert hit==expected
                if hit:assert ((0,0,d),2) not in edges
                checked+=1
            for b in (-s,0,s):
                if b==shift:continue
                others=words(l,a,0,b)
                assert not (edges & (others[0]|others[1]))
    return checked

def trace_checks():
    rng=np.random.default_rng(8236001)
    l=6;n=3
    def su(shape):
        u=rng.normal(size=(*shape,4));u/=np.linalg.norm(u,axis=-1,keepdims=True)
        a,b,c,d=np.moveaxis(u,-1,0)
        return np.stack((a+1j*b,c+1j*d,-c+1j*d,a-1j*b),-1).reshape(*shape,2,2)
    def dag(q):return np.swapaxes(q.conj(),-1,-2)
    X=su((l,l,l,3));g=su((l,l,l));Y=X.copy()
    for a in range(3):Y[...,a,:,:]=g@X[...,a,:,:]@dag(np.roll(g,-1,axis=a))
    def reflect(x):
        y=np.take(x,(-np.arange(l))%l,axis=2)
        y[:,:,:,2]=dag(np.take(x[:,:,:,2],(-np.arange(l)-1)%l,axis=2));return y
    def ring(x,o,a,w,r):
        v=list(o);q=np.eye(2,dtype=complex)
        for axis,steps in ((a,w),(2,r),(a,-w),(2,-r)):
            for _ in range(abs(steps)):
                if steps<0:v[axis]=(v[axis]-1)%l
                e=x[(*v,axis)];q=q@(e if steps>0 else dag(e))
                if steps>0:v[axis]=(v[axis]+1)%l
        return np.trace(q).real/2
    def b(x,z):return ring(x,(1,2,z%l),0,1,1)-ring(x,(1,2,z%l),1,1,1)
    Z=reflect(X)
    err=0.
    for a,z,w,r in product(range(2),range(l),(1,2),(1,2,3)):
        err=max(err,abs(ring(X,(1,2,z),a,w,r)-ring(Y,(1,2,z),a,w,r)),
                abs(ring(Z,(1,2,z),a,w,r)-ring(X,(1,2,(-z-r)%l),a,w,r)))
    e=lambda x,z:(b(x,z)+b(x,z-1))/2
    for s in (1,2):
        assert abs(e(Z,0)-e(X,0))<1e-12
        assert abs(e(Z,s)-e(Z,-s)+e(X,s)-e(X,-s))<1e-12
    assert err<1e-12
    return err
if __name__=="__main__":
    print("release contact geometries",conflicts(),"gauge and reflection maximum",trace_checks())
