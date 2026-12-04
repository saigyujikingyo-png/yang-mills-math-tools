"""Exact conditional Gram on dependent blocks and geometric checks of the physical loops."""
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
import numpy as np

def gram_law():
    # Conditional on the latent state spins are independent, but the two blocks are dependent.
    rng=Random(85435)
    points=list(product((-1,1),repeat=4))
    laws=((F(1,9),F(3,5),F(5,6),F(8,9)),(F(5,7),F(1,5),F(6,7),F(2,3)))
    weights=[sum(prod(p if x>0 else 1-p for x,p in zip(s,r)) for r in laws)/2 for s in points]
    assert sum(weights)==1
    mu=[sum(w*s[i] for s,w in zip(points,weights)) for i in range(4)]
    lam=min(4*p*(1-p) for law in laws for p in law)
    for _ in range(128):
        b,d,c=([rng.randrange(-5,6) for i in range(n)] for n in (2,2,4))
        h=[]
        for s in points:
            a=[x-v for x,v in zip(s,mu)]
            h.append(sum(b[i]*a[i]+d[i]*a[i+2] for i in range(2))+
                     sum(c[2*i+j]*a[i]*a[2+j] for i,j in product(range(2),repeat=2)))
        avg=sum(w*x for w,x in zip(weights,h))
        var=sum(w*(x-avg)**2 for w,x in zip(weights,h))
        for old in (b,d):
            assert var>=lam*sum(x*x for x in old)+lam**2*sum(x*x for x in c)
    # Leaving Haar's (zero) mean in the second coefficient creates a false bound.
    m=F(3,4);var=1-m*m
    assert var*var<var*m*m+var*var
    # Distinct rare centers can suppress the thermal slow term with a large retained vacuum slow term.
    for n in (8,16,32,64):
        a=F(1,n);slow=2-a;fast=F(3,4)
        assert slow/(slow+fast)==F(8,11)-12*a/(11*(11-4*a))
    return 128

def geometry():
    from numpy.random import default_rng
    rng=default_rng(73115)
    def mul(a,b):
        return np.concatenate((a[...,:1]*b[...,:1]-np.sum(a[...,1:]*b[...,1:],axis=-1,keepdims=True),
                a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])),axis=-1)
    def unit(shape):
        x=rng.normal(size=shape+(4,));return x/np.linalg.norm(x,axis=-1,keepdims=True)
    def conj(x):return x*np.array([1,-1,-1,-1])
    def loop(f,a,n,b,k):
        x=np.zeros_like(f[:,:,:,0]);x[...,0]=1
        def seg(x,axis,length):
            acc=x
            for step in range(length):acc=mul(acc,np.roll(f[...,axis,:],-step,axis=axis))
            return acc
        i=seg(x,a,n);j=seg(x,b,k)
        return np.sum(mul(i,np.roll(j,-n,axis=a))*mul(j,np.roll(i,-k,axis=b)),axis=-1)
    err=0.
    for l in (4,6,8,12):
        f=unit((l,l,l,3));gauge=unit((l,l,l))
        trans=np.stack([mul(mul(gauge,f[...,a,:]),conj(np.roll(gauge,-1,axis=a))) for a in range(3)],axis=3)
        ids=(-np.arange(l))%l
        reflected=f[:,:,ids,:,:].copy()
        reflected[...,2,:]=conj(f[:,:,(ids-1)%l,2,:])
        width=max(1,(l+2)//4);r=min(l//2,max(2,width));short=max(1,(l+4)//8)
        for a,b,n,k in ((0,2,width,r),(1,2,width,r),(0,1,r,short),(1,0,r,short)):
            base=loop(f,a,n,b,k)
            # Reflection reverses the rectangular path's normal direction; with real SU(2) trace
            # the matching positive rectangle starts r sites farther back.
            zr=(ids-(k if b==2 else 0))%l
            err=max(err,np.max(abs(loop(trans,a,n,b,k)-base)),np.max(abs(loop(reflected,a,n,b,k)-base[:,:,zr])))
        assert 0<=l//2-r<=l//2 and max(1,l//4)<=l//2
    assert err<7e-15,err
    return float(err)

def active_edges():
    total=0
    for l in (4,6,8,12):
        allx=list(product(range(l),repeat=3))
        def move(p,j,d):return tuple((v+(d if i==j else 0))%l for i,v in enumerate(p))
        w=max(1,(l+2)//4);r=min(l//2,max(2,w));narrow=max(1,(l+4)//8)
        for a in (0,1):
            for is_old in (False,True):
                b=1-a if is_old else 2
                k=narrow if is_old else r;n=r if is_old else w
                p=(0,0,0);hits={move(p,a,i) for i in range(n)}
                if not is_old:hits|={move(x,b,k) for x in list(hits)}
                for e in hits:
                    assert all(move(e,j,d) not in hits for j in range(3) if j!=a for d in (-1,1))
                listed=hits|{move(e,2,-1) for e in hits}
                for aa in (0,1):
                    for q in allx:
                        common=(a==aa and bool(hits & {q,move(q,2,1)}))
                        assert common==(a==aa and q in listed)
                        total+=1
    return total

if __name__=="__main__":print("Conditional block tests",gram_law(),"rectangle geometry error",geometry(),"adjacent two-arm comparisons",active_edges())
