"""Independent finite checks for the rational-shift and prediction arguments."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import ceil, cos, exp, factorial, gcd, lcm, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import seam


def close(a,b,tol=3e-11):
    assert np.linalg.norm(a-b) <= tol*max(1,np.linalg.norm(a),np.linalg.norm(b))


def charges():
    labels=0
    for q in range(2,22):
        for a in product(range(q),repeat=3):
            v=1
            for i,r in enumerate(a):
                d=q//gcd(q,v*r)
                if d>1:
                    u=v*r*d//q
                    inv=pow(u,-1,d)
                    assert (v*r*inv-q//d)%q==0
                v*=d
                assert v==lcm(*(q//gcd(q,t) for t in a[:i+1]))
            assert v==q//gcd(q,*a)
            labels+=1
    print("Three-axis shifts including non-coprime orders",labels)
    for q in range(3,24,2):
        unseen=set(product(range(q),repeat=3))
        sizes=[]
        while unseen:
            a=next(iter(unseen))
            orbit={tuple((s*r)%q for s,r in zip(sig,p))
                   for p in permutations(a)
                   for sig in product((-1,1),repeat=3)}
            assert orbit<=unseen and len(orbit) in (1,6,8,12,24,48)
            unseen-=orbit
            sizes.append(len(orbit))
        assert sum(d for d in sizes if d<6)==1
        assert sum(d for d in sizes if d<8)==1+3*(q-1)
        assert sum(d for d in sizes if d<24)==1+13*(q-1)
        assert sum(d for d in sizes if d==48)==(q-1)*(q-3)*(q-5)
    print("Cubic orbit counts for all odd orders 3 through 23")


def limit_and_affinity(h,labels):
    # Gauss transfer, true endpoint squared kernel. All comparisons use the
    # same normalization. Functions of an antipodal pair need not factor.
    for k in (1,2,3,7):
        a=np.linalg.matrix_power(h,k)
        b=a[:,labels]
        z=np.sum(a*a)
        p,q=a*a/z,b*b/z
        f=np.sum(a*b)/z
        t=np.sum((p-q)**2/(2*(p+q)))
        pe=np.minimum(p,q).sum()/2
        eps=3e-13
        assert f*f<=1-t+eps and 1-t<=f+eps
        assert 2*pe<=1-t+eps and 1-t<=4*pe+eps
        assert 2*pe<=f+eps and f<=2*sqrt(pe*(1-pe))+eps
        assert -2*log(f)<=np.sum(p*np.log(p/q))+eps
        # Read first the smaller orbit index prefix, then the exact pair.
        for ratio in (2,3,5):
            s=np.arange(a.shape[0])//ratio
            sy=np.eye(s[-1]+1)[s]
            pp=sy.T@p@sy
            qq=sy.T@q@sy
            assert np.sqrt(pp*qq).sum()+eps>=f
            # Positive common reconstruction kernel on both hypotheses.
            law=np.add.outer(np.arange(sy.shape[1]),np.arange(1,sy.shape[0]+1))
            l=law/law.sum(axis=1,keepdims=True)
            p1,q1=l.T@pp@l,l.T@qq@l
            hd=lambda x,y: np.linalg.norm(np.sqrt(x)-np.sqrt(y))
            assert hd(p1,q1)<=hd(pp,qq)+eps
            arm=lambda x,y: np.sqrt(2*x*y/(x+y))
            assert np.linalg.norm(arm(p1,q1)-arm(p,q))<=sqrt(2)*sqrt(hd(p,p1)**2+hd(q,q1)**2)+eps
        m,M=np.minimum(a,b),np.maximum(a,b)
        def energy(x):
            return np.sum(x*(x-x@h))
        assert energy(m)+energy(M)<=energy(a)+energy(b)+eps*z
        assert np.sum(m*m)>=z*f*f/2-eps*z
        for n in (1,3,5):
            u=np.linalg.matrix_power(h,n)
            cost=np.sum(m*m)
            val=cost*(np.sum(m*(m@h))/cost)**n
            assert np.sum(a*(b@u))+eps*z>=np.sum(m*(m@u))>=val-eps*z
    print("Antipodal, clipping, replay and harmonic bounds",4)


def harmonics(h,labels):
    # Work in one complex momentum sector of the true magnetic transfer.
    # Lift its leading eigenvector to all harmonic powers before aliasing.
    n=len(labels)
    u=np.eye(n)[labels,:]
    z=np.exp(2j*pi/3)
    project=(np.eye(n)+u/z+u@u/z**2)/3
    lam,vec=np.linalg.eigh(project@h@project)
    f=vec[:,-1]
    close(u@f,z*f)
    close(h@f,lam[-1]*f)
    form=lambda g: float(np.vdot(g,g-h@g).real)
    for k in range(-27,28):
        if not k: continue
        g=np.abs(f)*np.exp(1j*k*np.angle(f))
        close(u@g,z**k*g)
        assert form(g)-form(abs(f))<=k*k*(form(f)-form(abs(f)))+4e-12
    # Exact low eigenvalues on discrete circles approach the n^2 ratios.
    for q in (19,100,500):
        for n in range(1,10):
            assert 1-cos(2*pi*n/q)<=n*n*(1-cos(2*pi/q))+1e-13
    print("Complex Gauss eigenvectors, harmonic powers",54,"circle tests",27)
    for s in (.01,.2,.5,1.,5.,50.):
        tr=sum(exp(-s*j*j) for j in range(-300,301))
        assert tr+1e-12>=sqrt(pi/s)
        close(tr,sqrt(pi/s)*sum(exp(-pi**2*j*j/s) for j in range(-300,301)))


def interpolation():
    n=2048
    assert (10*(n-1))**(n-1) < (32**(n-1))*factorial(n-1)
    assert 32**(n-1)*2**5==2**10240
    assert Q(2048,3)-624>3
    # e>2 and log(7/5)>=1/3 give the remainder estimate.
    for i in range(n):
        u=Q(1,4)+Q(i,16*(n-1))
        t=-log(u)/(2*pi)
        assert 1/8<=t<=1/4
    print("Extrapolation weights and circular remainder",n,"nodes")


def history():
    # Independent sign channel with predictable current bit if the relative
    # signs of the other input coordinates have already been revealed.
    checks=0
    for n in (2,4,6,8):
        a=np.array(list(product((-1.,1.),repeat=n)))
        h=a[:,0:1]*a[:,1:]
        assert np.all(np.unique(h,axis=0,return_counts=True)[1]==2)
        for r in (.2,.4,.6,.9):
            p=np.prod((1+r*a[None,:,:]*a[:,None,:])/2,axis=2)
            close(p.sum(axis=1),np.ones(len(a)))
            close(p@a,r*a)
            j=np.arange(len(a))[::-1]
            post=(p-p[j])/(p+p[j])
            hit=np.sum(p*post**2)/len(p)
            assert hit>=n*r*r/(1+(n-1)*r*r)-1e-13
            assert np.max(np.linalg.eigvalsh(p)[:-1])<=r+1e-12
            # Conditional density ratio and product-marginal SVD for (40).
            F=np.sqrt(1/len(p))*post*np.sqrt(1/len(p))
            b=np.linalg.svd(F,compute_uv=False)
            assert hit<=r*b.sum()+1e-12
            checks+=1
    print("History conditioning, rank cost and exact posterior",checks)


def run():
    h,labels=seam.run()
    charges()
    limit_and_affinity(h,labels)
    harmonics(h,labels)
    interpolation()
    history()
    import reader
    reader.run()
    import balanced
    balanced.run()
    print("physical-shear86 finite checks passed")


if __name__=='__main__':
    run()
