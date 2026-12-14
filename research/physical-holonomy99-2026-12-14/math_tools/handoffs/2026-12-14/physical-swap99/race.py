"""Rational race identities and regularization checks."""
from fractions import Fraction as F
from itertools import product
import numpy as np


def geometric():
    n=0
    for ai,bi in product(range(9),repeat=2):
        if not 0<=ai<=bi or bi==0:
            continue
        a,b=F(ai,8),F(bi,8)
        r2=a/b
        f=a/(a+b)
        for l in (1,2,5,8):
            for m in (1,2,7):
                fail=(1-(a+b)/2)**m
                q=f*(1-fail)
                direct=sum(F(1,2)*a*(1-(a+b)/2)**i for i in range(m))
                assert direct==q
                mean=sum(q**j for j in range(1,l+1))
                var=sum((2*j-1)*q**j for j in range(1,l+1))-mean*mean
                assert 0<=r2-mean<=r2*(F(1,2**l)+2*fail)
                assert 0<=var<=r2*(1+r2)
                n+=1
    return n


def regularized():
    rng=np.random.default_rng(191953)
    count=0
    for n in (2,4,6,8):
        for eps in (.001,.1,1.,10.):
            for _ in range(8):
                f=rng.random((n+1,5))
                f[1]=f[0]
                h=f/np.linalg.norm(f,axis=1)[:,None]
                g=h[:-1]@h[:-1].T
                v=h[:-1]@h[-1]
                z=np.linalg.pinv(g,hermitian=True)
                w=v@z@v
                r=v@np.linalg.solve(g+eps*np.eye(n),v)
                assert -1e-9<=r<=w+1e-8 and w<=1+1e-8
                gg=np.clip(g+rng.normal(size=(n,n))*.05,0,1)
                gg=(gg+gg.T)/2
                vv=np.clip(v+rng.normal(size=n)*.05,0,1)
                d,u=np.linalg.eigh(gg)
                gp=(u*d.clip(0))@u.T
                assert np.linalg.norm(gp-g)<=np.linalg.norm(gg-g)+1e-10
                y=min(1,vv@np.linalg.solve(gp+eps*np.eye(n),vv))
                err=2*n**.5/eps*np.linalg.norm(v-vv)+n/(eps**2)*np.linalg.norm(g-gg)
                assert abs(y-r)<=err+1e-10
                count+=1
    return count


def run():
    return dict(geometric=geometric(),regularization=regularized())


if __name__=='__main__':
    print(run())

