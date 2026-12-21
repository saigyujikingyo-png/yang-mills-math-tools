"""FA1–3 symmetry checks on SU(2), not eigenvalue or bridge sampling."""
import numpy as np

rng=np.random.default_rng(808)
def mul(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def exp(n,x):
    return np.r_[np.cos(x),np.sin(x)*n]
def projector(v,n,keep):
    z=n*np.einsum('axic,c->i',v,n)[:,None]/(2*v.shape[1])
    return np.broadcast_to(z*keep[:,None],v.shape)
err=0.
count=0
for _ in range(96):
    n=rng.normal(size=3)
    n/=np.linalg.norm(n)
    N=rng.integers(4,9,size=3)
    keep=rng.random(3)<.5
    keep[0]=True
    theta=np.where(keep,rng.uniform(.12,2.9,size=3),rng.choice([0.,np.pi,-np.pi],3))
    v=rng.normal(size=(2,np.prod(N),3,3))
    w=projector(v,n,keep)
    z=projector(v-w,n,keep)
    err=max(err,np.max(np.abs(z)),abs(np.sum((v-w)*w)))
    for i in np.nonzero(~keep)[0]:
        a=theta[i]/N[i]
        for j in range(N[i]):
            # Gauge convention in FA.2, with the final index wrapped.
            g=exp(n,-2*a*j)
            gi=exp(n,2*a*((j+1)%N[i]))
            base=mul(mul(g,exp(n,-a)),gi)
            err=max(err,np.linalg.norm(base-exp(n,a)))
            # Exact derivative under the same fixed gauge.
            d=mul(mul(g,mul(np.r_[0.,-n],exp(n,-a))),gi)
            err=max(err,np.linalg.norm(d-mul(np.r_[0.,-n],exp(n,a))))
            count+=1
print("FA: 96 projections,",count,"periodic reflected links, max error",err)
assert err<1e-11
