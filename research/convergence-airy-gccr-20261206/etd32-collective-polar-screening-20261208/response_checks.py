"""Additional diagnostic for collective-link derivative identities and exact majority geometry."""
import numpy as np, json, math
from scipy.special import logsumexp
rng=np.random.default_rng(32002)
def mul(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.concatenate([(a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1))[...,None],a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],axis=-1)
def inv(a):return a*np.array([1,-1,-1,-1])
def unit(shape):
    z=rng.normal(size=(*shape,4));return z/np.linalg.norm(z,axis=-1,keepdims=True)
def prod(xs):
    a=np.array([1.,0,0,0]);
    for x in xs:a=mul(a,x)
    return a
# Each conditional sample has arbitrary base linear field and mixed adjoint terms.
# The discrete Y sum is a finite diagnostic of the exact log-marginal identity, not Gibbs data.
err1=err2=0.;count=0
for _ in range(600):
    n=rng.normal(size=3);n/=np.linalg.norm(n);v=unit(());X=unit((7,5));D=unit((7,5));h=rng.normal(size=(7,4));sgn=rng.choice([-1,1],size=(7,5));beta=rng.uniform(.1,3.);prior=rng.uniform(.1,1.,size=7)
    w=mul(mul(v,D),inv(v))[...,1:];x=X[...,1:]
    a=h@v; b=h@mul(np.r_[0.,n],v); mix=X[...,0]*D[...,0]-np.sum(x*w,axis=-1)
    J=b+np.sum(sgn*(-2*np.sum(x*np.cross(n,w),axis=-1)),axis=1)
    JJ=-a+np.sum(sgn*4*np.sum((x-n*np.sum(x*n,axis=-1)[...,None])*(w-n*np.sum(w*n,axis=-1)[...,None]),axis=-1),axis=1)
    L=np.log(prior)+beta*(a+np.sum(sgn*mix,axis=1));p=np.exp(L-logsumexp(L));d1=-beta*(p@J);d2=-beta*(p@JJ)-beta**2*((p@(J*J))-(p@J)**2)
    def action(t):
        vv=mul(np.r_[np.cos(t),n*np.sin(t)],v);ww=mul(mul(vv,D),inv(vv))[...,1:];return -logsumexp(np.log(prior)+beta*(h@vv+np.sum(sgn*(X[...,0]*D[...,0]-np.sum(x*ww,axis=-1)),axis=1)))
    eps=1e-4;fm=action(-eps);f0=action(0);fp=action(eps);num1=(fp-fm)/(2*eps);num2=(fp+fm-2*f0)/eps**2
    e1=abs(num1-d1)/(1+abs(d1));e2=abs(num2-d2)/(1+abs(d2));err1=max(err1,e1);err2=max(err2,e2);assert e1<3e-6 and e2<3e-5,(e1,e2);count+=1
# Verify polar scatter/path inequality, including center-aligned edge comparisons on transverse trees.
scatter_checks=0;maxratio=0.
for ell in [2,3,4,5,8]:
    for rep in range(100):
        g=ell**2;B=unit((ell,ell));S=g-np.linalg.norm(B.sum(axis=(0,1)));root=B[0,0];bound0=np.sum(1-np.sum(B*root,axis=-1));bound=0.
        for i in range(ell):
            for j in range(ell):
                p=[(x,0) for x in range(i+1)]+[(i,y) for y in range(1,j+1)];Dsum=sum(1-B[u]@B[v] for u,v in zip(p,p[1:]));bound+=(len(p)-1)*Dsum
        assert S<=bound0+1e-12 and bound0<=bound+1e-12
        maxratio=max(maxratio,S/max(bound,1e-100));scatter_checks+=1
print(json.dumps(dict(status='PASS',response_cases=count,max_relative_first_derivative_error=err1,max_relative_second_derivative_error=err2,scatter_cases=scatter_checks,max_scatter_bound_ratio=maxratio),indent=2))
