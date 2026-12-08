"""Continuous SU2 near-coherent quadratic-cancellation diagnostic."""
import json
import numpy as np
rng=np.random.default_rng(321)
def mul(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.concatenate([(a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1))[...,None],a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],axis=-1)
def inv(a):return a*np.array([1,-1,-1,-1])
def unit(shape):
    z=rng.normal(size=(*shape,4));return z/np.linalg.norm(z,axis=-1,keepdims=True)
def pp(z):
    p=z[...,0,:]
    for j in range(1,z.shape[-2]):p=mul(p,z[...,j,:])
    return p
rows=[]
for eps in [0.1,0.01,0.001,0.0001]:
    maxratio=0.;sumerr=0.;sumscatter=0.
    for j in range(600):
        M=16;U=unit((4,));v=eps*rng.normal(size=(M,4,3));a=np.linalg.norm(v,axis=-1);R=np.concatenate([np.cos(a)[...,None],np.sinc(a[...,None]/np.pi)*v],axis=-1);mean=R.sum(axis=0);norm=np.linalg.norm(mean,axis=-1);C=mean/norm[...,None];R=mul(R,inv(C));B=mul(R,U);B[:,2:]=inv(B[:,2:]);U[2:]=inv(U[2:]);err=abs(pp(B)[:,0].sum()-M*pp(U)[0]);scatter=sum(M-norm);bound=4*scatter;assert err<=bound+1e-11;maxratio=max(maxratio,err/max(bound,1e-100));sumerr+=err;sumscatter+=scatter
    rows.append(dict(epsilon=eps,mean_abs_error=sumerr/600,mean_scatter=sumscatter/600,max_ratio_to_bound=maxratio))
print(json.dumps({'status':'PASS','cases':2400,'rows':rows},indent=2))
