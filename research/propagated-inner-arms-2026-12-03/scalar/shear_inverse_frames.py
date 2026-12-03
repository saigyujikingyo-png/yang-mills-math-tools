"""Unchanged 12^3 x 6 fields. A left/right diagnostic, without a vacuum identification."""
import json,hashlib
from pathlib import Path
import numpy as np
from scipy.special import erf
from .radial_shell_pilot import multiply as mul,SHAPE,AXIS
root=Path(__file__).resolve().parent
beta=2.299188
star=np.array([1,-1,-1,-1])
def ahead(u,i):
    return np.roll(u,-1,axis=AXIS[i])
def staple(u,i,k):
    e,w=u[...,i,:],u[...,k,:]
    a=mul(mul(e,ahead(w,i)),ahead(e,k)*star)
    b=mul(mul(e*star,w),ahead(e,k))
    return a,np.roll(b,1,axis=AXIS[i])
def dot(x,y):
    return np.sum(x*y,axis=-1)
def avg(x):
    return x.mean(axis=(1,2,3))
def measure(u):
    vol=np.prod(SHAPE[1:4])
    z=u[...,3,:]
    x1,x2=staple(u,1,3)
    y1,y2=staple(u,2,3)
    m=avg(dot(x1-y1,z))*np.sqrt(vol)
    g=x1+x2-y1-y2
    assert np.max(abs(avg(dot(g,z))*np.sqrt(vol)/2-m))<3e-13
    gx=sum(staple(u,3,1))
    gy=-sum(staple(u,3,2))
    assert np.max(abs(avg(dot(gx,u[...,1,:])+dot(gy,u[...,2,:]))*np.sqrt(vol)/2-m))<3e-13
    total=avg(dot(gx,gx)+dot(gy,gy)+dot(g,g))
    trial_noise=total/beta+48/beta**2+128/beta**3+128/beta**4
    lam=(beta-1.5)/(beta+2)
    ax=gx-2*lam*u[...,1,:]
    ay=gy+2*lam*u[...,2,:]
    corrected=avg(dot(ax,ax)+dot(ay,ay)+dot(g,g))/beta+(48+16*lam**2)/beta**2+128/beta**3+128/beta**4
    cross=avg(dot(x1+y1,z))
    assert np.max(abs((corrected-trial_noise)*beta**2-(-8*lam*beta*cross+8*lam**2*(beta+2))))<2e-12
    plus,minus=staple(u,0,3)
    dM=np.roll(m,-1)-np.roll(m,1)
    H=dM*dM/2
    # The one z-gradient is a unit vector on the whole central spatial slice.
    t=g-dot(g,z)[...,None]*z
    nrm=np.sqrt(avg(dot(t,t))*vol)
    assert np.min(nrm)>0
    p,q=[np.sqrt(beta)*avg(dot(t,arm))*vol/nrm for arm in (plus,minus)]
    a,b=erf(p/np.sqrt(2)),erf(q/np.sqrt(2))
    def phi(x):
        return np.exp(-x*x/2)/np.sqrt(2*np.pi)
    out=np.stack([H,trial_noise,total,dM*(p-q)/2,dM*(a-b)/2,
                  1+(p-q)**2/2,1-a*b,(p-q)*(a-b)/2+phi(p)+phi(q),
                  (p-q)**2/2,(a-b)**2/2,(p-q)*(a-b)/2,corrected],axis=1)
    return out
def main():
    sha=hashlib.sha256()
    results=[]
    rng=np.random.default_rng(80553)
    for chain in range(8):
        rows=[]
        for j in [16,48]:
            raw=(root/'mixed_paired_cover_probe_data'/f'chain{chain}_draw{j}.f32').read_bytes()
            sha.update(raw)
            u=np.frombuffer(raw,dtype='<f4').reshape(SHAPE).astype(float)
            n=np.linalg.norm(u,axis=-1,keepdims=True)
            assert np.max(abs(n-1))<2e-6
            u/=n
            base=measure(u)
            # Independent site-wise SU(2) gauge transformation, including both transport arms.
            q=rng.normal(size=u.shape[:-2]+(4,))
            q/=np.linalg.norm(q,axis=-1,keepdims=True)
            w=np.stack([mul(mul(q,u[...,i,:]),ahead(q,i)*star) for i in range(4)],axis=-2)
            assert np.max(abs(measure(w)-base))<5e-12
            rows.append(base.mean(axis=0))
        results.append(np.mean(rows,axis=0))
    assert sha.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    results=np.array(results)
    def rnd(x):
        return np.round(x,10).tolist()
    mean=results.mean(axis=0)
    j=mean[3:5]
    checks={}
    for name,k in [('gaussian',5),('noise_removed_circle_only',8)]:
        a,b,h=mean[k:k+3]
        cost=np.array([[a,h],[h,b]])
        sol=np.linalg.solve(cost,j)
        assert np.linalg.det(cost)>0 and 0<=sol@j<=mean[0]+1e-12
        checks[name]=dict(linear=rnd(j[0]**2/a),threshold=rnd(j[1]**2/b),
                          combination=rnd(sol@j),fitted=rnd(sol))
    print(json.dumps(dict(sha256=sha.hexdigest(),columns='H2 N first Jlin Jsign Clin Csign Ccross rawlin rawsign rawcross N_radial'.split(),
                          mean=rnd(mean),chain_se=rnd(results.std(axis=0,ddof=1)/np.sqrt(8)),
                          chains=rnd(results),descriptive_only=checks),indent=2))
if __name__=='__main__':
    main()
