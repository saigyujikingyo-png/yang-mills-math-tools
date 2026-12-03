"""Electric-action-preserving column orbits in the original SU(2) Wilson law.
No time gauge is fixed outside the open interval. Full-period wrap is retained.
"""
import numpy as np
from scipy.special import i0e,i1e,ive,expit


def mul(a,b):
    x,y=a[...,0:1],b[...,0:1]
    u,v=a[...,1:],b[...,1:]
    return np.concatenate((x*y-np.sum(u*v,axis=-1,keepdims=True),x*v+y*u+np.cross(u,v)),axis=-1)


def adj(a):
    return a*np.asarray([1.,-1.,-1.,-1.])


def dot(x,y):
    return np.sum(x*y,axis=-1)


def take(x,mu=0,j=1):
    return np.roll(x,-j,axis=(0,3,2,1)[mu])


def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)


def staples(q,mu,nu):
    a,b=q[...,mu,:],q[...,nu,:]
    c=take(b,nu,-1)
    return (mul(mul(b,take(a,nu)),adj(take(b,mu)))+
            mul(mul(adj(c),take(a,nu,-1)),take(c,mu)))


def setup(q):
    """All x-even columns. Every xz plaquette occurs exactly once in g."""
    nt,L=q.shape[:2]
    if nt<3 or L<4 or L%2 or q.shape!=(nt,L,L,L,4,4):
        raise ValueError('need an even cubic box, shape (time,z,y,x,mu,component)')
    if not np.isfinite(q).all() or np.max(np.abs(dot(q,q)-1))>1.e-10:
        raise ValueError('need unit links')
    z,y,x=np.indices((L,L,L))
    mask=(y+z)%2==0
    g=staples(q,1,3)[:,mask]
    h=g+staples(q,1,2)[:,mask]
    a=q[...,0,:][:,mask]
    b=take(q[...,0,:],1)[:,mask]
    return q[...,1,:][:,mask],h,g,a,b


def transport(arg,m):
    """Align the time frames by the actual products of temporal links at both ends."""
    x,h,g,a,b=arg
    if m<1 or 2*m>=len(x):
        raise ValueError('need distinct ends and the original outside arc')
    path=np.empty((2*m+1,*x.shape))
    mag=np.empty_like(path)
    path[m],mag[m]=x,h
    for s in (-1,1):
        L=R=np.broadcast_to(np.asarray([1.,0.,0.,0.]),a.shape)
        for t in range(1,m+1):
            j=t*s
            l,r=(take(a,0,j-1),take(b,0,j-1)) if s==1 else (adj(take(a,0,j)),adj(take(b,0,j)))
            L,R=mul(L,l),mul(R,r)
            path[m+j]=mul(mul(L,take(x,0,j)),adj(R))
            mag[m+j]=mul(mul(L,take(h,0,j)),adj(R))
    return path,mag,g


def axes(path):
    """The reflection fixes the endpoint bisector. Do not approximate a near-antipode."""
    a,b=path[0],path[-1]
    plus,minus=a+b,a-b
    u,v=np.linalg.norm(plus,axis=-1,keepdims=True),np.linalg.norm(minus,axis=-1,keepdims=True)
    n=plus/np.where(u>0,u,1.)
    t=minus/np.where(v>0,v,1.)
    return n,t,((u>0)&(v>0))


def reflect(path,n):
    y=path[::-1]
    return 2*dot(y,n)[...,None]*n-y


def parts(x,n,t,ok):
    y=n*dot(n,x)[...,None]+t*dot(t,x)[...,None]
    y=np.where(ok,y,x)
    v=x-y
    w=mul(mul(t,adj(n)),v)
    return y,v,w


def arm_moments(path,mag,g,axes_,beta):
    """One reversal sector with exact SO(2) integration, no angular sampling."""
    m=len(path)//2
    par,v,w=parts(path[1:-1],*axes_)
    h=beta*mag[1:-1]
    d,a,b=(dot(h,y).sum(axis=0) for y in (par,v,w))
    r=np.hypot(a,b)
    # Rotate the phase so cos is aligned to the magnetic force.
    ea=a/np.where(r>0,r,1.)
    eb=b/np.where(r>0,r,1.)
    ea=np.where(r==0,1.,ea)
    x,y,z=(dot(g,t[m-1]) for t in (par,v,w))
    c,s=ea*y+eb*z,ea*z-eb*y
    avg=i1e(r)/i0e(r)
    second=ive(2,r)/i0e(r)
    var=c*c*((1+second)/2-avg*avg)+s*s*(1-second)/2
    return d+r+np.log(i0e(r)),x+avg*c,var,r


def mix(p,a,b,v,w):
    return (1-p)*v+p*w+p*(1-p)*(a-b)**2


def evaluate(path,mag,g,beta):
    """Single-edge statistics conditional on each orbit. No ratio to propagated norms."""
    n,t,ok=axes(path)
    m=len(path)//2
    other=reflect(path,n)
    assert np.max(abs(other[[0,-1]]-path[[0,-1]]))<1e-10
    assert np.max(abs(reflect(other,n)-path))<1e-10
    assert np.max(abs(dot(path[1:],path[:-1])[::-1]-dot(other[1:],other[:-1])))<1e-10
    u,v=dot(g,path[m]),dot(g,other[m])
    diff=beta*dot(mag[1:-1],(other-path)[1:-1]).sum(axis=0)
    p=expit(diff)
    reverse=p*(1-p)*(u-v)**2
    d0,y0,v0,r0=arm_moments(path,mag,g,(n,t,ok),beta)
    d1,y1,v1,r1=arm_moments(other,mag,g,(n,t,ok),beta)
    prob=expit(d1-d0)
    full=mix(prob,y0,y1,v0,v1)
    return dict(reversal=reverse,rotation=v0,combined=full,
                sector_variance=prob*(1-prob)*(y0-y1)**2,
                sector_mix=2*prob*(1-prob),axis_concentration=r0)


def heatbath(path,mag,g,beta):
    """Single central x-even conditional variance. A separate, non-nested comparison."""
    m=len(path)//2
    h=beta*(mag[m]+path[m-1]+path[m+1])
    r=np.linalg.norm(h,axis=-1)
    s=np.divide(ive(2,r),r*ive(1,r),out=np.full_like(r,.25),where=r>0)
    a=dot(h,g)/np.where(r>0,r,1.)
    return s*dot(g,g)+(1-4*s-r*r*s*s)*a*a


def summarize(q):
    beta=2.299188
    data=setup(q)
    out={}
    for m in (1,2,4,8):
        # Chunk the time origins. No independence is assumed between them.
        path,mag,g=transport(data,m)
        stats=[]
        for i in range(0,len(q),24):
            p,b,r=path[:,i:i+24],mag[:,i:i+24],g[i:i+24]
            w=evaluate(p,b,r,beta)
            w['central_heatbath']=heatbath(p,b,r,beta)
            assert all(np.isfinite(x).all() and x.min()>-2e-11 for x in w.values())
            stats.append({k:float(v.mean()) for k,v in w.items()})
        # Half the x links are active; the shear is a sum divided by sqrt(volume).
        out[str(m)]={k:round(float(np.mean([w[k] for w in stats]))*(1 if k in
             ('sector_mix','axis_concentration') else .5),13) for k in stats[0]}
        del path,mag,g
    return out


def read_all(folder):
    return {f'{L}_{tag}':summarize(np.load(folder/f'pilot-{L}-{tag}.npy',allow_pickle=False))
            for L in (4,6) for tag in (0,1)}
