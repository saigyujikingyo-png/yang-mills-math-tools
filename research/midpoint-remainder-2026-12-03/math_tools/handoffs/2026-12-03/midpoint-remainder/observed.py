"""Observed-bin bridge. A pure-electric control on SU(2), independent equilibrium frames.
Backends which supply other posterior updates must implement the same stationary law.
"""
import numpy as np
from scipy.special import ndtr,ndtri,ive
import json

def cell(g,R,j):
    # The two overflow bins are distinct and never dropped.
    return np.clip(np.floor(g*j).astype(np.int64),-R*j-1,R*j)
def redraw(mu,tags,R,j,rng):
    a=np.where(tags==-R*j-1,-np.inf,tags/j)-mu
    b=np.where(tags==R*j,np.inf,(tags+1)/j)-mu
    # Work on the nearer tail to avoid 1 minus a probability close to one.
    right=a>0
    x=ndtr(np.where(right,-b,a))
    y=ndtr(np.where(right,-a,b))
    if not np.all(x<y):raise ArithmeticError('use a log-tail sampler at this scale')
    r=rng.random(x.shape)
    t=(1-r)*x+r*y
    if np.any((t<=0)|(t>=1)):raise ArithmeticError('interval endpoint lost to rounding')
    new=mu+np.where(right,-1.,1.)*ndtri(t)
    if not np.array_equal(cell(new,R,j),tags):raise ArithmeticError('rounded out of cell')
    return new

def signed_rows(left,right,phi,observed=None):
    """Unaggregated cross Gram G and predictor lower row L. Last axis enumerates words.
    Optional observed is a sample of the actual source, separate from the frozen predictor.
    Real words. Complex data may be split into real and imaginary parts.
    """
    if not (left.shape==right.shape==phi.shape and left.ndim==2):raise ValueError('frames by words')
    a,b=left-phi,right-phi
    def sym(x,y):
        return (x[:,:,None]*y[:,None,:]+y[:,:,None]*x[:,None,:])/2
    gram=sym(a,b)
    low=2*sym((left+right)/2 if observed is None else observed,phi)-sym(phi,phi)
    return gram,low

def uniform(rng,n):
    v=rng.normal(size=(n,4))
    return v/np.linalg.norm(v,axis=1,keepdims=True)
def thermal(rng,h):
    # Rejection from Haar. Works for the low fields in this control, not a production sampler.
    norm=np.linalg.norm(h,axis=1)
    out=np.empty_like(h)
    ix=np.arange(len(h))
    while len(ix):
        u=uniform(rng,len(ix))
        keep=np.log1p(-rng.random(len(ix)))<np.sum(u*h[ix],axis=1)-norm[ix]
        out[ix[keep]]=u[keep]
        ix=ix[~keep]
    return out
def mean(h):
    norm=np.linalg.norm(h,axis=1)
    a=np.full(len(h),.25)
    np.divide(ive(2,norm),ive(1,norm)*norm,out=a,where=norm>0)
    return h*a[:,None]
def row(b,n,rng,R=11,j=171):
    x=uniform(rng,n)
    y=thermal(rng,b*x)
    minus=thermal(rng,b*x)
    far=thermal(rng,b*minus)
    u=np.sqrt(b)*(x+y)
    g=u+rng.normal(size=x.shape)
    labels=cell(g,R,j)
    phi=np.sign(g)*.17
    ratio=ive(2,b)/ive(1,b)
    def arm():
        z=redraw(u,labels,R,j,rng)
        # Exact posterior means for k=0 and k=1 after integrating the infinite left arm.
        exact=mean(np.sqrt(b)*z)
        last=mean(np.sqrt(b)*z+b*minus)
        # Finite sweep at k=1. X0 is updated first, then average X_{-1}, hold X_{-2}.
        v=thermal(rng,np.sqrt(b)*z+b*minus)
        step=mean(b*(far+v))
        return exact,ratio*exact,last,step
    l=arm()
    r=arm()
    cols=[]
    for i in range(4):
        gram,lo=signed_rows(l[i],r[i],phi)
        total=np.sum(l[i]*r[i],axis=1)
        assert np.max(abs(np.trace(gram+lo,axis1=1,axis2=2)-total))<1e-13
        cols.append(total)
    cols.append(np.sum(x*y,axis=1))
    cols.append(np.sum(mean(g*np.sqrt(b))**2,axis=1))
    return np.array(cols).mean(1)
def run():
    rng=np.random.default_rng(87324563)
    # Always test both semilines and some narrow intervals near the clipping threshold.
    mu=np.array([[3.0,-3.,1.,-1.],[-2.,2.,0.,0.]])
    g=np.array([[12.,-12.,10.999,-10.999],[0.,-.01,7.,-9.]])
    t=cell(g,11,171)
    for _ in range(16):
        res=redraw(mu,t,11,171,rng)
        assert np.all(np.isfinite(res)) and np.array_equal(cell(res,11,171),t)
    # Reflection and same-frame signed cross costs.
    a=rng.normal(size=(8,3))
    b=rng.normal(size=(8,3))
    h=rng.normal(size=(8,3))
    G,L=signed_rows(a,b,h)
    w=np.array([1.,-1.,.5])
    assert np.max(abs(w@(G+L)@w-(a@w)*(b@w)))<1e-13
    assert np.max(abs(w@G@w-((a-h)@w)*((b-h)@w)))<1e-13
    out=[]
    for beta,j in [(2.299188,171),(2.510363,328)]:
        z=np.array([row(beta,768,rng,j=j) for _ in range(32)])
        v=z.mean(0)
        se=z.std(0,ddof=1)/np.sqrt(len(z))
        exact=ive(2,beta)/ive(1,beta)
        assert max(abs((v[[0,4,5]]-exact)/se[[0,4,5]]))<5
        assert np.all(z[:,2]>z[:,0]) and np.all(z[:,3]>z[:,1])
        out.append(dict(beta=beta,batches=len(z),batch_size=768,
             link_mean=np.round(v,9).tolist(),link_SE=np.round(se,9).tolist(),
             fourth_point=np.round(v[:4]**4,9).tolist(),exact_targets=np.round([exact**4,exact**12],9).tolist()))
    print(json.dumps(dict(order=['ideal_k0','ideal_k1','one_site_k0','sweep_k1','raw_neighbor','posterior_norm'],
         tail_cells=128,electric=out),indent=2))
if __name__=='__main__':run()
