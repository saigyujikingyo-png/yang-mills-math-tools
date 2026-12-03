"""Wilson sign-orbit comparison. All large ratios are evaluated in logs."""
from itertools import product,combinations
from pathlib import Path
from functools import lru_cache
import json, math
import numpy as np
HERE=Path(__file__).resolve().parent
BETA=2.299188

def mul(a,b):
    w,x,y,z=np.moveaxis(a,-1,0)
    q,r,s,t=np.moveaxis(b,-1,0)
    return np.stack((w*q-x*r-y*s-z*t,w*r+x*q+y*t-z*s,w*s-x*t+y*q+z*r,w*t+x*s-y*r+z*q),-1)

def inv(a):return a*np.array([1.,-1.,-1.,-1.])
def advance(y,d):return np.roll(y,-1,axis=(0,3,2,1)[d])

def tree(x,spatial):
    # Array order time,z,y,x,direction,quaternion. Single forest picked BEFORE seeing the field.
    n,L=x.shape[:2]
    c=n//2
    g=np.zeros(x.shape[:4]+(4,))
    g[...,0]=1.
    if spatial:
        for a in range(1,L):g[c,a,0,0]=mul(g[c,a-1,0,0],x[c,a-1,0,0,3])
        for b in range(1,L):g[c,:,b,0]=mul(g[c,:,b-1,0],x[c,:,b-1,0,2])
        for k in range(1,L):g[c,:,:,k]=mul(g[c,:,:,k-1],x[c,:,:,k-1,1])
    for t in range(c,n-1):g[t+1]=mul(g[t],x[t,...,0,:])
    for t in range(c,0,-1):g[t-1]=mul(g[t],inv(x[t-1,...,0,:]))
    y=x.copy()
    for d in range(4):y[...,d,:]=mul(mul(g,x[...,d,:]),inv(advance(g,d)))
    assert np.max(abs(y[:-1,...,0,:]-[1.,0,0,0]))<1e-12
    y[:-1,...,0,:]=[1.,0,0,0]
    if spatial:
        for d in range(1,4):
            sel=np.zeros(y[c,...,d,0].shape,dtype=bool)
            if d==1:sel[:,:,:-1]=True
            if d==2:sel[:,:-1,0]=True
            if d==3:sel[:-1,0,0]=True
            assert np.max(abs(y[c,...,d,:][sel]-[1.,0,0,0]))<1e-12
            y[c,...,d,:][sel]=[1.,0,0,0]
    return y

def geometry(L,r):
    # k is the label left attached to the exterior, including both end slices.
    if L==4:
        R=2
        shifts=[tuple(1-i for i in u) for u in product(range(2),repeat=3) if sum(u)%2==0]
    else:
        R=L//2
        assert R>=3 and 2*R==L
        shifts=[(i,)*3 for i in range(3)]
    k=len(shifts)
    labels=np.full((2*r+1,L,L,L,4),k,dtype=int)
    for s,shift in enumerate(shifts):
        z,y,x=np.indices((L,L,L))
        inside=(x%R!=shift[0])&(y%R!=shift[1])&(z%R!=shift[2])
        for d in range(4):
            ok=inside if not d else inside|np.roll(inside,-1,axis=3-d)
            part=labels[slice(0,-1) if not d else slice(1,-1),...,d]
            part[:,ok]=np.minimum(part[:,ok],s)
    assert labels[1:-1,...,1:].max()<k
    return k,labels

def faces(y):
    for i,j in combinations(range(4),2):
        left=mul(y[...,i,:],advance(y[...,j,:],i))
        right=mul(y[...,j,:],advance(y[...,i,:],j))
        yield (left*right).sum(-1)[slice(0,-1) if i==0 else slice(1,-1)]

def design(k,g,mode):
    m=g.copy()
    if mode!="raw":m[...,0]=-1
    if mode=="forest":
        m[len(g)//2,:,:,:-1,1]=-1
        m[len(g)//2,:,:-1,0,2]=-1
        m[len(g)//2,:-1,0,0,3]=-1
    counts=[]
    for i,j in combinations(range(4),2):
        u=np.stack((m[...,i],m[...,j],advance(m[...,j],i),advance(m[...,i],j)),axis=-1)
        u=u[slice(0,-1) if i==0 else slice(1,-1)]
        arity=sum((u==t).any(-1).astype(int) for t in range(k+1))
        assert arity.max()<=3
        counts.append(int(np.sum(arity>=2)))
    return counts

def logs(x,y,k,g):
    w=[]
    for u in range(1<<k):
        take=((u>>g)&1).astype(bool)[...,None]
        a=np.where(take,y,x)
        b=np.where(take,x,y)
        w.append(BETA*math.fsum(float(f.sum()) for v in (a,b) for f in faces(v)))
    z=np.array(w)
    # In these geometries every paired face has support <=3 (including exterior).
    signs=1-2*((np.arange(1<<k)[:,None]>>np.arange(k))&1)
    chis=np.column_stack([np.ones(1<<k),signs]+[signs[:,i]*signs[:,j] for i,j in combinations(range(k),2)])
    assert np.max(abs(z-chis@(chis.T@z)/(1<<k)))<1e-8
    return z-z[0]

def logsum(v):return float(np.logaddexp.reduce(list(v)))
def harm(a,b):return min(a,b)-math.log1p(math.exp(-abs(a-b)))
def log_bracket(w):
    """Lift the odd subspace to N vertices. Positive resistance and cut comparisons."""
    n=len(w); k=n.bit_length()-1
    assert n==1<<k
    rev=n-1
    d=np.logaddexp(w,w[::-1])
    ed={}
    R=np.full((n,n),np.inf)
    np.fill_diagonal(R,-np.inf)
    for u in range(n):
        for s in range(k):
            v=u^(1<<s)
            if v<u:continue
            a=harm(w[u],w[v]);b=harm(w[rev-u],w[rev-v])
            ed[u,v]=float(np.logaddexp(a,b))
            R[u,v]=R[v,u]=-ed[u,v]
    # Log of the resistance of a shortest series path, via Floyd-Warshall.
    for u in range(n):R=np.minimum(R,np.logaddexp(R[:,u,None],R[None,u,:]))
    lo=math.log(4)-logsum(d+R[np.arange(n),rev-np.arange(n)])
    hi=0.
    # Every nested edge threshold yielding two disjoint antipodal components supplies a trial.
    A=[{i} for i in range(n)]
    def test(S):
        if S.intersection({rev-i for i in S}):return
        nonlocal hi
        t=np.zeros(n,dtype=int)
        for u in S:t[u]=1;t[rev-u]=-1
        q=logsum(c+2*math.log(abs(int(t[i]-t[j]))) for (i,j),c in ed.items() if t[i]!=t[j])
        hi=min(hi,q-logsum(d[t!=0]))
    for u in range(n):test({u})
    for i,j in sorted(ed,key=ed.get,reverse=True):
        if A[i] is A[j]:continue
        S=A[i]|A[j]
        for v in S:A[v]=S
        test(S)
    for j in range(k):
        hi=min(hi,math.log(4)+logsum(c for (u,v),c in ed.items() if u^v==1<<j)-logsum(d))
    assert lo<=hi+1e-8 and hi-lo <= math.log((n*n*k/4)*(n-1))+1e-7
    return lo/math.log(10),hi/math.log(10)

def summarize():
    table={}
    with np.load(HERE/"strips.npz",allow_pickle=False) as raw:
        for L in (4,6):
            data=raw[f"links{L}"]
            assert data.shape==(16,9,L,L,L,4,4)
            assert np.max(abs((data**2).sum(-1)-1))<1e-12
            for r in (1,4):
                k,g=geometry(L,r)
                ref=None
                for mode in ("raw","time","forest"):
                    a=data[:,4-r:5+r]
                    if mode!="raw":a=np.array([tree(t,mode=="forest") for t in a])
                    ff=np.array([np.concatenate([v.ravel() for v in faces(t)]) for t in a])
                    if ref is None:ref=ff
                    else:assert np.max(abs(ff-ref))<1e-12
                    w=np.array([logs(x,y,k,g) for x,y in zip(a[::2],a[1::2])])
                    b=np.array([log_bracket(v) for v in w])
                    table[f"{L}-{r}-{mode}"]={"k":k,"mixed":design(k,g,mode),
                        "log10_lower_upper":b.round(6).tolist(),
                        "min_median_max_cap":np.quantile(b[:,1],[0,.5,1.]).round(6).tolist(),
                        "max_width":round(float((b[:,1]-b[:,0]).max()),6),
                        "relative_log_weights":w.round(6).tolist()}
    return table

if __name__=="__main__":print(json.dumps(summarize(),indent=2,sort_keys=True))
