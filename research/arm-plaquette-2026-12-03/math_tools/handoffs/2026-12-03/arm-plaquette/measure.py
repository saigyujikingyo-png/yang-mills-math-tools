"""All contrasts are descriptive chain statistics on the two existing 288-period archives."""
from fractions import Fraction as Q
from math import comb,isqrt,sqrt
from linear import HERE,CUT,J,filters,json,np,sha256
Z=HERE.parent/'z2-color-paths'
def summary(x):
    m=float(x.mean()); e=float(x.std(ddof=1)/sqrt(len(x)))
    return dict(mean=m,se=e,t=m/e,hot=float(x[1::2].mean()),cold=float(x[::2].mean()))
def exactpoly(a):
    # Each individual frame is an IEEE number. Sum before taking any decimal rounding.
    m=np.empty((len(a),7,3,3),dtype=object)
    for idx in np.ndindex(*m.shape):
        n,k,l,j=idx
        m[idx]=sum(map(Q.from_float,a[n,:,k,l,j+1]))
    return m
def bern2(a,u):
    return a@np.array([[Q(1),Q(1),Q(1)],[0,u/2,u],[0,0,u*u]],dtype=object)
def bern4var(x):
    x=x-x.sum(0)/Q(len(x))
    g=x.T@x
    return [sum(comb(2,i)*comb(2,j)*g[i,j] for i in range(3) for j in range(3) if i+j==m)/comb(4,m)
            for m in range(5)]
def interval(q):
    t=10**9
    z=isqrt(q.numerator*t*t//q.denominator)
    assert Q(z,t)**2<=q<Q(z+1,t)**2
    return [z/t,(z+1)/t]
def cn(X,sign,idx):
    X=sign*X;n=len(X)
    m=X.sum(axis=0)
    if not idx:
        assert max(m)<=0
        return dict(support=[],positive_part=[0,0])
    # Support proposed by NNLS. Verify the supporting inequality over all 42 directions.
    C=(n*(X.T@X[:,idx])-np.outer(m,m[idx]))/Q(n-1)
    H=np.column_stack((C[idx],m[idx]))
    for i in range(len(idx)):
        assert H[i,i]>0
        H[i]=H[i]/H[i,i]
        for j in range(len(idx)):
            if i!=j:H[j]=H[j]-H[j,i]*H[i]
    y=H[:,-1]
    assert min(y)>0 and min(C@y-m)>=0 and max(abs((C@y-m)[idx]))==0
    return dict(support=idx,weights_over_first=[str(x/y[0]) for x in y],positive_part=interval(y@m[idx]))
sets={
    4:[([], [21]),([15,17],[23]),([8],[23]),([8,17,38],[])],
    6:[([], [6,33]),([0],[38]),([3,6,21],[]),([3,23],[])]
}
def cone(a,u,idx):
    X=[]
    for l,r,b in [(1,Q(15,4),4),(2,Q(7,9),1)]:
        h=r*a[:,:,0]-b*a[:,:,l]
        z=h[:,[0,1,2,3,4,6]].copy()
        z[:,1:]=np.diff(z,axis=1)
        X.append(bern2(np.concatenate((z,h[:,5:6]),axis=1),u).reshape(len(h),21))
    X=np.concatenate(X,axis=1)
    return dict(n=len(h),positive=int(sum(X.sum(axis=0)>0)),up=cn(X,1,idx[0]),down=cn(X,-1,idx[1]))
def exact(rows,u,L):
    a=exactpoly(rows[:,:,0]);d=exactpoly(rows[:,:,2]);s=exactpoly(rows[12:,:,3])
    cones=[cone(arr,u,z) for arr,z in zip([a,d,d[12:],s],sets[L])]
    ratios=[]
    for l,r,b in [(1,Q(15,4),4),(2,Q(7,9),1)]:
        def h(t):return bern2(r*t[:,3,0]-b*t[:,3,l],u)
        before=bern4var(h(a));after=bern4var(h(d))
        assert min(before)>0 and min(after)>0
        q=[x/y for x,y in zip(before,after)]
        assert min(q)>Q(146,10)**2
        ratios.append([interval(min(q))[0],interval(max(q))[1]])
    return dict(se_ratio_raw_over_four_all_u=ratios,full_raw=cones[0],full_four=cones[1],
                last20_four=cones[2],last20_shifted=cones[3])
def summaryrow(rows,q,k):
    A=rows.mean(1)
    if k==3:A=A[12:]
    out=[]
    for b,r,t in [(1,3.75,4),(2,7/9,1)]:
        X=r*A[:,k,:,0]-t*A[:,k,:,b]
        result=[]
        for coeff in ([1,0,0,0],[0,1,0,0],[0,1,q,q*q]):
            z=X@np.array(coeff)
            result.append(dict(integrated12=summary(z[:,3]),raw12=summary(z[:,5]),raw_minus_integrated12=summary(z[:,5]-z[:,3]),full=summary(z[:,6])))
        out.append(dict(Pv=result[0],Pz2_zero=result[1],Pz2_end=result[2]))
    return out
def diagnostics(rows,q):
    z=rows[12:].mean(1)
    pairs=[]
    for l,r,t in [(1,3.75,4),(2,7/9,1)]:
        y=r*z[:,:,:,0]-t*z[:,:,:,l]
        y=y[...,1:]@np.array([1.,q,q*q])
        pairs.append(dict(D12=[summary(col) for col in y[:,:,3].T],
                          null=[summary(col) for col in (y[:,:,5]-y[:,:,3]).T]))
    return pairs
def main():
    assert sha256((HERE/'data.npz').read_bytes()).hexdigest()=='948f08312cd6b0efc9b5a8e07a4020083256cf15cbb8e4652ec3d84ec5256683'
    d=np.load(HERE/'data.npz',allow_pickle=False)
    old=np.load(CUT/'star.npz',allow_pickle=False)['frames']
    out=[]
    for side,L in enumerate([4,6]):
        x=d['rows'][side]
        assert x.shape==(32,96,4,7,3,4) and np.isfinite(x).all()
        assert np.array_equal(filters(d['grams'][side]),d['filters'][side])
        diff=abs(old[side,...,1:].reshape(32,96,7,3,5)[...,1:]-x[:,:,0])
        assert diff.max()<4e-15
        u=Q(str(json.loads((Z/'reference.json').read_text())['boxes'][str(L)]['u'][1]))
        norm=d['norms'][side,12:].mean((0,1))
        out.append(dict(side=L,u=str(u),error=float(diff.max()),norm_last20=norm[:,:3].tolist(),
                exact=exact(x,u,L),last20_zero=diagnostics(x,0.),last20_end=diagnostics(x,float(u)),
                rows={name:summaryrow(x,float(u),k) for k,name in enumerate(['raw32','one32','four32','shifted20'])}))
    return dict(scope='retrospective unchanged chains, no population or vacuum assertion',boxes=out)
if __name__=='__main__':print(json.dumps(main(),indent=2))
