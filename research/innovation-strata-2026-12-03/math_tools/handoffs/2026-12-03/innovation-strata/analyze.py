"""Whole-chain diagnostics on the two finite Wilson archives. No extra chain claims."""
from fractions import Fraction as Q
from pathlib import Path
from math import sqrt
from hashlib import sha256
import json, numpy as np
from scipy.stats import f as fisher, t as student
HERE=Path(__file__).resolve().parent
def summary(x):
    n=len(x);mean=float(x.mean());se=float(x.std(ddof=1)/sqrt(n));d=float(student.isf(.025,n-1)*se)
    return dict(mean=mean,se=se,lo=mean-d,hi=mean+d,cold=float(x[::2].mean()),hot=float(x[1::2].mean()))
def untri(x,d):
    a=np.zeros(x.shape[:-1]+(d,d));i,j=np.triu_indices(d)
    a[...,i,j]=x;a[...,j,i]=x
    return a
def pd(a):
    a=[r.copy() for r in a]
    for k in range(len(a)):
        if a[k][k]<=0:return False
        for i in range(k+1,len(a)):
            factor=a[i][k]/a[k][k]
            for j in range(k+1,len(a)):a[i][j]-=factor*a[k][j]
    return True
def pencil(x,y):
    n,d=len(x),len(x[0])
    def cross(a,b):
        s=[sum(t) for t in zip(*a)];r=[sum(t) for t in zip(*b)]
        aa=[[s[i]*r[j]+s[j]*r[i] for i in range(d)] for j in range(d)]
        bb=[[n*sum(v[i]*w[j]+v[j]*w[i] for v,w in zip(a,b))-aa[j][i]
             for i in range(d)] for j in range(d)]
        assert pd(bb)
        return aa,bb
    blocks=[cross(x,x),cross(x,y),cross(y,y)]
    def test(k):
        return all(pd([[k*k*bij-(n-1)*aij for aij,bij in zip(ar,br)] for ar,br in zip(a,b)]) for a,b in blocks)
    l,h=0,20000
    assert test(Q(h,1000))
    while h-l>1:
        m=(l+h)//2
        if test(Q(m,1000)):h=m
        else:l=m
    radius=sqrt((n-1)*d/(n-d)*fisher.isf(.05,d,n-d))
    return dict(upper=h/1000,dimension=d,nominal_hotelling_95=radius,includes_zero=h/1000<radius)
def exact(chain,u,pooled):
    # Preserve the exact dyadic values of all 96 stored frame means. One uniform t check.
    raw=chain[:,:,:,4:20].reshape(32,96,2,4,4)
    pairs=[]
    for a in raw:
        coeff=[[sum(map(Q.from_float,a[:,b,t,k])) for b in range(2) for k in range(4)] for t in [1,2,3]]
        if pooled:coeff=[[s[i]+s[i+4] for i in range(4)] for s in coeff]
        x,y,z=coeff
        pairs.append((z,[c+u*(b-a) for a,b,c in zip(x,y,z)]))
    return pencil(*zip(*pairs))
def directional(g,b,coefs):
    return np.einsum('nsi,si->n',b,coefs),np.einsum('nsij,si,sj->n',g,coefs,coefs)
def fit(g,b,kind):
    group=kind=='group'
    if not group:g=g.sum(1,keepdims=True);b=b.sum(1,keepdims=True)
    n=1 if kind=='linear' else 4
    c=np.zeros((len(b[0]),4))
    for i in range(len(c)):
        B=b[:12,i,:n].mean(0);C=g[:12,i,:n,:n].mean(0)
        assert np.linalg.eigvalsh(C)[0]>1e-5
        c[i,:n]=np.linalg.solve(C,B)
    if not group:c=np.repeat(c,2,axis=0)
    return c
def study(raw,cuts,side,U):
    assert raw.shape==(32,96,2,35) and cuts.shape==(32,96,20,5)
    a=raw.mean(1);g=untri(a[:,:,20:30],4);b=a[:,:,4:20].reshape(32,2,4,4)
    assert np.max(abs(raw[:,:,:,0].sum(2)-1))<5e-14
    assert np.linalg.eigvalsh(g).min()>0
    wr=raw[:,:,:,30:].sum(2)
    ext=np.load(HERE.parent/'prefix-force/extra.npz',allow_pickle=False)['frames'][side//2-2,:,:,42:59:4]
    err=np.max(abs(wr-ext))
    assert err<5e-14
    w=wr.mean(1);u=float(U)
    def B(t):return b[:,:,3]+t*(b[:,:,2]-b[:,:,1])
    def N(t):return w[:,4]-2*t*(w[:,2]-w[:,3])+t*t*(w[:,0]-2*w[:,1]+w[:,2])
    out=dict(side=side,max_W_error=float(err),mass=a[:,:,0].mean(0).tolist(),u_max=u,
        gram=g.mean(0).tolist(),endpoint_N=[summary(N(t)) for t in [0,u]],
        pooled=exact(raw,U,True),grouped=exact(raw,U,False))
    fits={}
    for name,b0 in [('M',b[:,:,0]),('Pv',b[:,:,1]),('Pz2',B(u/2))]:
        tests={}
        for kind in ['linear','pooled','group']:
            c=fit(g,b0,kind)
            yy=dict(coefficients=c.tolist(),hold=[])
            for t in ([0.,u] if name=='Pz2' else [0.]):
                J,C=directional(g,B(t) if name=='Pz2' else b0,c)
                yy['hold'].append(dict(J=summary(J[12:]),C=summary(C[12:]),gain=summary((2*J-C)[12:])))
            # A fixed c with no u dependence. Midpoint u was used only to choose c on training chains.
            tests[kind]=yy
        fits[name]=tests
    out['held']=fits
    out['responses']={label:[summary(x) for x in vec.reshape(32,-1).T] for label,vec in
                      [('M',b[:,:,0]),('Pv',b[:,:,1]),('Pz2_zero',B(0.)),('Pz2_max',B(u))]}
    # Control of a true *difference* in held-out gains, retaining paired chain covariance.
    increments={}
    for name,b0 in [('M',b[:,:,0]),('Pv',b[:,:,1]),('Pz2',B(u/2))]:
        coeffs=[fit(g,b0,k) for k in ('linear','pooled','group')]
        rows=[]
        for t in ([0.,u] if name=='Pz2' else [0.]):
            vec=B(t) if name=='Pz2' else b0
            scores=[2*j-h for j,h in [directional(g,vec,c) for c in coeffs]]
            rows.append([summary((y-x)[12:]) for x,y in zip(scores,scores[1:])])
        increments[name]=rows
    out['increments']=increments
    # For one and two electric cuts form a, b, c and the paired gain a-2b+c.
    m=cuts.mean(1);e=m[:,:5];h=untri(m[:,5:].transpose(0,2,1),5)
    levels=[]
    cap=3*side**3*2.299188;top=2*int(cap/2)
    while top+2<=cap or (top+2-cap)**2<=20*(top+2+cap):top+=2
    for i,deg in enumerate([2*int(x*cap/2) for x in [.55,.60,.65]]+[top,None]):
        gain=e[:,i]-2*h[:,:,i,4]+h[:,:,i,i]
        j=e[:,i]-h[:,:,i,4];cost=e[:,i]-h[:,:,i,i]
        assert np.max(abs(2*j-cost-gain))<1e-14
        def rows(z):
            return dict(M=summary(z[:,0]),Pv=summary(z[:,1]),
                        Pz2_bernstein=[summary(z[:,2]),summary(z[:,2]+u*z[:,3]/2),summary(z[:,2]+u*z[:,3]+u*u*z[:,4])])
        levels.append(dict(degree=deg,gain=rows(gain),response=rows(j),cost=rows(cost)))
    out['electric']=levels
    out['saved_cut_entries']=int(cuts.size)
    return out
def main():
    frames=np.load(HERE/'frames.npz',allow_pickle=False)['frames']
    cuts=np.load(HERE/'cuts.npz',allow_pickle=False)['frames']
    limits=json.loads((HERE.parent/'z2-color-paths/reference.json').read_text(),parse_float=Q)['boxes']
    return dict(training=list(range(12)),holdout=list(range(12,32)),scope='Retrospective per box and per row, Student t without thermal correction; no new event',
                boxes=[study(x,y,l,limits[str(l)]['u'][1]) for l,x,y in zip([4,6],frames,cuts)])
if __name__=='__main__':print(json.dumps(main(),indent=2))
