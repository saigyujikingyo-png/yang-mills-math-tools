"""Exact bounds for descriptive ratios of SEs, conditional on the stored binary64 observations."""
import json, math
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
def load(name,digest):
    p=HERE/name
    assert sha256(p.read_bytes()).hexdigest()==digest
    return p
def coeffs(g,u):
    n=len(g)-1
    a=[s*u**i for i,s in enumerate(g)]
    return [sum(F(math.comb(j,i),math.comb(n,i))*a[i] for i in range(j+1)) for j in range(n+1)]
def square(A,u):
    return coeffs([sum(A[i,j] for i in range(3) for j in range(3) if i+j==k) for k in range(5)],u)
def enclose(q):
    assert q>=0
    d=10**8
    t=math.isqrt((q.numerator*d*d)//q.denominator)
    assert F(t,d)**2<=q<F(t+1,d)**2
    return t/d,(t+1)/d
def stat(x,u):
    # x contains chain sums, not chain means
    assert x.shape==(32,3)
    n=len(x)
    m=x.sum(0)
    r=np.outer(m,m)
    G=n*(x.T@x)-r
    D=square(G,u)
    assert min(D)>0
    qb=square((n-1)*r,u)
    tmax=enclose(max(a/b for a,b in zip(qb,D)))[1]
    bounds=coeffs(m,u)
    vals=[]
    for v in (F(0),u):
        w=np.array([F(1),v,v*v],dtype=object)
        y=m@w
        c=w@G@w
        assert c>0
        vals.append([float(10**6*y/(96*n)),math.sqrt(float(10**12*c/((n*96)**2*(n-1)))),float(y)*math.sqrt(float((n-1)/c))])
    return dict(endpoints=[[round(v,8) for v in z] for z in vals],abs_t_upper=tmax,
                mean_hull_e6=[round(float(i*10**6/(96*n)),8) for i in (min(bounds),max(bounds))]),D
def compare(v,u):
    a,b,c=v.transpose(1,0,2)
    row={}
    den={}
    for key,y in [('old',a),('average',b),('last',c),('change',b-a),('last_minus_old',c-a)]:
        row[key],den[key]=stat(y,u)
    rr=[a/b for a,b in zip(den['old'],den['average'])]
    row['SE_gain']=[enclose(min(rr))[0],enclose(max(rr))[1]]
    return row
def exact_sums(x):
    # Exact conversion after binary64 export. The scale is common to all observations.
    v=np.ldexp(x,120)
    assert np.equal(v,np.trunc(v)).all() and np.isfinite(v).all()
    y=np.array([F(sum(map(int,row)),2**120) for row in v.transpose(0,2,1).reshape(-1,96)],dtype=object)
    return y.reshape(32,3,3,3,3)
def report():
    path=load('arms.npz','036991c10854aeed6de6bb6bf953e5bddd1188c9e1a34900cffb3b679f0de40d')
    x=np.load(path,allow_pickle=False)['frames']
    assert x.shape==(2,32,96,90) and x.dtype==np.float64 and np.isfinite(x).all()
    star=load('../cut-balance/star.npz','e7e101888a85a717746f8666f6fbb23982420c6ac8637f3bbe006f355de33e9b')
    raw=np.load(star,allow_pickle=False)['frames']
    expect=raw[:,:,:,[3,5,6],:][...,[3,4,5,8,9,10,13,14,15]].reshape(2,32,96,3,3,3).swapaxes(3,4)
    err=float(np.max(abs(x[...,:27].reshape(expect.shape)-expect)))
    assert err<4e-15
    ref=json.loads(load('../z2-color-paths/reference.json','9bd9f51aa4696258e54a6ba8422fb59d4cd2f2c8060be6fc57454b4b90f86d2d').read_text())
    out=dict(raw_delta=err,raw_count=expect.size,shape=list(x.shape),beta='2.299188',Nt=288,boxes={})
    for L,X in zip(['4','6'],x):
        lim=ref['boxes'][L]['u']
        u=F(str(lim[1]))
        assert lim[0]==0 and u==F(ref['boxes'][L]['u_moment_upper_rational'])
        y=exact_sums(X[:,:,:81])
        out['boxes'][L]=box={'max_u':str(u),'F2':np.round(X[:,:,81:].reshape(32,96,3,3).mean((0,1)),9).tolist()}
        for k,m in [('A',y[:,:,0]),('B1',y[:,:,1]),('B4',y[:,:,2]),
                    ('one',F(15,4)*y[:,:,0]-4*y[:,:,1]),('four',F(7,9)*y[:,:,0]-y[:,:,2])]:
            box[k]={name:compare(r,u) for name,r in [('D12',m[:,:,0]),('raw12',m[:,:,1]),('unit',m[:,:,2]),('zero',m[:,:,1]-m[:,:,0])]}
        for k in ('one','four'):
            assert box[k]['D12']['SE_gain'][0]>4.6 and box[k]['D12']['average']['abs_t_upper']<.5
            assert box[k]['zero']['average']['abs_t_upper']<1.21
    return out
if __name__=='__main__':
    print(json.dumps(report(),indent=2))
