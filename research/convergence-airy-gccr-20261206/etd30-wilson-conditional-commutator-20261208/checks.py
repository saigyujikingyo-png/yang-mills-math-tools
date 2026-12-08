import json, math, itertools
import numpy as np
from scipy.special import ive, roots_jacobi, roots_legendre, eval_chebyu
from collections import deque
from fractions import Fraction

# 1. Exact private link geometry in an open four-cube.
geometry=[]
for L in (3,4,5,6,8):
    V=list(itertools.product(range(L+1),repeat=4)); Vset=set(V)
    def step(x,i,s=1):
        y=list(x); y[i]+=s; return tuple(y)
    E={(x,i) for x in V for i in range(4) if x[i]<L}
    I={(x,0) for x in V if all(0<x[j]<L for j in range(4)) and all(z%2==0 for z in x) and x[0]+1<L}
    P=[]; counts={e:0 for e in I}
    for x in V:
        for i,j in itertools.combinations(range(4),2):
            if x[i]<L and x[j]<L:
                edges=[(x,i),(step(x,i),j),(step(x,j),i),(x,j)]
                hits=set(edges)&I; assert len(hits)<=1
                for e in hits: counts[e]+=1
                P.append((x,i,j))
    assert all(v==6 for v in counts.values())
    seen={(0,0,0,0)}; queue=deque(seen)
    while queue:
        x=queue.popleft()
        for i in range(4):
            for s in (-1,1):
                y=step(x,i,s); e=(x if s==1 else y,i)
                if y in Vset and e in E-I and y not in seen:
                    seen.add(y); queue.append(y)
    assert seen==Vset
    geometry.append(dict(L=L,faces=len(P),private=len(I),connected=True))

# 2. Independent continuous commutator character integral.
# t,u are real quaternion coordinates; relative axis dot product z uniform [-1,1].
def spectrum(h,j,n=48,maxd=12):
    t,w=roots_jacobi(n,.5,.5); z,v=roots_legendre(n); v=v/2
    wh=w*np.exp(h*(t-1)); wh/=wh.sum()
    wj=w*np.exp(j*(t-1)); wj/=wj.sum()
    c=1-2*(1-t[:,None,None]**2)*(1-t[None,:,None]**2)*(1-z[None,None,:]**2)
    weights=wh[:,None,None]*wj[None,:,None]*v[None,None,:]
    # Stable fundamental value, including h=j=0.
    r=lambda a: 0. if a==0 else float(ive(3,a)/ive(1,a))
    l2=1-.75*(1-r(h))*(1-r(j))
    vals=[float(np.sum(weights*eval_chebyu(d-1,c))/d) for d in range(1,maxd+1)]
    assert abs(vals[0]-1)<5e-12 and abs(vals[1]-l2)<5e-11, (h,j,n,vals[0],vals[1],l2)
    assert min(vals)>=-2e-11 and max(vals[1:])<=l2+5e-11
    H=1+max(h,j)
    assert all(1-x+5e-11>=min(d*d,H)/(72*H*H) for d,x in enumerate(vals[1:],2))
    return l2,vals
pairs=[(0,0),(0,1),(0,64),(1,3),(4,8),(16,32),(24,24),(64,64),(96,96),(256,256),(384,384)]
rows=[]; maxerr=0
for h,j in pairs:
    a,v=spectrum(h,j,96); _,v2=spectrum(h,j,128)
    err=max(abs(x-y) for x,y in zip(v,v2)); maxerr=max(maxerr,err)
    assert err<2e-9
    if h==j==0: assert max(abs(x-1/d**2) for d,x in enumerate(v2,1))<2e-11
    rows.append(dict(h=h,j=j,lambda2=a,lambda3=v2[2],lambda4=v2[3],max_refinement_error=err))

# 3. Numerical scale from exact worst-case fundamental eigenvalue and proved conservative L-infty bound.
scales=[]
for beta in (1,4,16,64,256,1024):
    h=6*beta; c3=ive(3,h)/ive(1,h); gap=.75*(1-c3)**2
    q=1-gap; logB=math.log(6*math.pi)+.5+1.5*math.log1p(h)
    logK=4*logB+math.log(math.pi**2/6)
    k_l2=math.ceil(math.log(.1)/math.log1p(-gap))
    k_inf=4+math.ceil((logK-math.log(.1))/-math.log1p(-gap))
    g2=.75*(1-c3*c3)**2
    C=(6*math.pi*math.exp(.5))**4*math.pi**2/6
    u=max(6.,math.log(2*C/.1),.5*math.log(10/.1))
    assert 5*math.exp(-2*u)+C*(1+h)**6*math.exp(-u*(1+h))<=.1
    k_inf_quadratic=4+math.ceil(72*(1+h)**2*u)
    scales.append(dict(beta=beta,gap=float(gap),beta2_gap=float(beta**2*gap),replica_gap=float(g2),k_l2_01=k_l2,k_linf_01=k_inf,k_linf_quadratic_01=k_inf_quadratic))

# 4. Actual local action factorization at arbitrary retained configuration, on a periodic 4^4 box.
rng=np.random.default_rng(20261208)
def qmul(a,b):
    return np.r_[a[0]*b[0]-np.dot(a[1:],b[1:]),a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def inv(a): return a*np.array([1,-1,-1,-1])
def randq():
    q=rng.normal(size=4); return q/np.linalg.norm(q)
N=4; V=list(itertools.product(range(N),repeat=4))
def step(x,i):
    y=list(x); y[i]=(y[i]+1)%N; return tuple(y)
I={(x,0) for x in V if all(z%2==0 for z in x)}
U={(x,i):randq() for x in V for i in range(4)}
# A valid coordinate twist t01 supported on x0=x1=0, with other coordinates free.
faces=[]
for x in V:
    for i,j in itertools.combinations(range(4),2):
        es=[(x,i),(step(x,i),j),(step(x,j),i),(x,j)]
        ori=[1,1,-1,-1]
        hit=set(es)&I; assert len(hit)<=1
        faces.append((es,ori,-1 if (i,j)==(0,1) and x[0]==x[1]==0 else 1))
# Evaluate each incident plaquette at the quaternion basis to recover the exact linear staple coefficients.
base=np.eye(4); H={e:np.zeros(4) for e in I}
def trface(es,ori,sign,replace=None):
    p=base[0]
    for e,o in zip(es,ori):
        v=U[e] if replace is None or e!=replace[0] else replace[1]
        p=qmul(p,v if o==1 else inv(v))
    return sign*p[0]
fixed=0; varied=[]
for es,ori,sign in faces:
    hit=set(es)&I
    if not hit: fixed+=trface(es,ori,sign); continue
    e=next(iter(hit)); H[e]+=np.array([trface(es,ori,sign,(e,u)) for u in base]); varied.append((es,ori,sign))
assert max(np.linalg.norm(h) for h in H.values())<=6+1e-12
err=0
for k in range(40):
    for e in I: U[e]=randq()
    lhs=sum(trface(*f) for f in varied)
    rhs=sum(np.dot(U[e],H[e]) for e in I)
    err=max(err,abs(lhs-rhs)); assert abs(lhs-rhs)<1e-10
    for e in I:
        h=np.linalg.norm(H[e]); r=qmul(U[e],inv(H[e]/h)) if h else U[e]
        assert abs(h*r[0]-np.dot(U[e],H[e]))<1e-12

# 5. Exact conditional sampling (no full Gibbs sampling): residuals on one fixed exterior.
def sample_rotors(h,n):
    out=[]; count=0
    while count<n:
        batch=max(256,2*(n-count))
        if h>=1:
            x=rng.gamma(1.5,1/h,size=batch)
            ok=(x<2)&(rng.random(batch)<np.sqrt(np.maximum(0,1-x/2)))
            t=1-x[ok]
            axis=rng.normal(size=(len(t),3)); axis/=np.linalg.norm(axis,axis=1)[:,None]
            q=np.column_stack((t,axis*np.sqrt(np.maximum(0,1-t*t))[:,None]))
        else:
            q=rng.normal(size=(batch,4)); q/=np.linalg.norm(q,axis=1)[:,None]
            q=q[rng.random(batch)<np.exp(h*(q[:,0]-1))]
        out.append(q); count+=len(q)
    return np.concatenate(out,axis=0)[:n]
def mul_batch(a,b):
    return np.column_stack((a[:,0]*b[:,0]-np.sum(a[:,1:]*b[:,1:],axis=1),a[:,0,None]*b[:,1:]+b[:,0,None]*a[:,1:]+np.cross(a[:,1:],b[:,1:])))
def ib(a): return a*np.array([1,-1,-1,-1])
def word_sample(two_copy):
    n=40000; beta=2.3; hs=[beta*np.linalg.norm(H[e]) for e in sorted(I)]
    product=np.tile(np.array([1.,0,0,0]),(n,1)); predicted=1.
    for a,b in zip(hs[::2],hs[1::2]):
        x=sample_rotors(a,n); y=sample_rotors(b,n)
        ca=ive(3,a)/ive(1,a) if a else 0.; cb=ive(3,b)/ive(1,b) if b else 0.
        if two_copy:
            x=mul_batch(x,ib(sample_rotors(a,n))); y=mul_batch(y,ib(sample_rotors(b,n)))
            ca=ca*ca; cb=cb*cb
        word=mul_batch(mul_batch(mul_batch(x,y),ib(x)),ib(y))
        product=mul_batch(product,word)
        predicted*=1-.75*(1-ca)*(1-cb)
    assert np.max(np.abs(np.linalg.norm(product,axis=1)-1))<1e-12
    mean=float(product[:,0].mean()); se=float(product[:,0].std(ddof=1)/np.sqrt(n))
    assert abs(mean-predicted)<6*se
    return dict(two_copy=two_copy,n=n,beta=beta,concentrations=hs,mean=mean,prediction=predicted,se=se,z_score=(mean-predicted)/se)
mc=[word_sample(False),word_sample(True)]

# 6. Exact finite class-normalizer guard: uniform conditional terminal law does not pay prior weights.
z0,z1=Fraction(9),Fraction(1); w0,w1=Fraction(3),Fraction(7)
mean=(w0+w1)/2; assert (z0*mean-z1*mean)/(z0*mean+z1*mean)==Fraction(4,5)
print(json.dumps(dict(status='PASS',geometry=geometry,character_rows=rows,max_quadrature_refinement_error=maxerr,scales=scales,actual_action=dict(private=len(I),varied_faces=len(varied),configurations=40,max_error=err),conditional_sampling=mc,normalizer_control='9:1 remains 9:1 after uniform terminal tilt'),indent=2))
