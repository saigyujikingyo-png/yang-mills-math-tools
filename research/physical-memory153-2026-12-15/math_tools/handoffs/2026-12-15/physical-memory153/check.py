"""Small finite checks for MM. No Yang--Mills sample is used."""
from itertools import product
from fractions import Fraction as F
from math import log
import numpy as np

def relative_kernel(p, bins):
    joint = (bins * p[:, None])
    return (bins / (p @ bins)) @ joint.T

def make_kernel(p, joints, observed):
    den = joints.sum(axis=0, keepdims=True)
    weights = joints / den
    oo = joints / p[:, None]
    E = (oo @ weights.T)
    cols = sorted(set(observed))
    B = np.array([[float(c == b) for b in cols] for c in observed])
    K = relative_kernel(p, B)
    O0 = K @ oo
    tv = abs(oo-O0).sum(axis=1)/2
    idx = (joints > 0)
    info = (joints[idx] * np.log(oo[idx]/O0[idx])).sum()
    idx = E > 0
    cost = ((p[:, None]*E)[idx] * np.log(E[idx]/K[idx])).sum()
    assert 0 <= cost+1e-10 and cost <= info+1e-10
    assert (tv**2 @ p)*2<= info+1e-10
    assert np.linalg.norm(K@E-K) < 1e-10
    assert np.linalg.norm(E@K-K) < 1e-10
    return K,E,info,tv,oo,weights

def check_tables(bits, cycle):
    rng = np.random.default_rng(3211+137*bits+cycle)
    table = np.array(list(product([0,1],repeat=bits)))
    m=len(table)
    modes=4
    bias = rng.uniform(.001,.999,size=(modes,bits))
    if cycle%3==1:
        bias=.0005+.999*(bias>.5)
    prob = rng.dirichlet(np.ones(modes))
    base = prob*np.prod(np.where(table[:,None,:],bias[None,:,:],1-bias[None,:,:]),axis=2)
    p=base.sum(axis=1)
    root=np.sqrt(p)
    def sym(mat):
        return mat*root[:,None]/root[None,:]
    def psd(mat):
        assert np.linalg.norm(mat-mat.T)<1e-8
        assert np.linalg.eigvalsh((mat+mat.T)*.5).min()>=-1e-8
    k_l=[(i,(i+1)%bits) for i in range(bits)]
    k_l+=[tuple(range(0,bits,2)),tuple(range(1,bits,2))]
    rate=rng.dirichlet(np.ones(len(k_l)))
    I=np.eye(m)
    Q=[sym(I-relative_kernel(p, np.eye(2**(bits-1))[table[:,[j for j in range(bits) if j!=i]]@(1<<np.arange(bits-1))])) for i in range(bits)]
    H0,H = np.zeros((2,m,m))
    B=[np.zeros_like(H) for _ in range(3)]
    tau=[.0001,.05,.175]
    f=rng.dirichlet(np.ones(5),size=m)
    if cycle%2:
        f=np.eye(5)[rng.choice(5,m)]
    MSE=0.
    for w, sites in zip(rate,k_l):
        outside=[j for j in range(bits) if j not in sites]
        obs=table[:,outside]@(1<<np.arange(len(outside)))
        joint=(np.eye(2**len(outside))[obs,:,None]*base[:,None,:]).reshape(m,-1)
        K,E,info,tv,oo,weights=make_kernel(p,joint,obs)
        loss=sym(I-E)
        delta=sym(E-K)
        drop=sym(I-K)
        psd(loss)
        psd(delta)
        psd(2*np.diag(tv)-delta)
        psd(sum(Q[i] for i in sites)-loss)
        H0+=w*loss
        H+=w*drop
        for i,t in enumerate(tau):
            B[i]+=w*drop@np.diag(tv>t)@drop
        Z=f-K@f
        z2=(Z**2).sum(axis=1)
        cov=np.einsum('ij,ja,jb->iab',K,Z,Z)
        est=weights.T@Z
        err=(joint*((Z[:,None,:]-est[None,:,:])**2).sum(axis=-1)).sum()
        MSE+=w*err
        assert abs(err-(Z*root[:,None]*(loss@(Z*root[:,None]))).sum())<1e-9
        d=np.einsum('ia,iab,ib->i',Z,cov,Z)
        for th in [.1,.5,.8]:
            v=np.log(np.maximum(1,((1-th)*z2)**2/np.maximum(1e-240,d)))
            for cap in [.2,1.,5.,500.]:
                assert p@(z2*np.minimum(v,cap)) <= 2*info+(p@z2)*log(2)+cap*err/th**2+1e-8
    assert abs(MSE-((root[:,None]*f)*(H0@(root[:,None]*f))).sum())<1e-8
    b,S=np.linalg.eigh(H)
    V=S[:,b>1e-10]/np.sqrt(b[b>1e-10])
    loss=V.T@H0@V
    psd(loss)
    psd(np.eye(len(loss))-loss)
    eps,U=np.linalg.eigh(loss)
    b0=np.linalg.eigvalsh(H0)
    for j in range(1,10):
        h=j/10
        for err in [.0001,.001,.01,.1,.4]:
            assert (b0<err-1e-8).sum() <= (b<h+1e-8).sum()+(eps<err/h+1e-8).sum()
            W=U[:,eps<err]
            for T,t in zip(B,tau):
                psd(V.T@T@V)
                if W.shape[1]:
                    psd(W.T@V.T@T@V@W-(1-(np.sqrt(err)+np.sqrt(2*t))**2)*np.eye(W.shape[1]))
    return len(k_l)
def negative():
    for m in range(3,200):
        z=F(1,(m.bit_length()+1)**2)
        p=[1-z]+[z/m]*m
        nu=F(1,m+1)
        assert sum(p)==1
        for i in (0,1,m):
            for j in (0,1,m):
                E=((1-nu)**2*int(i==j)+(1-(1-nu)**2)*p[j])
                assert E-p[j]==(1-nu)**2*(int(i==j)-p[j])
        assert F(1,m)<1
        assert F(1,2)+F(1,2)==1
        assert F(1,2)*1**2+F(1,2)*(-1)**2==1
def main():
    count=sum(check_tables(b,c) for b in [3,4,5] for c in range(40))
    negative()
    print('MM mixtures=120 conditional updates=%d rank windows=5400 MM16 tests=%d two obstructions=197 sizes ok'%(count,12*count))
if __name__=='__main__':
    main()
