"""FR: shell and matrix identities. Finite controls, no Wilson trajectory."""
from itertools import product
import numpy as np


def distances(n):
    a = np.arange(n)
    b = abs(a[:, None]-a[None, :])
    return np.minimum(b, n-b)


def geometry(n):
    d = distances(n)
    assert n%8 == 0
    # 3D max distance factors through independent 1D intervals.
    r = 1
    while r < n:
        starts = list(range(0,n,r))
        for a in starts:
            def cell(q):
                return np.arange(q,min(n,q+r))
            A = cell(a)
            Ap = cell(a//(2*r)*(2*r))
            Ap = np.arange(Ap[0],min(n,Ap[0]+2*r))
            count = 0
            for b in starts:
                B = cell(b)
                Bp = np.arange(b//(2*r)*(2*r),min(n,b//(2*r)*(2*r)+2*r))
                if d[np.ix_(Ap,Bp)].min()<=8*r:
                    count += 1
                    assert d[np.ix_(A,B)].max()<=12*r
                if d[np.ix_(A,B)].min()>4*r:
                    assert r<=n//8-1
            assert count**3<=32**3
        r *= 2
    h=n//4
    layers=distances(h)[:, :2].min(1)
    assert layers[h//2]==layers[h//2+1]==h//2-1


def pos(S):
    e,v = np.linalg.eigh((S+S.T)/2)
    return (v*e.clip(min=0))@v.T


def pk(S,b):
    return np.sum((np.linalg.eigvalsh(S)-b).clip(min=0)**2)


def spin():
    # A real tilted nearest-neighbour ring. Keep complete shells and
    # compare actual conditional means to a more distant measurement.
    n=12
    x=np.array(list(product((-1.,1.), repeat=n)))
    z=np.linspace(-.4,.7,n)
    d=distances(n)
    for c in (-.8,.2,.95):
        w=np.exp(c*(x*np.roll(x,1,axis=1)).sum(1)+x@z)
        w /= w.sum()
        y=x-w@x
        def mu(i,r):
            lo=(x[:,(i-r)%n]>0).astype(int)
            hi=(x[:,(i+r)%n]>0).astype(int)
            k=lo+2*hi
            return (np.bincount(k,w*y[:,i])/np.bincount(k,w))[k]
        for i in range(n):
            j=(i+5)%n
            a,b=mu(i,1),mu(j,1)
            assert abs(w@(a*b-y[:,i]*y[:,j]))<1e-12
            assert w@mu(i,3)**2 <= w@mu(i,2)**2+1e-13 <= w@a**2+2e-13
            assert d[i,j]>4


def blocks(n,seed):
    # Conditional on a common Gaussian factor, the precision has range one.
    rng=np.random.default_rng(seed)
    d=distances(n)
    Q=np.diag(2.02+rng.random(n)*.3)-(d==1).astype(float)
    w=rng.normal(size=(n,2))*.2
    R=w@w.T
    S=np.linalg.inv(Q)+R
    pairs={}
    cover=np.zeros((n,n))
    N=np.zeros_like(S)
    def split(a,b,r):
        if max(a,b)>=n: return
        A=np.arange(a,min(a+r,n))
        B=np.arange(b,min(b+r,n))
        ix=np.ix_(A,B)
        if d[ix].min()>4*r:
            pairs.setdefault(r,[]).append((a,b))
        elif r==1:
            N[ix]=S[ix]
        else:
            for i,j in product((0,r//2), repeat=2): split(a+i,b+j,r//2)
            return
        cover[ix]+=1
    split(0,0,1<<(n-1).bit_length())
    assert np.all(cover==1)
    H=np.sum(abs(N*R))
    K0=.85
    W0=np.maximum(0,abs(N).sum(1)-K0)@np.diag(R)
    Q1=Q2=cost=errors=0.
    K=2*K0
    cnt=0
    for j,r in enumerate(sorted(pairs)):
        deg=max(np.bincount([a for a,b in pairs[r]]))
        q=.25/(deg*(j+1)**2)
        Q1+=deg*q
        Q2+=deg*q*q
        D={}
        def cell(a): return np.arange(a,min(n,a+r))
        pinch=0.
        for a in range(0,n,r):
            A=cell(a)
            I=np.where(d[A].min(0)<r)[0]
            k=np.searchsorted(I,A)
            ix=np.ix_(A,A)
            # The shell also includes the latent variable. Conditioning on
            # the exterior gives exactly the same covariance as the shell.
            D[a]=S[ix]-np.linalg.inv(Q[np.ix_(I,I)])[np.ix_(k,k)]
            assert np.linalg.eigvalsh(D[a]-R[ix]).min()>=-1e-11
            E=pos(D[a]-q*S[ix])
            W0+=deg*np.sum(E*R[ix])
            cost+=deg*pk(D[a],q*K)
            errors+=deg*np.sum(E**2)
            pinch+=pk(S[ix],K)
        assert pinch<=pk(S,K)+1e-9
        for a,b in pairs[r]:
            cnt+=1
            ix=np.ix_(cell(a),cell(b))
            X=S[ix]
            H+=abs(np.sum(X*R[ix]))
            V=np.block([[D[a],X],[X.T,D[b]]])
            assert np.linalg.eigvalsh(V).min()>=-1e-11
            residual=((np.linalg.svd(X,compute_uv=False)-q*K).clip(min=0)**2).sum()
            assert residual<=(pk(D[a],q*K)+pk(D[b],q*K))/2+1e-11
    assert Q1<.5
    assert np.sqrt(pk(S,K))<=np.sqrt(pk(N,K0))+np.sqrt(cost)+1e-9
    assert (1-np.sqrt(Q2))*np.sqrt(pk(S,K))<=np.sqrt(pk(N,K0))+np.sqrt(errors)+1e-9
    assert np.sum(S*R)<=H+1.e-10
    assert (1-Q1)*H<=K0*np.trace(R)+W0+1e-9
    return cnt


if __name__=="__main__":
    spin()
    sizes=(16,24,32,40,48,56,64,72)
    for n in sizes: geometry(n)
    count=sum(blocks(n,n) for n in sizes)
    for b in (.11,.2,.25,.28):
        alpha=14*.25*b
        terms=[8**j*alpha**(2*2**j) for j in range(16)]
        assert alpha<1 and terms[-1]<1e-24 and np.isfinite(sum(terms))
    print(f"FR: 36 conditional shell pairs, {len(sizes)} periodic partitions, {count} far blocks, 4 dyadic sums.")
