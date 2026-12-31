from collections import Counter
import numpy as np
from random import Random
from math import log
rng=Random(0x29134)
def runs(w):
    n=len(w)
    for x,c in enumerate(w):
        if c<0 or c==w[x-1]: continue
        d=1
        while d<n and w[(x+d)%n]==c:d+=1
        yield (x,d,c)
def exterior_decode(view,v,n,m,meta):
    got=set((x,d,view[z]) for z,x,d in meta)
    for i in range(1,len(view)):
        if view[i]<0 or view[i]==view[i-1]: continue
        d=1
        while i+d<len(view) and view[i+d]==view[i]:d+=1
        if i+d<len(view) and d>=m: got.add(((v+i)%n,d,view[i]))
    return got
def geometry():
    checks=Counter()
    for trial in range(16000):
        n=rng.randrange(46,128)
        m=rng.randrange(12,n//2-1)
        w=[]
        while len(w)<n:
            w.extend([rng.randrange(-1,4)]*rng.choice([1,2,3,4,5,6,10,11,12,13,m,m+2,n-4]))
        w=w[:n]
        w=w[trial%n:]+w[:trial%n]
        if len(set(w))==1 and w[0]!=-1:continue
        truth=set(t for t in runs(w) if t[1]>=m)
        def same(i):
            t=tuple(w[k%n] for k in range(i,i+4))
            return t[0] if t[0]!=-1 and t.count(t[0])==4 else None
        for j in {0,n-1,trial%n,rng.randrange(n)}:
            x=same(j-4)
            y=same(j)
            if x!=y: continue
            if x is None:
                checks['immediate']+=1
                left=right=4
            else:
                back=next(k for k in range(1,n+1) if w[(j-k)%n]!=x)-1
                ahead=next(k for k in range(n) if w[(j+k)%n]!=x)
                if ahead+back>=m:continue
                left=next(k for k in range(4,n+1) if same(j-k) is None)
                right=next(k for k in range(4,n+1) if same(j+k-4) is None)
                assert left==back+1 and right==ahead+1
                checks['central']+=1
            t=n-left-right
            assert 2*t>=n
            v=(j+right)%n
            view=[w[(v+k)%n] for k in range(t)]
            meta=[]
            for z in (0,t-1):
                for s,d,c in truth:
                    if (v+z-s)%n<d: meta.append((z,s,d))
            assert exterior_decode(view,v,n,m,meta)==truth
            checks['metadata']+=bool(meta)
            checks['same reported crossing']+=len(meta)>1 and meta[0][1:]==meta[1][1:]
            checks['wraps']+=v+t>n
    print('geometry',checks)
def discrete():
    rng=np.random.default_rng(0x2911)
    checks=Counter()
    for i in range(2200):
        n=int(rng.integers(2,8))
        # symmetric nonnegative definite U, symmetric elementwise dominated G, possible zero rows
        b=rng.random((n,n))**9
        U=b@b.T
        U/=np.linalg.norm(U,2)
        R=rng.random((n,n))**3
        R=(R+R.T)/2
        if i%3==0: R[0]=0;R[:,0]=0
        if i%4==0: np.fill_diagonal(R,0.)
        G=R*np.linalg.matrix_power(U,4)
        if np.linalg.norm(G)==0:continue
        s=0 if i%2 else int(rng.integers(0,8))
        t=8+s+int(rng.integers(0,6))
        us=np.linalg.matrix_power(U,s)
        ut=np.linalg.matrix_power(U,t)
        Z=np.trace(np.linalg.matrix_power(U,s+t+8))
        b=np.linalg.norm(G,axis=1)
        r=np.divide(G,np.outer(b,b),out=np.zeros_like(G),where=np.outer(b,b)>0)
        V=r*G
        assert abs(np.linalg.norm(V,2)-1)<2.e-12
        ref1=np.outer(b,b)*us;ref2=np.outer(b,b)*ut
        ref=np.einsum('ij,kl->ijkl',ref1/ref1.sum(),ref2/ref2.sum())
        zeta=np.einsum('ij,jk,kl,li->ijkl',us,G,ut,G)/Z
        opt=rng.random(zeta.shape)**7
        if i%3==0: opt*=rng.random(zeta.shape)<.42
        mass=zeta*opt
        alpha=mass.sum()
        if not alpha>0:continue
        p=mass/alpha
        # sharper root-moment inequality for jointly selected subevent
        D=np.divide(p,ref,out=np.ones_like(p),where=p>0)
        f1=np.linalg.norm(G)
        lhs=(p*np.log(D)).sum()
        mid=2*log((p*D**.5).sum())
        rhs=6*log(f1)-2*log(Z)-3*log(alpha)
        assert lhs<=mid+1.e-9 and mid<=rhs+1.e-9
        checks['s0']+=s==0
        checks['zero rows']+=np.any(b==0)
        checks['indefinite']+=np.linalg.eigvalsh(G)[0]<-1.e-15
        checks['selected']+=1
    print('bridge',checks)


def code():
    # Deterministic hard cap. The decoder for a retained exterior needs
    # only the threshold key and the two possibly crossing run locations.
    random = Random(152912)
    cases = 0
    for _ in range(4500):
        n = random.randrange(64, 194)
        costs = {i:random.randint(1,21) for i in range(7)}
        w = []
        while len(w)<n:
            w.extend([random.randrange(-1,7)]*random.randint(1,25))
        w = w[:n]
        if len(set(w))==1:
            continue
        order=sorted([t for t in runs(w) if t[1]>=12],key=lambda t:(-t[1],t[0]))
        cap=random.randrange(1,41)
        used=0
        got=set()
        for s,d,c in order:
            if used+costs[c]>cap: break
            got.add((s,d,c))
            used+=costs[c]
        cutoff=max([(-d,s) for s,d,c in got],default=(-n-1,0))
        assert got=={t for t in order if (-t[1],t[0])<=cutoff}
        for z in sorted({0,n,12}|{d for s,d,c in order}):
            total=sum(costs[c] for s,d,c in order if d>=z)
            ret=sum(costs[c] for s,d,c in got if d>=z)
            assert ret==min(total,used)
            assert 0<=min(cap,total)-ret<=max(costs.values())
        for j in (random.randrange(n),0,n-1):
            if any((j-s)%n<d and (s,d,c) in got for s,d,c in order):
                continue
            def fixed(start):
                return w[start%n]>=0 and all(w[(start+t)%n]==w[start%n] for t in (1,2,3))
            if fixed(j-4) or fixed(j):
                if not(fixed(j-4) and fixed(j) and w[j-1]==w[j]):continue
                left=next(k for k in range(4,n+1) if not fixed(j-k))
                right=next(k for k in range(4,n+1) if not fixed(j+k-4))
            else:
                left=right=4
            length=n-left-right
            if length*2<n:continue
            v=(j+right)%n
            view=[w[(v+i)%n] for i in range(length)]
            meta=[(i,s,d) for i in (0,length-1) for s,d,c in got if (v+i-s)%n<d]
            out=exterior_decode(view,v,n,12,meta)
            assert {t for t in out if (-t[1],t[0])<=cutoff}==got
            cases+=1
    assert cases>=1000
    print("IQ43 hard cap and exterior",cases)

def count_flags():
    g=np.random.default_rng(910)
    for _ in range(768):
        n,k=int(g.integers(1,6)),int(g.integers(1,7))
        P=g.random((2**n,k))**5
        P/=P.sum()
        rows=P.sum(1)
        prior=P.sum(0)
        joint=np.log(P/rows[:,None]/prior[None,:])
        lsum=np.zeros_like(P)
        tc=np.log(rows)
        tccond=np.log(P/prior[None,:])
        for i in range(n):
            v=(np.arange(2**n)>>i)%2
            W=np.array([P[v==j].sum(0) for j in (0,1)])[v]
            lsum+=np.log(W/prior[None,:]/W.sum(1)[:,None])
            tc-=np.log(W.sum(1))
            tccond-=np.log(W/prior[None,:])
        np.testing.assert_allclose(lsum,joint+tc[:,None]-tccond,rtol=1e-11,atol=1e-11)
        assert ((P*np.maximum(0,lsum-log(k))).sum()<=rows@tc+3+1e-10)
    print('IQ49 actual multi-information 768')

def two_weights():
    # This demonstrates strict Jensen for the rate functions, not
    # the existence of a Wilson history with two entropy peaks.
    def f(v,c):
        return v if c>=v else c*(1+log(v/c))
    assert (f(.2,.5)+f(1,.5))/2 < f(.6,.5)
    print('fixed vs averaged synthetic',round((f(.2,.5)+f(1,.5))/2,8),round(f(.6,.5),8))

if __name__=='__main__':
    geometry()
    discrete()
    code()
    count_flags()
    two_weights()
