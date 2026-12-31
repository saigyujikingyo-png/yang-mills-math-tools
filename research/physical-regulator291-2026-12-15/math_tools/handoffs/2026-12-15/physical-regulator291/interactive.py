"""Exact interactive disintegrations and finite checks for IQ2 to IQ42.

Run with python3 -IB interactive.py.  None of these finite tables is a
fine-limit estimate of the Wilson law.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import log, exp, ceil
import numpy as np

def protocol():
    """Noisy binary tests, exact reports, repeated reads and random stopping."""
    n_nodes = pairs = 0
    for seed in range(1, 20):
        omega = list(product(range(2), repeat=3))
        w = [1+(k*k+seed*k**3+3*seed) % 47 for k in range(8)]
        p = {v:F(a,sum(w)) for v,a in zip(omega,w)}
        groups = range(8)
        def take(s,x):
            return tuple(x[g] for g in range(3) if s>>g & 1)
        def marg(p,s):
            z = defaultdict(F)
            for x,q in p.items():
                z[take(s,x)] += q
            return z
        p0 = [marg(p,s) for s in groups]
        kl = [0.]*8
        tail = [0.]*8
        cumul = [0.]*8
        budget = 0.
        abs_shift = signed = final_p = 0.
        def step(p,h,hybrid,relmax):
            nonlocal n_nodes, pairs, budget, abs_shift, signed, final_p
            n_nodes += 1
            ps = [marg(p,s) for s in groups]
            b = [[float(q/hybrid[s][i]) for i,q in ps[s].items() if q] for s in groups]
            peak = [max([abs(log(z)) for z in row]+[0]) for row in b]
            relmax = [max(old,now) for old,now in zip(relmax,peak)]
            # A stopping time for each group can depend on the true observed value.
            end = len(h)==5 or (len(h)>=3 and h[-2:]==(0,1))
            if end:
                final_p += float(ps[0][()])
                for s in groups:
                    for i,pr in ps[s].items():
                        if pr:
                            r = float(pr/hybrid[s][i])
                            kl[s] += float(pr)*log(r)
                            tail[s] += float(pr)*(log(r)+1/r-1)
                for x,q in p.items():
                    if not q:
                        continue
                    def post(s):
                        return ps[s][take(s,x)]
                    def base(s):
                        return p0[s][take(s,x)]
                    def ratio(s):
                        return post(s)/hybrid[s][take(s,x)]
                    # A = group 0, B = group 1, C = group 2.
                    a,b,c,d = (7,4,5,6)
                    val = (post(a)*post(b)/(post(c)*post(d))) / (base(a)*base(b)/(base(c)*base(d)))
                    assert val == ratio(a)*ratio(b)/(ratio(c)*ratio(d))
                    signed += float(q)*log(float(val))
                    abs_shift += float(q)*abs(log(float(val)))
                    pairs += 1
                return
            i = (seed+len(h)+sum((3+j*j)*u for j,u in enumerate(h))) % 3
            keep = 1<<i
            for value in (0,1):
                def emit(z):
                    return F(int(z==value)) if len(h) in (0,3) else F(4 if z==value else 1,5)
                next_p = {x:q*emit(x[i]) for x,q in p.items()}
                if sum(next_p.values())==0:
                    continue
                next_hyb = []
                for s in groups:
                    next_hyb.append({x:q*(emit(x[(s&(keep-1)).bit_count()]) if s & keep else F(1,2))
                                     for x,q in hybrid[s].items()})
                    if not s & keep:
                        for v,z in marg(next_p,s).items():
                            if z:
                                term = float(z)*log(float(2*z/ps[s][v]))
                                cumul[s] += term
                                if s==7-keep:
                                    budget += term
                step(next_p,h+(value,),next_hyb,relmax)
        step(p,(),p0,[0]*8)
        assert abs(final_p-1)<2e-14
        assert all(-1e-13<=k<=budget+1e-12 for k in kl)
        assert max(abs(x-y) for x,y in zip(kl,cumul))<2e-13
        assert all(t<=k+1e-13 for t,k in zip(tail,kl))
        assert abs(signed)<=budget+1e-13
        assert abs_shift<=4*(budget+(2*budget)**.5)+1e-13
    print("IQ2-6 exact interactive ratios",pairs,"positive leaves with input, nodes",n_nodes)

def masslog(p):
    mask = p>0
    out = np.zeros_like(p)
    out[mask]=np.log(p[mask])
    return out

def flag():
    rng = np.random.default_rng(31291)
    worst = 0.
    for _ in range(3200):
        p = rng.integers(0,24,size=(3,4,2,3,2)).astype(float)
        p *= rng.random(p.shape)<rng.uniform(.09,1.)
        if not np.any(p):
            p[0]=1
        p /= p.sum()
        def m(s):
            return p.sum(tuple(i for i in range(5) if i not in s),keepdims=True)
        def l(*s):
            return masslog(m(s))
        def ent(s,a=()):
            return float((p*(l(*a)-l(*s,*a))).sum())
        # Order A B D C Z.
        t = l(0,1,2)+l(2)-l(0,2)-l(1,2)
        cap = ent([3])+ent([4],[0,3])+ent([4],[1,3])+1
        gap = (p*np.maximum(0,l(3,2)-l(4,3,2)-t)).sum()
        assert gap<=cap+1e-13
        cond = l(0,1,2,3,4)+l(2,3,4)-l(0,2,3,4)-l(1,2,3,4)
        logz = l(3,2)+l(0,2)-l(2)-l(0,2,3)-cond
        assert (p*np.exp(logz)).sum()<=1+2e-13
        worst=max(worst,gap/cap)
    print("IQ13 flag branches 3200, largest ratio %.7f"%worst)

def assign():
    counts=selected=0
    # Two-arc toy windows play the role of the four-arc gaps.
    for n in range(8,13):
        for a in product((-1,1),repeat=n):
            if abs(sum(a))==n: continue
            lengths = [next(k for k in range(1,n+1) if a[(s+k)%n]!=a[s])
                       for s in range(n) if a[s]!=a[s-1]]
            for r in {1,2,n//3}:
                count=0
                for j in range(n):
                    def good(s,e):
                        return all(a[(j+t)%n]==a[j] for t in range(s,e))
                    left,right = good(-r-1,1),good(-1,r+1)
                    count += int(left or right)
                    if left and right:
                        assert good(-r-1,r+1)
                        selected+=1
                test=sum(2*max(0,d-r-1)-max(0,d-2*r-1) for d in lengths)
                assert count==test
                counts+=1
    print("IQ27 cyclic union counts",counts,"shared hits",selected)

def wall():
    rng=np.random.default_rng(448291)
    cases=0
    for dim in range(2,7):
        for _ in range(100):
            a=rng.uniform(.1,1,size=(dim,dim))
            k=a@a.T
            k/=np.linalg.eigvalsh(k)[-1]
            t=int(rng.integers(8,19))
            s=int(rng.integers(0,t-7))
            N=t+s+8
            take=rng.integers(0,3,size=k.shape)
            take=np.triu(take)+np.triu(take,1).T
            g=np.linalg.matrix_power(k,4)-sum(np.linalg.matrix_power(k*(take==i),4) for i in range(3))
            if np.min(g)<1e-12: continue
            g=(g+g.T)/2
            U=np.linalg.matrix_power(k,s)
            V=np.linalg.matrix_power(k,t)
            Z=np.trace(np.linalg.matrix_power(k,N))
            b=np.linalg.norm(g,axis=0)
            r=g/np.outer(b,b)
            test=g*r
            assert abs(np.linalg.norm(test,2)-1)<2e-12
            joint=np.einsum('ij,jk,kl,li->ijkl',U,g,V,g)/Z
            assert abs(np.sum(joint*r[None,:,:,None])-np.trace(U@test@V@g)/Z)<2e-13
            assert np.trace(U@test@V@g)/Z<=np.linalg.norm(g)/Z**.5+2e-12
            # Non-product subsampling of a complete boundary table.
            chosen=joint*rng.random(joint.shape)**2
            p=chosen.sum()
            q=chosen.reshape(dim**2,dim**2)/p
            u=np.outer(q.sum(axis=1),q.sum(axis=0))
            delta=np.sum(np.abs(q-u))/2
            res=masslog(q)-masslog(u)
            assert (q*res).sum()<=6*max(0,log(np.linalg.norm(g)))-3*log(p)+1e-11
            m=(U*np.outer(b,b)).ravel()
            n=(V*np.outer(b,b)).ravel()
            M=m.sum()*n.sum()*r.max()**2/(Z*p)
            assert (q*np.abs(res)).sum()<=delta*(2+log(M)-2*log(delta))+2e-11
            cases+=1
    assert cases>380
    print("IQ36-40 finite failed bridges",cases)

def cutprice():
    rng=np.random.default_rng(528291)
    count=0
    for _ in range(90):
        size=int(rng.integers(3,10))
        w=rng.integers(1,33,size=size)
        y=np.sort(rng.integers(1,300,size=size))
        h=int(rng.integers(1,160))
        phi_1=np.maximum(y-h,0)
        prop=np.array([y,phi_1,2*phi_1-np.maximum(y-2*h,0)])
        assert (np.diff(prop)>=0).all()
        # Integer budgets and fractional reporting. Descending length is
        # optimal for all three objectives even if bits are split.
        cap=int(rng.integers(1,w.sum()+1))
        x=np.minimum(w,np.maximum(0,cap-(np.cumsum(w[::-1])[::-1]-w)))
        best=prop@x
        assert int(sum(x))==cap
        t=np.flatnonzero(x>0)[0]
        assert np.array_equal(cap*prop[:,t]+np.maximum(0,prop-prop[:,t:t+1])@w,best)
        for mask in product((0,1),repeat=size):
            tot=w*np.array(mask)
            if sum(tot)>cap: continue
            for i in range(size):
                if mask[i]: continue
                cand=tot.copy()
                cand[i]=min(w[i],cap-sum(tot))
                assert np.all(prop@cand<=best)
                count+=1
    assert .1866*(1-log(.1866))<.5<.1867*(1-log(.1867))
    for h in (log(2),.33,1.95):
        for cut in (0.,.43,1.2,3.):
            def f(h): return exp(-max(cut,h))*(1+max(0,cut-h))
            for a in (1/32,1/128,1/1024):
                u=exp(-a)
                l=np.arange(1,ceil(42/a))
                weight=(1-u)*np.exp(-(l-1)*a)*(l*a>=cut)
                y=l*a
                p=np.maximum(0,y-h)
                got=np.array([y,p,2*p-np.maximum(0,y-2*h)])@weight
                assert np.max(np.abs(got-[f(0),f(h),2*f(h)-f(2*h)]))<2.1*a
    print("IQ24-33 exact simultaneous vertices",count,"geometric sums 36")

def parity():
    for k in (2,3,7,11):
        # A common component and two independent local masks.
        a,b=np.indices((k,k))
        mass=np.full((k,k),1/k**2)
        only=((a+b)%k)
        p=np.eye(k)[only]/k**2
        val=masslog(p)+masslog(p.sum((0,1),keepdims=True))-masslog(p.sum(0,keepdims=True))-masslog(p.sum(1,keepdims=True))
        assert abs(np.sum(p*val)-log(k))<2e-14 and abs(mass.sum()-1)<2e-14
    print("independent masks, compressed conditioning adds log k, four cases")

if __name__=='__main__':
    protocol()
    flag()
    assign()
    wall()
    cutprice()
    parity()
