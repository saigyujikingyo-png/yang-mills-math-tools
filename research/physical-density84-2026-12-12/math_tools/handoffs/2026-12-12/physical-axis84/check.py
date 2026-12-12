"""Finite checks for physical-axis84. Requires numpy, no network, no writes.

The actual finite Wilson examples use the faithful +/-1 representation of Z2
and the defining two-dimensional representation of the subgroup Q8 of SU(2).
Neither finite group has simple Lie algebra.  No extrapolation is made.
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from math import exp, log, isclose
import numpy as np


def z2_transfer(shape, beta):
    vertices = list(product(*(range(l) for l in shape)))
    dim = len(shape)
    ed = list(product(vertices, range(dim)))
    m = len(ed)
    def step(v, j):
        return tuple((u + (i == j)) % shape[i] for i, u in enumerate(v))
    # All 3 spatial directions and 3 electric directions. Positive Haar.
    links = np.asarray(list(product([-1., 1.], repeat=m)))
    gauges = np.array([[a[vertices.index(v)] * a[vertices.index(step(v, i))]
                        for v, i in ed] for a in product([-1., 1.], repeat=len(vertices))])
    mag = np.zeros(len(links))
    for v in vertices:
        for i, j in combinations(range(dim), 2):
            p = [(v, i), (step(v, i), j), (step(v, j), i), (v, j)]
            mag += 1 - np.prod(links[:, [ed.index(e) for e in p]], axis=1)
    t = sum(np.exp(-beta * (m - links @ (links * g).T)) for g in gauges) / len(gauges)
    t *= np.exp(-.5 * beta * (mag[:, None] + mag[None, :])) / len(links)
    assert np.max(abs(t-t.T)) < 2e-15
    labels = np.array([min(tuple(x*g) for g in gauges) for x in links])
    _, reps, inverse, counts = np.unique(labels, axis=0, return_index=True, return_inverse=True, return_counts=True)
    red = t[np.ix_(reps,reps)] * np.sqrt(np.outer(counts, counts))
    assert np.linalg.eigvalsh(t).min() > -1e-14
    assert np.linalg.eigvalsh(red).min() > 0
    for n in (1, 2, 4):
        assert isclose(np.trace(np.linalg.matrix_power(red,n)),
                       np.trace(np.linalg.matrix_power(t,n)), rel_tol=1e-12)
    return red


def q8():
    # 0,1,2,3 = 1,i,j,k. Add 4 for the negative.
    mult = np.empty((8,8), dtype=int)
    for i,j in product(range(8), repeat=2):
        a,b=i%4,j%4
        neg = (a == b and a != 0) or (a,b) in ((2,1),(3,2),(1,3))
        mult[i,j]=(a^b) + 4*((i//4)^(j//4)^neg)
    inv=np.array([np.flatnonzero(row == 0)[0] for row in mult])
    for i,j,k in product(range(8), repeat=3):
        assert mult[mult[i,j],k] == mult[i,mult[j,k]]
    return mult, inv


def q8_wilson(beta):
    # One spatial site with three independent loops; noncommuting magnetic
    # plaquettes are essential. A temporal link conjugates all three at once.
    m, inv = q8()
    v = np.array(list(product(range(8), repeat=3)))
    tr = np.array([1.,0.,0.,0.,-1.,0.,0.,0.])  # ReTr/2
    e = sum(1-tr[m[m[m[v[:,i],v[:,j]], inv[v[:,i]]],inv[v[:,j]]]]
            for i,j in combinations(range(3),2))
    assert e.min()==0 and e.max()==6
    gv = np.stack([m[m[s,v],inv[s]] for s in range(8)])
    # Average over gauge orbits using their actual Haar masses.
    label = (gv @ np.array([64,8,1])).min(0)
    _, reps, counts=np.unique(label, return_index=True, return_counts=True)
    assert len(reps)==176 and counts.sum()==512
    a=v[reps]
    wt=np.sqrt(np.outer(counts,counts))/512
    t = sum(np.exp(-beta * (1-tr[m[a[:,None,:],inv[g[reps][None,:,:]]]]).sum(2))
            for g in gv)/8
    t *= wt*np.exp(-.5*beta*(e[reps,None]+e[None,reps]))
    assert np.max(abs(t-t.T))<2e-15 and np.linalg.eigvalsh(t).min()>0
    # Independent all-link integral on the one-site four-torus.
    z=0.
    for u in product(range(8),repeat=4):
        cost=sum(1-tr[m[m[m[u[i],u[j]],inv[u[i]]],inv[u[j]]]]
                 for i,j in combinations(range(4),2))
        z+=exp(-beta*cost)
    assert isclose(z/(8**4),np.trace(t), rel_tol=2e-12)
    return t


def wilson_and_interpolation():
    rng = np.random.default_rng(841931)
    tries=0
    for beta in (.25,.8,1.25):
        z1=z2_transfer((1,1,1),beta)
        z2=z2_transfer((2,1,1),beta)
        # Interchanging time and a space axis on the same Haar action.
        assert isclose(np.trace(z1@z1),np.trace(z2),rel_tol=1e-12)
        for t in (z1,z2,q8_wilson(beta)):
            t=t/np.linalg.norm(t,ord=2)
            for p,q in ((8,4),(12,4),(10,6),(16,8)):
                a=np.linalg.matrix_power(t,1)
                wt = np.linalg.eigvalsh(a)
                lam = wt**q / np.sum(wt**q)
                entropy= -lam@np.log(lam)
                d=lam@(np.log(lam)-np.log(wt**p/(wt**p).sum()))
                assert d > -1e-10 and d <= p/q * entropy + 1e-10
                assert isclose(d,log(sum(wt**p))-log(sum(wt**q))+
                               (p/q-1)*(entropy-log(sum(wt**q))),abs_tol=1e-11)
                local=a*np.linalg.matrix_power(a,q-1)/(wt**q).sum()
                for strength in (0., .01, .2, 1., 3.):
                    f=rng.normal(0,strength,a.shape)
                    m=a*np.exp(f)
                    logmg=log(np.trace(np.linalg.matrix_power(m@m.T,p//2)))-log((wt**p).sum())
                    assert p*np.sum(local*f)-logmg <= d+1e-9
                    tries+=1
    return tries


def rectangular_holder():
    rng=np.random.default_rng(840211)
    count=0
    for beta in (.15,.52,1.):
        for t in [z2_transfer((2,1,1),beta),q8_wilson(beta)]:
            t=t/np.linalg.norm(t,ord=2)
            v=np.linalg.eigvalsh(t)
            S=lambda x:log(sum(v**x))
            for p,q in [(6,2),(8,4),(14,6)]:
                for strength in (.03,.4,1.2):
                    f=rng.normal(0,strength,t.shape)
                    a=t*np.exp(f)
                    lq=log(np.trace(np.linalg.matrix_power(a@t@a.T@t,q//2)))
                    lp=log(np.trace(np.linalg.matrix_power(a@a.T,p//2)))
                    upper=(q/p)*lp+(1-q/p)*S(q/(1-q/p))
                    assert lq<=upper+1e-10
                    assert lq-S(2*q)<=(q/p)*(lp-S(p))+S(q)+1e-10
                    rev=log(np.trace(np.linalg.matrix_power(a@a.T,q//2)))
                    assert lp/p <= rev/q+1e-10
                    count+=1
    return count


def explicit_extension():
    # A single link of the Z2 one-site spatial Wilson circle. All three
    # links are independent, every spatial plaquette is 1.
    # The weight ratio uses exp(-2 beta)=1/3 with Haar factors canceled.
    p,q = 8,4
    def z(n,r):
        return (1+r)**n + (1-r)**n
    def flip(n,r):
        return r*((1+r)**(n-1)-(1-r)**(n-1))/z(n,r)
    x=F(1,3)
    y=flip(q,x)
    l,r=F(0),x
    for _ in range(90):
        mid=(l+r)/2
        if flip(p,mid)<y: l=mid
        else: r=mid
    assert flip(p,l)<=y<=flip(p,r)
    s=float((l+r)/2); x=float(x)
    kl=p*float(y)*log(s/x)+log(z(p,x)/z(p,s))
    v=np.array([(1+x)**q,(1-x)**q])/z(q,x)
    w=np.array([(1+x)**p,(1-x)**p])/z(p,x)
    qkl=v@np.log(v/w)
    assert 0 < kl < qkl
    # The arc is one link step; enumerate actual laws to check each marginal.
    for i in range(p):
        m=np.zeros((2,2))
        for a in product(range(2),repeat=p):
            m[a[i],a[(i+1)%p]]+=s**sum(x0!=x1 for x0,x1 in zip(a,a[1:]+a[:1]))/z(p,s)
        assert np.max(abs(m-.5*np.array([[1-float(y),float(y)],[float(y),1-float(y)]])))<2e-14
    return 3*kl,3*qkl


def repeated_bridge():
    # Same Wilson action at every length.  The middle readout is the full
    # Gauss orbit B and Y consists of the two end orbits. At one site the
    # orbit is the original state. For a nontrivial orbit, joint raw Haar
    # law is uniform within each orbit, so the likelihood ratio is unchanged.
    R=262
    t=128
    k=R//4
    r=4*k
    q=t//2
    checks=0
    for beta in (1.5,2.,2.7):
        for a in [z2_transfer((1,1,1),beta),z2_transfer((2,1,1),beta)]:
            a=a/np.linalg.norm(a,ord=2)
            power=lambda n:np.linalg.matrix_power(a,n)
            Z=lambda n:np.trace(power(n))
            f2=power(2)
            def logf(n):
                marg=power(n).diagonal()/Z(n)
                return np.log(a[:,:,None]*a[None,:,:] /
                              (f2[:,None,:]*marg[None,:,None]))
            raw=a[:,:,None]*a[None,:,:]
            joint=raw*power(t-2)[:,None,:]/Z(t)
            assert isclose(joint.sum(),1,abs_tol=1e-13)
            cross=(joint*logf(R)).sum()
            info=(joint*logf(t)).sum()
            assert cross>=info-1e-10 and info>=-1e-10
            tilt=(raw*np.exp(logf(R))).sum(1)
            w=log(np.trace(np.linalg.matrix_power(tilt,k)@power(R-2*k))/Z(R))/k
            # Integrate out every readout before composing the k kernels.
            marg=power(R).diagonal()/Z(R)
            law=raw/f2[:,None,:]
            chi2=(((law-marg[None,:,None])**2)/marg[None,:,None]).sum(1)
            assert np.max(abs(tilt-f2*(1+chi2)))<1e-9
            assert w<=log(np.linalg.norm(tilt,ord=2))+log(Z(R-2*k)/Z(R))/k+1e-10
            for alpha in (.1,.25,.5):
                la=(law*np.exp(alpha*logf(R))).sum(1)
                assert np.min(la)>1-1e-10 and np.max(la-1-chi2)<1e-9
                aa=(raw*np.exp(alpha*logf(R))).sum(1)
                assert np.max(abs(aa-f2*la))<1e-9
                wa=log(np.trace(np.linalg.matrix_power(aa,k)@power(R-2*k))/Z(R))/k
                assert wa<=log(np.linalg.norm(aa,ord=2))+log(Z(R-2*k)/Z(R))/k+1e-10
            h=R//2
            ratio=(power(r-h)/power(h))*Z(R)/Z(r)
            G=log(Z(R)*Z(2*r-R)/Z(r)**2)
            assert abs(log(((power(h)**2/Z(R))*ratio**2).sum())-G)<1e-10
            v=np.linalg.eigvalsh(a)
            lam=v**t/Z(t)
            H=-lam@(t*np.log(v)-log(Z(t)))
            assert cross<=w+4/q*H+G/k+1e-10
            assert w>=-1e-10 and H<=2*info+1e-9
            checks+=1
    return checks


def weighted_swap_test():
    # Integrated swap and information recovery for unequal conditional laws.
    rng=np.random.default_rng(840731)
    def prob(a): return a/a.sum(-1,keepdims=True)
    def kl(a,b):return (a*np.log(a/b)).sum(-1)
    trials=0
    for _ in range(240):
        E,N=6,5
        p=prob(rng.lognormal(0,1,(E,N)))
        w=prob(rng.lognormal(0,1,E))
        q=prob(rng.lognormal(0,2,(E,N)))
        # Minimum pointwise charge sufficing for the pair swap.
        charge=np.maximum(np.log(q/q.mean(0)),0)
        # Use a common lower reference so every crossed ratio is controlled.
        charge=np.maximum(charge,np.log(q/q.min(0)))
        z=(q*np.exp(-charge)).sum(1)
        left=q[:,None,:]*np.exp(-charge[:,None,:])*z[None,:,None]
        assert np.all(left <= q[None,:,:]+1e-13)
        info=w@kl(p,w@p)
        assert info<=2*w@(kl(p,q)+(p*charge).sum(1))+1e-12
        # Hard screening variant M7 on a subset with exact cross multiplier.
        keep=rng.random((E,N))>.35
        keep[:,0]=True
        wt=prob(p*keep)
        z=(q*keep).sum(1)
        lhs=(q*keep)[:,None,:]*z[None,:,None]
        loss=max(0.,np.log((lhs/q[None,:,:]).max()))
        with np.errstate(divide='ignore',invalid='ignore'):
            kl0=lambda a,b: np.where(a>0,a*np.log(a/b),0.).sum(-1)
            info=w@kl0(wt,w@wt)
            assert info <= 2*w@kl0(wt,q)+loss+1e-12
        trials+=1
    return trials


def centre_projection():
    # SO(3) flat V4 edge configurations with nontrivial SU(2) obstruction.
    # Coordinates are represented by Q8 lifts and the quotient is mod 4.
    m,inv=q8()
    n,L=6,3
    rng=np.random.default_rng(841493)
    shape=(n,)*4
    g=rng.integers(0,8,size=shape)
    links=np.zeros(shape+(4,),dtype=int)
    for i in range(4):
        a=np.zeros(shape,dtype=int)
        if i<2:
            sl=[slice(None)]*4;sl[i]=-1
            a[tuple(sl)]=i+1
        links[...,i]=m[m[g,a],inv[np.roll(g,-1,axis=i)]]
    links^=4*rng.integers(0,2,size=links.shape)
    def obstruction(u):
        c={}
        for i,j in combinations(range(4),2):
            v=m[m[m[u[...,i],np.roll(u[...,j],-1,axis=i)],inv[np.roll(u[...,i],-1,axis=j)]],
                inv[u[...,j]]]
            assert np.all(v%4==0)
            c[(i,j)]=v//4
        for i,j,k in combinations(range(4),3):
            dc=np.zeros_like(c[(i,j)])
            for l,f in [(i,(j,k)),(j,(i,k)),(k,(i,j))]:
                dc ^= c[f]^np.roll(c[f],-1,axis=l)
            assert not dc.any()
        assert np.all(c[(0,1)].sum((0,1))%2==1)
        return c
    c=obstruction(links)
    nshift=0
    # Total projected face incidences of an arbitrary set of marked fine faces.
    marked={ij:rng.integers(0,2,size=shape) for ij in c}
    direct={i:rng.integers(0,2,size=shape) for i in range(4)}
    fcount=ecount=0
    for s in product(range(L),repeat=4):
        sl=tuple(slice(a,None,L) for a in s)
        u=np.zeros((n//L,)*4+(4,),dtype=int)
        for i in range(4):
            for t in range(L):
                u[...,i]=m[u[...,i],np.roll(links[...,i],-t,axis=i)[sl]]
                ecount+=int(np.roll(direct[i],-t,axis=i)[sl].sum())
        pc=obstruction(u)
        for (i,j),face in c.items():
            proj=sum(np.roll(face,(-a,-b),axis=(i,j))[sl] for a,b in product(range(L),repeat=2))
            assert not ((proj%2)^pc[(i,j)]).any()
            fcount+=sum(int(np.roll(marked[(i,j)],(-a,-b),axis=(i,j))[sl].sum())
                        for a,b in product(range(L),repeat=2))
        nshift+=1
    assert fcount==L**2*sum(int(x.sum()) for x in marked.values())
    assert ecount==L*sum(int(x.sum()) for x in direct.values())
    return nshift


def polymer_test():
    # Signed short and long activities. Direct exact coverage vs connected
    # long-label components including the obstruction of short labels.
    shorts=[(F(1,3),{0,9}, {0}),(F(-1,20),{0,12},{0}),
            (F(1,2),{1,10},{1}),(F(-1,40),{1,13},{1}),
            (F(1,2),{2,11},{2}),(F(1,6),{3,14},{3})]
    longs=[(F(1,1000),{0,10,20},{0}),(F(-1,2000),{1,11,21},{1}),
           (F(1,1300),{2,3,20},{2,3}),(F(-1,1800),{3,9,23},{3})]
    gas=F(0)
    for flags in product([0,1],repeat=len(shorts+longs)):
        val=F(1);cov=set();support=set()
        for yes,(w,s,i) in zip(flags,shorts+longs):
            if yes:
                if support&s:val=F(0)
                cov|=i;support|=s;val*=w
        if len(cov)==4:gas+=val
    g=[sum(w for w,s,k in shorts if i in k) for i in range(4)]
    def affected(j):
        w,s,k=longs[j]
        return k|set().union(*(kk for ww,ss,kk in shorts if s&ss))
    def adjacent(i,j):
        return bool(affected(i)&affected(j) or longs[i][1]&longs[j][1])
    total=F(0)
    for flags in product([0,1],repeat=len(longs)):
        rem={i for i,on in enumerate(flags) if on}; value=F(1)
        while rem:
            cc={rem.pop()}
            while True:
                add={x for x in rem if any(adjacent(x,y) for y in cc)}
                if not add:break
                cc|=add;rem-=add
            supp=set();inv=set()
            for j in cc:
                w,s,k=longs[j]
                if supp&s:value=F(0)
                supp|=s;inv|=k;value*=w
            for i in set().union(*(affected(j) for j in cc)):
                r=F(1) if i in inv else sum(w for w,s,k in shorts if i in k and not s&supp)
                value*=r/g[i]
        total+=value
    for v in g:total*=v
    assert gas==total and total>0
    return total


def reverse_spectrum():
    # Fixed logarithmic moments converge to zero while the shorter circle grows.
    for m in (10**4,10**6,10**8):
        y=log(m)**3
        assert -y+8*log(m)<-500
        assert m/5-y-log(2)>500


if __name__=='__main__':
    print("finite Wilson arc inequalities",wilson_and_interpolation())
    print("rectangular Holder bounds",rectangular_holder())
    print("one-step extension KL and thermal KL",explicit_extension())
    print("same-cut repeated bridge",repeated_bridge())
    print("weighted swaps",weighted_swap_test())
    print("nontrivial centre shifts",centre_projection())
    print("signed gas",polymer_test())
    reverse_spectrum()
    print("reverse spectrum verified")

