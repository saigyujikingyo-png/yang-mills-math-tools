"""Independent finite identities and controls. Floating examples are diagnostics."""
import json
import math
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import numpy as np
from budget import address, centre, costs, levels, tail, row

here=Path(__file__).resolve().parent
def close(a,b):
    if abs(a-b)>3e-11*(1+abs(a)+abs(b)):raise AssertionError((a,b))
def kl(p,q):
    return float(np.sum(p*(np.log(p)-np.log(q))))
def aggregate(a,idx):
    return np.bincount(idx,weights=a)
def cycle(K,k):
    # K is the actual positive half arc, not the full-step kernel.
    d=len(K)
    B=K@K
    m=np.trace(np.linalg.matrix_power(B,k))
    n=np.trace(B)
    ids=np.array(list(product(range(d),repeat=2*k)),dtype=int)
    p=np.prod(K[ids,np.roll(ids,-1,axis=1)],axis=1)/m
    q=np.prod(K[ids[:,::2],ids[:,1::2]]**2,axis=1)/n**k
    close(sum(p),1)
    close(sum(q),1)
    l=k*math.log(n)-math.log(m)
    close(l,kl(p,q))
    ix=ids[:,::2]@(d**np.arange(k))
    px,qx=aggregate(p,ix),aggregate(q,ix)
    a,b=ids[:,0],ids[:,2]
    A=B[a,b]/np.sqrt(np.diag(B)[a]*np.diag(B)[b])
    missing=-k*np.dot(p,np.log(A))
    close(l,kl(px,qx)+missing)
    assert missing>1e-9
    if k==2:
        pm=px.reshape(d,d).sum(axis=1)
        close(kl(px,qx),kl(px,np.outer(pm,pm).ravel())+2*kl(pm,np.diag(B)/n))
    return l,kl(q,p),float(missing)

def test_cycles():
    rng=np.random.default_rng(43793)
    margins=[]
    for d in (2,3):
        for _ in range(6):
            x=rng.uniform(.1,1,(d,d))
            K=x@x.T+np.diag(rng.uniform(.1,2,d))
            for k in [2,3,4]:
                margins.append(cycle(K,k))
    assert any(abs(a-b)>.01 for a,b,_ in margins)
    a=cycle(np.array([[4.,1.],[1.,2.]]),2)
    return dict(count=len(margins),example=[round(x,11) for x in a])

def test_tail():
    rng=np.random.default_rng(43931)
    max_kl=max_hel=max_mid=0.
    for _ in range(96):
        x=rng.normal(size=(2,4,5))
        p,q=np.exp(x)
        p/=p.sum()
        q/=q.sum()
        m=np.sqrt(p*q)
        y=-2*math.log(m.sum())
        m/=m.sum()
        pc,qc,mc=(z.sum(axis=1) for z in (p,q,m))
        coarse=-2*math.log(np.sqrt(pc*qc).sum())
        r=np.ptp(np.log(p/q),axis=1).max()
        B=r*r
        assert -1e-13<=kl(p,q)-kl(pc,qc)<=B/8+1e-13
        assert -1e-13<=y-coarse<=B/16+1e-13
        s=kl(mc,pc)+kl(mc,qc)
        close(s-coarse,2*kl(mc,np.sqrt(pc*qc)/np.sqrt(pc*qc).sum()))
        close(y,kl(m,p)+kl(m,q))
        assert -1e-13<=y-s<=B/4+1e-13
        max_kl=max(max_kl,(kl(p,q)-kl(pc,qc))/(B/8))
        max_hel=max(max_hel,(y-coarse)/(B/16))
        max_mid=max(max_mid,s-coarse)
    # Collapse both states into one cell. The loss nearly saturates both constants.
    h=.0004
    p=np.array([1+h,1-h])/2
    q=p[::-1]
    r=2*math.log((1+h)/(1-h))
    assert kl(p,q)>.9999*r*r/8
    assert -2*math.log(np.sqrt(p*q).sum())>.9999*r*r/16
    assert max_mid>1e-4
    return dict(rows=96,wrong_middle_gap_max=round(max_mid,10),
                kl_ratio=round(max_kl,9),affinity_ratio=round(max_hel,9))

def test_shape():
    n=0
    for L in range(12,68,2):
        for b in range(0,L//3+1):
            w=F(b,L)
            short=(F(1,2)-w)/(1-w)
            assert F(1,4)<=short<=F(1,2)
            assert (1-w)*(1-short)*F(4,3)==F(2,3)
            n+=1
        for b in range(0,L//2+1):
            w=F(b,L)
            assert (1-w)*((2-w)/(1-w)-1)/2==F(1,2)
            n+=1
    # Exact shifted AM-GM sum after exchange, rational spectra.
    paired=0
    for i,j,h,s in product(range(1,6),range(1,6),range(3,7),range(1,3)):
        x,y=F(i,6),F(j,6)
        assert x**(h-s)*y**(h+s)+x**(h+s)*y**(h-s)-2*(x*y)**h==(x*y)**(h-s)*(x**s-y**s)**2
        paired+=1
    for l in range(1,11):
        for a,b,c,d in product(range(-1,2),repeat=4):
            assert (4*a-b)*F(1,3)-(2*a-c)*F(2,3)-(3*b-d)*F(1,6)==F(4*c+d-5*b,6)
            tau=F(l,20)
            # log-sum-exp need not be evaluated. Use all single-knot convex extremals.
            z=F(3*a+2*b+c+2*d+9,6)
            f=lambda s:max(F(0),s-z)
            psi=f(tau)-f(1)+(1-tau)*(f(3)-f(1))/2
            assert 0<=(4*f(F(1,2))+f(3)-5*f(1))/6<=psi/(3*(1-tau))
            assert f(tau)+f(2-tau)-2*f(1)<=psi
    return dict(schatten=n,paired=paired,convex=810)

def test_bits():
    prob_rows=0
    for a in range(1,12):
        for b in range(1,12):
            x,y=F(a,12),F(b,12)
            for J in (1,4,12,51):
                # exact finite expectations. Difference between caps J and 2J
                # must fit the one-sided geometric bound.
                for z in (x,y):
                    rem=sum((1-z)**i/i for i in range(J+1,2*J+1))
                    assert 0<=rem<=tail(z,J)
                prob_rows+=1
    p=iter([1,0])
    q=iter([1,1,0])
    close(row(0,lambda:next(p),lambda:next(q),4),.5)
    for v in product(range(-2,3),repeat=4):
        if not any(v):continue
        y=address(v,5)
        assert len(y)==18 and address(tuple(5*t for t in v),5)==y
        assert y[:12]==address(v,3)
    demo=[]
    for N in (16,64,256,1024):
        for tree in (True,False):
            b=F(2510363,10**6)
            j,z=levels(N,b,F(1,1000),tree)
            assert max(v for k,v in costs(N,b,j-1,tree).items() if not k.startswith('bits'))>F(1,1000)
            demo.append([N,tree,j,z['bits_positive'],*[float(f'{float(z[k]):.10g}') for k in
                         ('W_plus','W_minus','D_log_projected_plus','D_log_middle_plus')]])
    return dict(geometric=prob_rows,addresses=624,levels=demo)

def test_centre():
    checked=0
    for b in [F(i,16) for i in range(1,16)]:
        for k in (2,3,4):
            for n in (2,4,6):
                G=2*b**(n*k//2)/(1+b**(n*k))
                R=(1-b**(n*k))/(1+b**(n*k))
                assert G**2+R**2==1
                close(centre(k,float(G),1.),math.log(float((1+b**n)**k/(1+b**(n*k)))))
                checked+=1
    # Simultaneous inversion in two state pairs, with observables odd on the first endpoint.
    rng=np.random.default_rng(183)
    j=np.array([1,0,3,2])
    for trial in range(60):
        x=rng.uniform(.1,2,(4,4))
        R=x@x.T+np.eye(4)
        T=R+R[j][:,j]
        k=2+trial%3
        n=2+2*(trial%2)
        U=np.linalg.matrix_power(T,k*n//2)
        p=U*U/np.sum(U*U)
        g=rng.normal(size=(4,4))
        g-=g[j]
        z=np.sum(g*p)
        v=np.sum(g*g*p)
        l=k*math.log(np.trace(np.linalg.matrix_power(T,n)))-math.log(np.sum(U*U))
        assert centre(k,z,v)<=l+1e-11
    return dict(sharp=checked,commuting=60)

def archive():
    f=here.parent/'circle-pins'/'frames.csv'
    a=np.loadtxt(f,delimiter=',').reshape(5,16,96,9)
    result=[]
    for l in (4,6,8):
        g=a[l-4,:,:,4:6].mean(axis=1)
        x,y=g.mean(axis=0)
        s=g[:,0].std(ddof=1)/4
        def stat(pts):
            p,q=pts.mean(axis=0)
            return centre(2,p,q)
        v=stat(g)
        j=[stat(np.delete(g,i,axis=0)) for i in range(len(g))]
        result.append(dict(L=l,n=l//2,mean=x,chain_SE=s,second=y,
                      entropy_substitution=v,purity_substitution=math.exp(-v),
                      leave_one_min=min(j),leave_one_max=max(j)))
    return [{k:round(v,12) for k,v in d.items()} for d in result]

if __name__=='__main__':
    print(json.dumps(dict(shape=test_shape(),cycles=test_cycles(),tails=test_tail(),
            bits=test_bits(),centre=test_centre(),archive=archive()),indent=2))
