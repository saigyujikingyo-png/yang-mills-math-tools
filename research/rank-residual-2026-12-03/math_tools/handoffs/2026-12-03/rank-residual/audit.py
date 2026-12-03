"""Exact scalar controls and independent variational and odd-reflection checks."""
import json
from fractions import Fraction as F
from math import comb
import numpy as np
def trace_norm4(A):
    return float(np.sum(np.linalg.svd(A,compute_uv=False)**(4/3))**3)
def h2(x):return (x.conj()*x).real.sum()

def exact():
    trials=0
    for i in range(1,17):
        for j in range(1,18):
            p=F(i,i+j);v=[F(1,i+j),F(j+2,2*j+1)]
            mass=p*v[0]+(1-p)*v[1]
            assert 0<mass<=1
            Z=[(1-x)/(1+x) for x in v]
            z=p*Z[0]+(1-p)*Z[1]
            assert z>=(1-mass)/(1+mass)>=0
            assert (1-z)**2<=mass
            for d in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
                for u in (F(0),F(1,5),F(9,10),F(1)):
                    assert (u-d)**2==d*(1-u)**2+(1-d)*u*u-d*(1-d)
            for a in (F(0),F(1,3),F(1)):
                m=[a*x+(1-a)*z for x in Z]
                cost=p*m[0]**2+(1-p)*m[1]**2
                assert cost>=z*z and cost-z*z==a*a*p*(1-p)*(Z[0]-Z[1])**2
                trials+=1
    # Conditional anti-correlation can underpay even when both marginal laws are right.
    assert F(0)*F(1)<F(1,2)**2
    # Same-multiplier ceiling counterexample, integrated true counts.
    p=(F(2,3),F(1,3));Q=2;M=3
    cuts=sorted({F(0),*p,*(x*Q for x in p)})
    L=sum((b-a)*min(sum(x>=b for x in p),F(sum(x*Q>=b for x in p),M))
          for a,b in zip(cuts,cuts[1:]))
    assert L==F(4,9)>F(1,3)
    # For a single transition and zero mode, direct determinant vanishes.
    cold=0
    for i in range(1,13):
        r=F(i,i+2)
        for n in range(3,12):
            def C(k):return r**k+r**(2*n-k)+F(2,7)
            for s in range(1,(n+1)//2):
                for a in range(s):
                    assert (C(2*s)-C(n))*(C(2*a)-C(n))==(C(s+a)-C(n+a-s))**2
                    cold+=1
        C6=[r**k+r**(6-k) for k in range(4)]
        a,b,c,d=C6
        assert F(7,8)*c-d>=(b-c)/24-a/2304-c/8
    return trials,cold

def check():
    rng=np.random.default_rng(20312644)
    witness=covers=spectator=odd=0
    for n in range(2,9):
        for rep in range(9):
            # Real positive kernel eigenbasis. Three independent symmetric source matrices.
            h=np.sort(rng.uniform(0,1,n));p=np.exp(-8*h);p/=p.sum()
            A=rng.normal(size=(3,n,n));A=(A+A.transpose(0,2,1))/2
            delta=h[:,None]-h[None,:]
            def W(v):return np.hstack([np.sqrt(p)[None,:]*np.exp(-v*delta/2)*a for a in A])
            F0=W(2)
            gamma=np.tile(p,3)
            V=F0/gamma[None,:]**.25;K=h2(V@V.T)
            mask=np.tile(delta<=.41,(1,3));D=mask*F0
            mass=h2(D);cost=trace_norm4(D*gamma**.25)
            assert mass**4<=K*cost+1e-8
            y=np.max(mask*gamma[None,:]**.5,axis=1)
            assert cost<=mass**2*(y@y)+1e-8
            # Exact supports need not commute. Compare to additive noncommuting cover.
            area=0.;D0=np.zeros_like(F0)
            for i in range(n):
                cols=np.arange(i,n*3,n);U=D[:,cols]
                uu,sv,vv=np.linalg.svd(U,full_matrices=False)
                rank=int(np.sum(sv>1e-10))
                proj=uu[:,:rank]@uu[:,:rank].T
                area+=p[i]*rank
                D0[:,cols]=proj@F0[:,cols]
            assert np.allclose(D0,D) and cost<=mass**2*area+1e-8
            covers+=1
            for q in (np.array([.3,.7]),np.array([.11,.23,.66]),np.ones(5)/5):
                new=np.kron(D,np.diag(np.sqrt(q)))
                beta=np.kron(gamma,q)
                assert np.isclose(trace_norm4(new*beta**.25),cost)
                assert np.isclose(h2(np.kron(V,np.diag(q**.25))@np.kron(V,np.diag(q**.25)).T),K)
                spectator+=1
            # Finite polynomial, including negative frequencies and signed time shifts.
            for degree,l in ((1,1),(3,1),(4,2),(5,3)):
                s=.09
                coeff=[(-1)**(k-l)*comb(degree,k)*comb(k-1,l-1) for k in range(l,degree+1)]
                filt=sum(a*W(2+2*s*k) for k,a in enumerate(coeff,l))
                z=np.exp(-s*delta)
                poly=sum(comb(degree,k)*z**k*(1-z)**(degree-k) for k in range(l,degree+1))
                assert np.allclose(filt,F0*np.tile(poly,(1,3)))
                assert np.min(poly)>=0 and h2(filt)<=2*h2(F0)+1e-8
                x=np.exp(-s*.41)
                kap=sum(comb(degree,k)*x**k*(1-x)**(degree-k) for k in range(l,degree+1))
                trial=.5*filt+.05*rng.normal(size=filt.shape)
                value=np.sum(F0*filt)
                assert value+1e-8>=kap*mass
                assert value<=np.sqrt(h2(F0)*h2(filt-trial))+(K*trace_norm4(trial*gamma**.25))**.25+1e-8
                witness+=1
            # Odd Gram in a generic mixed spectrum.
            def C(v):return h2(W(v))
            gram=np.array([[C(i+j)-C(4+i-j) for j in range(3)] for i in range(3)])
            assert np.linalg.eigvalsh(gram).min()>-1.e-9
            odd+=1
    return witness,covers,spectator,odd

def factor():
    rng=np.random.default_rng(406321)
    for rep in range(84):
        n=8;rank=1+rep%4;L=1+rep%6
        M=rng.uniform(size=(n,n))
        G=M@M.T+np.eye(n);G/=np.linalg.norm(G)
        eig,O=np.linalg.eigh(G);H=(O*np.sqrt(eig))@O.T
        J=G*G;rho=J.sum(1)
        u=rng.normal(size=(rank,n))+1j*rng.normal(size=(rank,n))
        v=rng.normal(size=(rank,L,n))+1j*rng.normal(size=(rank,L,n))
        D=np.hstack([(G*np.einsum('ay,ax->yx',u,v[:,i,:]))@H for i in range(L)])
        R=np.hstack([a[:,None]*G for a in u])
        W=np.vstack([np.hstack([b[:,None]*H for b in a])for a in v])
        U=((abs(u)**2)*rho).sum()
        S=(J*(abs(np.einsum('aky,bkx->abyx',v,v.conj()))**2).sum((0,1))).sum()
        V=(abs(v)**2*rho).sum()
        assert np.allclose(D,R@W) and np.isclose(h2(R),U)
        assert np.isclose(h2(W@W.conj().T),S)
        assert trace_norm4(D)<=U*U*S+1e-8 and S>=V**2/L-1e-9
    return 84
if __name__=='__main__':
    rows,sharp=exact()
    witness,covers,spectator,odd=check()
    print(json.dumps(dict(conditional_controls=rows,rank_rounding="4/9",sharp_odd=sharp,
        matrix_odd=odd,filters=witness,output_covers=covers,passive_tensors=spectator,
        complex_factorizations=factor()),indent=2))
