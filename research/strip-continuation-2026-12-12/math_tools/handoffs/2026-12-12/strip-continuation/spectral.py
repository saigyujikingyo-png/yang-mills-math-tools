"""Finite-window flows, path entropy and two sharply different position tables."""
from math import log,exp,sqrt
import numpy as np

def divergence(p,q):
    mask=p>0
    return float(np.sum(p[mask]*np.log(p[mask]/q[mask])))

def network(n,seed):
    gen=np.random.default_rng(seed)
    k=3
    R=8.
    w=.5
    L=R-2*w
    alpha=L/R
    e=np.linspace(0.,1.,n)**1.2
    eig=lambda t:np.exp(-t*e)
    S=lambda t:log(sum(eig(t)))
    nu=eig(R)/sum(eig(R))
    sig=e[:,None]-e[None,:]
    omega=sig.T
    mask=(omega>1e-6)
    def kernel(m):
        # B=K_{w/2} U K_{w/2} with U orthogonal in this spectral basis.
        f=np.zeros_like(mask,dtype=float)
        for _ in range(m):
            U=np.linalg.qr(gen.normal(size=(n,n)))[0]
            B=eig(w/2)[:,None]*U*eig(w/2)[None,:]
            assert np.sum(np.linalg.svd(B,compute_uv=False)**(R/w))<=np.exp(S(R))+1e-13
            f+=B.T**2*eig(L)[:,None]/np.exp(S(R))*mask
        return f
    m=4
    K=kernel(m)
    kg=K*np.exp(-L*omega)
    q=K.sum()
    N=K.sum(axis=1)/nu
    D=kg.sum(axis=0)/nu
    assert nu@N**2 <=m*m
    amin=omega[mask].min()
    ii,jj=np.nonzero(mask)
    Hmax=0.
    for t in [1.125,2.,3.25,6.,7.9,8.5,13.]:
        s=R-t
        vt=eig(t)/sum(eig(t))
        F=np.sqrt(vt/nu)
        H2=nu@((F-1)**2)
        W=np.exp(-s*omega/2)
        assert np.max(abs(F[:,None]-W*F[None,:]))<1e-12
        rhs=(1-exp(-abs(s)*amin/2))*(q/m)**(1/(2*alpha))/(1+exp(min(t,R)/2))
        assert H2+1e-13>=rhs**2
        if s>0:
            assert H2<=S(t)+S(2*R-t)-2*S(R)+1e-13
            T=np.sum(K*D[None,:])
            assert H2+1e-13>=(1-exp(-s*amin/2))**2*q*q/(m*m+exp(max(0,t-2*w))*T)
        mat=np.zeros((n,len(ii)))
        mat[ii,np.arange(len(ii))]=1
        mat[jj,np.arange(len(ii))]=-W[ii,jj]
        mat/=np.sqrt(nu[:,None])
        sol=np.linalg.lstsq(mat,np.sqrt(nu),rcond=None)[0]
        pr=float(np.linalg.norm(mat@sol)**2)
        target=1-(1-H2/2)**2
        Hmax=max(Hmax,abs(pr-target))
        assert abs(pr-target)<2e-12
    variance=nu@(e-nu@e)**2
    assert sqrt(variance)>=amin*(q/m)**(1/(2*alpha))/(1+exp(R/2))
    # New table at each level. Project the real path onto surviving vertices.
    tables=[kernel(m) for _ in range(k)]
    arr=np.transpose(np.array(np.triu_indices(n,1)))
    edges=[(int(i),int(j)) for i,j in arr]
    paths=[(i,) for i in range(n-k)]
    for u in range(k):
        paths=[p+(j,) for p in paths for i,j in edges if i==p[-1]]
    paths=np.array(paths)
    # Biased proposal. Deliberately non-Markovian endpoint filter.
    pm=gen.random(len(paths))+.03
    pm/=pm.sum()
    p0=np.bincount(paths[:,0],weights=pm,minlength=n)
    pk=np.bincount(paths[:,-1],weights=pm,minlength=n)
    fwd=p0[paths[:,0]].copy()
    rev=pk[paths[:,-1]].copy()
    gains=np.zeros_like(pm)
    for l,A in enumerate(tables):
        B=A*np.exp(-L*omega)
        i,j=paths[:,l],paths[:,l+1]
        N=A.sum(axis=1)/nu
        D=B.sum(axis=0)/nu
        fwd*=A[i,j]/(nu[i]*N[i])
        rev*=B[i,j]/(nu[j]*D[j])
        gains+=np.log(N[i]/D[j])
    c0,cf=divergence(p0,nu),divergence(pm,fwd)
    cr=divergence(pm,rev)
    for t in [1.,3.,6.5]:
        rt=eig(t)/sum(eig(t))
        rn=eig(2*R-t)/sum(eig(2*R-t))
        price=pm@(gains-(t-2*w)*(e[paths[:,-1]]-e[paths[:,0]]))-2*c0-cf
        extra=cr+divergence(p0,rn)+divergence(pk,rt)
        j=S(t)+S(2*R-t)-2*S(R)
        assert price<=j+1e-11 and abs(price+extra-j)<1e-11
    return len(pm),Hmax

def tables():
    from math import lgamma,log1p
    goods,bads=[],[]
    for R in (8,16,32,64,128):
        M=R**3
        g=1.
        t=log(R)
        k=max(1,int(.4*M*exp(-t*g)))
        Z=lambda s:log1p(exp(-g*s))
        J=M*(Z(t)+Z(2*R-t)-2*Z(R))
        lo=lgamma(M+1)-lgamma(k+1)-lgamma(M-k+1)-g*t*k-2*M*Z(R)
        assert 0<lo<J+1e-7
        goods.append([R,k,lo,J])
        # The varying tiny-bit part is bounded analytically by M R^2 exp(-2R^2)/4.
        Jbad=Z(t)+Z(2*R-t)-2*Z(R)
        upper=2*exp(-g*t)+M*R**2*exp(-2*R**2)/4
        assert Jbad<=upper
        bads.append([R,Jbad,upper])
    return goods,bads

def verify():
    trials=[network(n,s) for n in [5,6,7,8,9,10] for s in range(6)]
    good,bad=tables()
    return dict(spectral_tests=7*len(trials),path_identities=3*len(trials),
                path_count=sum(a for a,b in trials),flow_error=max(b for a,b in trials),
                independent_positions=good,one_shared_excitation=bad)
