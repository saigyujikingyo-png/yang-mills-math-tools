"""Finite diagnostics for the ordered jump identity, entropy and energy bands."""
from itertools import product
import numpy as np
from math import exp, ceil, log
from scipy.linalg import expm

def adj(A):
    return A.T.conj()

def re(A):
    return (A+adj(A))/2

def norm(A):
    return np.linalg.norm(A,2)

def low(A):
    assert norm(A-adj(A))<=1e-9
    return np.linalg.eigvalsh(A)[0]

def laws(E,A,s,b,a,counter):
    T=adj
    H=np.diag(E)
    n=len(E)
    d=len(A)
    block=lambda B:np.block([[x@T(y)-T(y)@x for y in B] for x in B])
    Cp,Cm=block(A),block(list(map(T,A)))
    Q=sum(T(x)@x for x in A)
    R=sum(x@T(x) for x in A)
    def L(X):
        return sum(T(x)@X@x for x in A)-(Q@X+X@Q)*.5
    C=np.vstack(A)
    positive=sum(T(x@y-y@x)@(x@y-y@x)*.5 for x,y in product(A,repeat=2))
    assert norm(L(Q)-positive+T(C)@Cp@C)<1.e-9
    if norm(L(Q)-positive+T(C)@Cm@C)>1.e-6:
        counter[0]+=1
    k,l=norm(Cp),norm(Cm)
    k0=(1+2*ceil(b/a))*l/a
    assert low(L(Q)+k*Q)>-1.e-9
    assert low(k0*H-R)>-1.e-9
    # Exact frequency separation per jump assumed for h=b below.
    assert low(b*Q-L(H))>-1.e-9
    eye=np.eye(n)
    G=sum(np.kron(x.conj(),x) for x in A)-.5*(np.kron(Q.T,eye)+np.kron(eye,Q))
    tau=min(1/k,exp(-1-s*b)/(k0*b))
    p=np.exp(-3*E)
    p/=p.sum()
    rho0=np.diag(p)
    q0=np.trace(Q@rho0).real
    J=np.zeros((n*n+1,n*n+1),dtype=complex)
    J[:-1,:-1]=G
    J[-1,:-1]=Q.reshape(-1)
    def density(t):
        v=expm(t*J)@np.r_[rho0.reshape(-1,order='F'),0]
        return v[:-1].reshape((n,n),order='F'),v[-1].real
    S0=-p@np.log(p)
    r,J1=density(tau)
    P,V=np.linalg.eigh(r)
    assert abs(P.sum()-1)<1.e-10 and P[0]>0
    q=np.trace(Q@r).real
    z=np.trace(R@r).real
    Sp=-(P@np.log(P)-p@np.log(p))
    entropy_rate=-np.trace(L(V@np.diag(np.log(P))@adj(V))@r).real
    assert entropy_rate+1.e-9>=q*log(q/z)
    assert q>=q0*exp(-k*tau)-1e-10
    assert J1>=tau*q0*exp(-k*tau)-1e-10
    assert Sp+1e-10>=J1*log(J1/(k0*tau*(E@p+b*J1)))
    assert log(np.exp(-s*E).sum())+(s+1/b)*(E@p)>=S0+tau*q0/exp(1)-1.e-10
    counter[1]+=1

def cover():
    # [H,A] has entries x A on a band [1,2] but the order bound by 2Q fails.
    E=np.arange(3,dtype=float)
    A=np.zeros((3,3))
    A[2,:2]=1
    H=np.diag(E)
    v=np.array([1.,-.5,0])
    cost=lambda M:re(adj(M)@(H@M-M@H))
    assert v@cost(A)@v>2*v@adj(A)@A@v
    # A real periodic window has only modes 0 and +/-1. Every low section works.
    grid=2*np.pi*np.arange(19)/19
    for n in (1,2,3):
        damp=[]
        for t in grid:
            m=np.exp(1j*t*E)
            b=(A*m[:,None]*m.conj()[None,:])*(1+.8*np.cos(t))
            b[:,n:]=0
            b[n:,:]=0
            damp.append(b)
        assert low(sum(3*adj(B)@B-cost(B) for B in damp))>=-1e-10
    return v@cost(A)@v/(v@adj(A)@A@v)

def run():
    rng=np.random.default_rng(91301)
    counter=[0,0]
    for n,d in product(range(4,8),(2,3,5)):
        E=np.arange(n,dtype=float)
        for t in (0.3,1.,2.,3.2):
            A=[]
            for j in range(d):
                x=rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
                x*=((E[:,None]-E[None,:])==1+j%2)
                A.append(x/n)
            laws(E,A,t,2.,1.,counter)
    assert counter[0]==counter[1]
    print('jump rows',counter[1],'wrong transpose detected',counter[0],
          'naive vs true',2,cover())
if __name__=="__main__":
    run()
