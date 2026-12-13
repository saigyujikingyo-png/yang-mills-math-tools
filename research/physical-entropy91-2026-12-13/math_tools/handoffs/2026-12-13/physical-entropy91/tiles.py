"""Checks for (83)-(88). All decimal comparisons here are diagnostic."""
import numpy as np
from itertools import product
from math import exp, log, sqrt

def thermal(H,R,s,d):
    E,U=np.linalg.eigh(H)
    E-=E[0]
    e=lambda t:(U*np.exp(-t*E))@U.conj().T
    Z=lambda t:np.exp(-t*E).sum()
    def polar(a):
        return e(a).reshape(d,-1,d,len(E)//d).transpose(0,2,1,3).reshape(d*d,-1)
    rho=polar(R-s)@polar(s).conj().T/Z(R)
    # C -> tr(rho C) on A(cell) x bar A(cell)
    J=log(Z(2*s))+log(Z(2*R-2*s))-2*log(Z(R))
    W=np.linalg.svd(rho,compute_uv=False).sum()
    assert abs(np.trace(rho)-1)<1.e-11
    return W,J,rho,e(R).reshape(d,-1,d,len(E)//d).trace(axis1=1,axis2=3)/Z(R)

def pauli(N,i,matrix):
    return np.kron(np.kron(np.eye(2**i),matrix),np.eye(2**(N-1-i)))
x=np.array([[0.,1.],[1.,0.]])
z=np.diag([1.,-1.])

def checks():
    table=[]
    rng=np.random.default_rng(8781)
    n=0
    for N in (2,4,8):
        X=sum(pauli(N,i,x) for i in range(N))
        Y=sum(pauli(N,i,z) for i in range(N))
        diagonal=np.array([sum(v[i]*v[i-1] for i in range(N))
                           for v in product((-1.,1.),repeat=N)])
        for k,(R,s) in product((0.,.65),((1.,.1),(1.,.35),(2.,1.))):
            # Independent gauge plaquettes in temporal continuum when k=0,
            # plaquette spins + ferromagnetic product interaction otherwise.
            H=-.61*X-.48*Y-k*np.diag(diagonal)
            for sites in (1,2):
                d=2**sites
                W,J,rho,w=thermal(H,R,s,d)
                delta=W-1
                assert N/sites*log(W) <= J/2 + 1.e-10
                if k==0: assert abs(N/sites*log(W)-J/2)<1.e-10
                if R==2: assert abs(delta)<1.e-10
                delta=max(0.,delta)
                table.append((k,J,W))
                for j in range(40):
                    A,O=(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
                         for _ in range(2))
                    O+=O.conj().T
                    O/=np.linalg.norm(O,2)
                    F=np.kron(A,O.conj())
                    p=lambda M:np.trace(rho@M)
                    v=lambda M:sqrt(max(0.,np.trace(w@M.conj().T@M).real))
                    lhs=abs(p(F)-np.conj(p(F.conj().T)))
                    rhs=sqrt(2*delta)*(v(A)+v(A.conj().T))+2*delta*np.linalg.norm(A,2)
                    assert lhs<rhs+1.e-10
                    n+=1
    k,J,W=table[-6]
    print(f"two-end cells {len(table)} polar rows {n} last interacting N=8 J={J:.9f} W={W:.9f}")
    assert W>1.001

if __name__=="__main__":
    checks()
