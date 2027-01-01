"""Checks for differences of three circles and degeneracy controls."""
import numpy as np
from math import exp, log

def pv(a):
    return np.maximum(np.diff(a),0).sum()

def compare(A):
    r=A[:-1]-A[1:]/8
    assert min(r)>-1e-10
    assert pv(r)<=pv(A)+(pv(A)+A[0])/8+1e-10
    assert pv(A)<=8/7*(pv(r)+A[-1])+1e-10
    return r

def main():
    rng=np.random.default_rng(32)
    x,g=np.polynomial.legendre.leggauss(64)
    for i in range(40):
        E=np.r_[0,0,np.repeat(rng.uniform(.001,1.,18),2)]
        s=2.**np.arange(2,11)
        w=(s[-3]/s[:-2])**3
        F=np.log(np.exp(-np.outer(s,E)).sum(axis=1))
        f=F+.017*s+.51
        A=(2*F[:-2]-F[1:-1])/w
        R=compare(A)*w[:-1]
        assert np.allclose(R,(2*f[:-2]-3*f[1:-1]+f[2:])[:-1],atol=1e-9)
        for u,r in zip(s[:-3],R):
            p=np.exp(-u*E); p/=p.sum()
            assert abs(r-log(np.sum(p**4)/np.sum(p**2)**3))<1e-9
            total=0.
            for a,b,weight in [(u,2*u,lambda v:2*(v-u)),(2*u,4*u,lambda v:4*u-v)]:
                v=(b-a)/2*x+(a+b)/2
                M=np.exp(-np.outer(v,E))
                M/=M.sum(axis=1)[:,None]
                total+=(b-a)/2 * (g@(weight(v)*(M@(E**2)-(M@E)**2)))
            assert abs(r-total)<1e-8
    for M in [5,10,15,20]:
        D=2**M
        F=np.log1p((D-1)*np.exp(-2.**(np.arange(M+2)-M)/D))
        A=(2*F[:-1]-F[1:])/8.**(M-np.arange(M+1))
        assert compare(A).max()<=24/D and A[-1]>=log(D)-4/D and A[0]<1
        # Moving window. Smooth normalized bump in (1,2).
        eta=np.exp(-1/(1-x*x))
        eta*=g/(g@eta)
        assert abs(1-eta@np.exp(1j*(1.5+x/2)/D))<=2/D
    v=np.ones(2)/np.sqrt(2)
    P=np.outer(v,v)
    assert min(np.diag(P))>.49 and np.linalg.matrix_rank(P)==1
    for m in [1,2,9]:
        a=np.kron(np.eye(m),np.diag([1.,-1.,1.]))
        assert np.trace(a)==m and np.trace(a)/len(a)==1/3
    print("AR: 40 spectra, 240 variance integrals, 4 near-degenerate families, blind probe and copies.")
if __name__=="__main__":
    main()
