"""Finite checks for the ordinary loop, twisted seam and compression in S1–S22."""
from itertools import product
from math import exp, log, sqrt
import numpy as np

def validate():
    gen=np.random.default_rng(121225)
    ncase=routes=negative=0
    for N in [4,6,8]:
        # The simultaneous exchange swaps consecutive pairs.
        perm=np.arange(N)^1
        U=np.eye(N)[perm]
        signs=[np.eye(N)[:,::2]*(2**-.5) + sign*np.eye(N)[:,1::2]*(2**-.5)
               for sign in (1,-1)]
        for _ in range(4):
            M=gen.uniform(.02,1,(N,N))
            M=(M+M.T)/2
            M=.5*(M+M[np.ix_(perm,perm)])+N*np.eye(N)
            M/=np.linalg.eigvalsh(M)[-1]
            assert np.min(M)>0
            assert np.ptp(np.linalg.eigh(M)[1][:,-1])>1e-6
            for n in (2,4,6):
                eq=np.linalg.matrix_power(M,n)
                Z=np.trace(eq)
                X=Z*Z/np.trace(eq@eq)
                h=np.sqrt(np.diag(eq)/X)
                R=2-2*eq[np.arange(N),perm]/np.diag(eq)
                P=np.linalg.matrix_power(M,n//2)**2/np.diag(eq)[:,None]
                assert np.allclose(R, np.sum((np.sqrt(P)-np.sqrt(P[:,perm]))**2,axis=1))
                assert np.max(abs(R-R[perm]))<1e-11
                R=(R+R[perm])/2  # Preserve ties within each orbit at the median.
                cut=np.median(R)
                good=R>cut
                assert np.any(good) and not np.all(good) and np.array_equal(good,good[perm])
                M0=M*good[None,:]*good[:,None]
                eq0=np.linalg.matrix_power(M0,n)
                def odd(K):
                    return np.trace(signs[1].T@K@signs[1])
                assert -1e-12<odd(eq0)<=odd(eq)+1e-12
                assert abs((np.trace(eq)-np.trace(eq@U))-
                    (np.trace(eq0)-np.trace(eq0@U))-2*(odd(eq)-odd(eq0)))<1e-11
                assert np.trace(eq0)>=odd(eq0)-1e-14
                for sign,cols in enumerate(signs):
                    w,V=np.linalg.eigh(cols.T@M@cols)
                    V=cols@V
                    for val,u in zip(w,V.T):
                        eps=sqrt(X*cut/(4*val**n))
                        v=np.sign(u)*np.maximum(abs(u)-eps*h,0.)
                        def energy(x):
                            return sqrt(max(0,x@(np.eye(N)-M)@x))
                        assert energy(v)<=energy(u)+eps*energy(h)+1e-12
                        if sign:
                            assert np.linalg.norm(v[~good])<1e-12
                            if v@v>1e-13:
                                v=v/np.linalg.norm(v)
                                assert odd(eq0)+1e-11>=v@eq0@v>=(v@M0@v)**n-1e-11
                        ncase+=1
                F=gen.normal(size=N)
                q=gen.uniform(.01,1,N)
                q/=q.sum()
                eig,Q=np.linalg.eigh(M)
                G=M*np.exp(F/n)[None,:]
                lhs=log(np.trace(np.linalg.matrix_power(G,n))/Z)
                rhs=(Q**2@q)@F-q@np.log(q*Z/eig**n)
                assert lhs>=rhs-1e-11
                assert lhs>=log(np.sum(eig**n*np.exp((Q**2).T@F))/Z)-1e-11
                if N**n>50000: continue
                # Direct sum, including trajectories that straddle the boundary.
                paths=np.array(list(product(range(N), repeat=n)))
                raw=np.prod(M[paths[:,:-1],paths[:,1:]],axis=1)
                allowed=np.all(good[paths],axis=1)
                for T in (np.arange(N),perm):
                    weights=raw*M[paths[:,-1],T[paths[:,0]]]
                    assert abs(np.sum(weights)-np.trace(eq[:,T]))<1e-11
                    assert abs(np.sum(weights[allowed])-np.trace(eq0[:,T]))<1e-11
                    routes+=len(weights)
                negative+=np.sum(M[paths[:,-1],paths[:,0]]<M[paths[:,-1],perm[paths[:,0]]])
    assert negative>0
    print('S2–S20',ncase,'eigendirections,',routes,'direct closed paths,',negative,
          'negative pathwise seam differences')

def satellite():
    for m in [7,16,81,1024,25000]:
        kappa=1.3
        delta=m**-2
        z=1+m*exp(-delta)+exp(-delta-kappa)
        x=z*z/(1+m*exp(-2*delta)+exp(-2*delta-2*kappa))
        odd=exp(-delta-kappa)
        p=exp(-delta)+2*(1-exp(-delta))/(m+2)
        assert 4*odd/(p+odd)*x>log(x)**(-2/3)
        for n in [2,6,16,64,512,4096]:
            u=exp(-delta/n)+2*(1-exp(-delta/n))/(m+2)
            v=exp(-(delta+kappa)/n)
            T=np.array([[u+v,u-v],[u-v,u+v]])/2
            E=np.linalg.matrix_power(T,n)
            assert abs(np.trace(E)-(u**n+odd))<4e-12
            assert abs(np.trace(E)-np.trace(E[:,::-1])-2*odd)<4e-12
            assert np.trace(E)/z>odd/z
            if m>=1024:
                assert abs(np.trace(E)*x/z-1-exp(-kappa))<.002
    print('S21–S22 30 positive semigroup checks')

if __name__=='__main__':
    validate()
    satellite()
