"""RC: finite matrix and Gaussian controls. The spin toy is not Wilson data."""
from fractions import Fraction as Q
from math import factorial
import numpy as np


def thresholds():
    def exp_hi(x):
        base = sum(x**k/factorial(k) for k in range(12))
        return base+x**12/factorial(12)/(1-x/13)
    assert ((exp_hi(Q(1,2))-1)*2)**2 < Q("1.69")
    assert 1-(exp_hi(Q(".19"))-1)**2/2 > Q(".978")
    assert 1-(exp_hi(Q(".13"))-1)**2/2 > Q(".99")
    assert 1-Q(".023")+Q(".023")**2/2 < Q(".978")


def matrices():
    rng = np.random.default_rng(5901)
    count = 0
    for h in (4,6,8,10):
        for n in (2,3,5,7):
            for _ in range(5):
                d = rng.uniform(1e-5,.2,size=(n,n+2))
                d[:,:n] += np.diag(rng.uniform(.7,1.1,size=n))
                p = d@d.T
                power = lambda i: np.linalg.matrix_power(p,i)
                K = d.T@power(h//2-1)@d
                eig = np.linalg.eigvalsh(p)**(h//2)
                eig /= eig.sum()
                r = eig@eig
                P = np.sum(eig**4)/r**2
                assert P>=1-.5*(1/r-1)**2-1e-12
                assert abs(np.trace(np.linalg.matrix_power(K,4))/np.trace(K@K)**2-P)<1e-11
                law = K*K/np.sum(K*K)
                marg = law.sum(axis=0)
                I = np.sum(law*np.log(law/np.outer(marg,marg)))
                assert -np.log(P)-1e-11 <= 2*I <= -2*np.log(r)+1e-11
                # Fresh WT record, conditionally independent given the source pair.
                source = power(h//2)**2/np.trace(power(h))
                joint = d*(power(h-1)@d)
                q = joint/joint.sum(axis=1)[:,None]
                record = np.sqrt(q.T@source@q)
                assert np.sum((record@record.T)**2) >= P-1e-11
                count += 1
    return count


def spin(beta,h):
    x = np.array([-1.,1.])
    T = np.exp(beta*np.outer(x,x))*np.outer([.83,1],[.83,1])
    b = np.linalg.matrix_power(T,h//2-1)
    pri = np.zeros((3,3))
    for i,k,j,l in np.ndindex(2,2,2,2):
        pri[i+k,j+l] += T[i,k]*b[k,j]*T[j,l]*b[l,i]
    pri /= pri.sum()
    nodes, weights = np.polynomial.hermite_e.hermegauss(80)
    weights /= weights.sum()
    w = np.outer(weights,weights)
    y = np.array([-2.,0.,2.])

    def lik(u):
        return np.exp(np.sqrt(u)*np.outer(nodes,y)-u*y*y/2)

    def cell(s,t):
        u,v = lik(s),lik(t)
        p = u@pri@v.T
        cov = ((u*y)@pri@(v*y).T)/p-((u*y)@pri@v.T)*(u@pri@(v*y).T)/(p*p)
        return np.sum(w*p*cov**2)

    u = lik(beta)
    law = u@pri@u.T
    marg = u@pri.sum(axis=0)
    observed = 2*np.sum(w*law*np.log(law/np.outer(marg,marg)))
    root = np.sqrt(w*law)
    purity = np.sum((root@root.T)**2)
    kernel = np.linalg.matrix_power(T,h)
    assert abs(purity-np.trace(kernel@kernel)/np.trace(kernel)**2)<2e-10
    z,a = np.polynomial.legendre.leggauss(12)
    grid = (1+z)*beta/2
    estimate = sum(a[i]*a[j]*cell(grid[i],grid[j]) for i in range(12)
                   for j in range(12))*beta**2/4
    assert abs(estimate-observed)<1e-8
    r = int(np.ceil(16*beta))
    step = beta/r
    C = np.array([[cell(i*step,k*step) for k in range(r+1)] for i in range(r+1)])
    lo = (-np.expm1(-8*step)/8)**2*C[:-1,:-1].sum()
    hi = (np.expm1(8*step)/8)**2*C[1:,1:].sum()
    assert lo-1e-9 <= observed <= hi+1e-9
    assert (C[1:,:]*np.exp(8*step)>=C[:-1,:]-1e-10).all()
    assert (C[:,1:]*np.exp(8*step)>=C[:,:-1]-1e-10).all()


def halo():
    from itertools import combinations_with_replacement
    count = 0
    for n in (4,5,8,16):
        for direction in range(3):
            def move(v,d,k):
                return v[:d]+((v[d]+k)%n,)+v[d+1:]
            a = (n-1,)*3
            b = move(a,direction,1)
            e = (a,b)
            vertices = {a,b}|{move(v,d,k) for v in (a,b) for d in range(3) for k in (-1,1)}
            S = {(v,move(v,d,1)) for v in vertices for d in range(3)}
            S |= {(move(v,d,-1),v) for v in vertices for d in range(3)}
            assert len(vertices)<=12 and e in S and len(S)<=72
            def parity(edge):
                return frozenset(set(edge)&vertices)
            for r in (0,1,2):
                for rest in combinations_with_replacement(sorted(S),r):
                    mask = parity(e)
                    for f in rest:
                        mask ^= parity(f)
                    assert (not mask)==(rest==(e,))
                    count += 1
    return count


if __name__=="__main__":
    thresholds()
    N = matrices()
    for beta in (.18,.37,.55):
        for h in (4,6,8):
            spin(beta,h)
    print(f"RC: rational thresholds, {N} spectral and fresh-channel controls, 9 Gaussian Hessian and endpoint quadratures, {halo()} local parity tests.")
