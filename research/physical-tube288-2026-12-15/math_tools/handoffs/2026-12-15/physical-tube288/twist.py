"""Finite algebra and quadrature checks for Poisson288. Requires NumPy."""
import itertools
import math
from fractions import Fraction as F
import numpy as np


def check_cutoff():
    # SU(2) central character basis chi_0,chi_1,... . Multiplication by 2Re(x)
    # is the half-line adjacency, and the Poisson transfer is diagonal (1/2)^ell.
    # Scale each transfer by 2^depth and keep raw derivatives, all integral.
    def derivative(q, schedule, cutoff):
        depth = 2*q + 2
        size = depth + 1
        state = [[0]*size for _ in range(2*q + 1)]
        state[0][0] = 1

        def tilt(data, strength):
            result = [[0]*size for _ in data]
            for k, vec in enumerate(data):
                current = vec
                for m in range(2*q - k + 1):
                    c = math.comb(m + k, m) * strength**m
                    for ell in range(size):
                        result[m + k][ell] += c * current[ell]
                    current = [a+b for a, b in zip([0]+current[:-1], current[1:]+[0])]
            return result
        for t in schedule:
            state = tilt(state, -t)
            state = [[v << (depth-ell) for ell, v in enumerate(row)] for row in state]
            state = tilt(state, t)
            for row in state:
                for ell in range(cutoff+1, size):
                    row[ell] = 0
        return state[-1][0]
    exact = undershoot = 0
    for q in range(1, 8):
        for schedule in [(1,0), (1, 0, 2), (0,3,-1,2), (1,1,0,-2,1)]:
            full = derivative(q, schedule, 2*q+2)
            assert full > 0 and full == derivative(q, schedule, q)
            exact += 1
            undershoot += full != derivative(q, schedule, q-1)
    assert undershoot > 0
    print('SU2 exact derivative identities', exact, 'under-cut mismatches', undershoot)


def check_thinning():
    # All incidence columns have 4 distinct unit entries divided by 2.
    edges = [set(x) for x in [(0,1,2,3), (0,1,2,4), (0,1,3,4), (0,2,3,4),
                               (1,2,3,4), (0,1,2,3), (2,3,5,6), (4,5,6,7)]]
    n = len(edges)
    R = [[F(len(a & b),4) for a in edges] for b in edges]
    rng = np.random.default_rng(1004)
    total = deleted = 0
    for _ in range(12):
        y = list(map(int, rng.integers(1,12, size=n)))
        x = [sum(a*b for a,b in zip(row,y)) for row in R]
        w = [a/b for a,b in zip(y,x)]
        assert all(0<p<=1 for p in w)
        inclusion = [F(0)]*n
        for chosen in itertools.product([0,1], repeat=n):
            B = [i for i,b in enumerate(chosen) if b]
            p = math.prod(w[i] if b else 1-w[i] for i,b in enumerate(chosen))
            S = [i for i in B if sum(R[i][j]*x[j] for j in B if j!=i) <= 2*x[i]]
            for i in S:
                assert sum(R[i][j]*x[j] for j in S) <= 3*x[i]
                inclusion[i] += p
            total += 1
            deleted += S!=B
        assert all(p/2<=u<=p for p,u in zip(w,inclusion))
    assert deleted>0
    print('exact thinning outcomes', total, 'with removals', deleted)


def check_poisson():
    # Class Haar measure on S3, second-kind Chebyshev quadrature.
    m = 320
    t = np.pi*np.arange(1,m+1)/(m+1)
    w = 2*np.sin(t)**2/(m+1)
    err = 0.
    cases = 0
    for r in (0., 0.11, 0.57, 0.77, 0.91):
        density = (1-r*r)/(1-2*r*np.cos(t)+r*r)**2
        assert np.min(density)>0 and np.max(density)<=(1+r)/(1-r)**3+1e-10
        for ell in range(31):
            chi = np.sin((ell+1)*t)/np.sin(t)
            err = max(err, abs(np.dot(w*density,chi)/(ell+1) - r**ell))
            cases += 1
    assert err<2e-12
    print('Poisson multipliers', cases, 'max quadrature error', format(err,'.3g'))


def check_trace():
    # Q8 x Q8 on one quaternion, together with diagonal Q8 (conjugation).
    # Q8 central measure has spectral multipliers 1, p, p^2 for p in [0,1/3].
    X = np.concatenate((np.eye(4), -np.eye(4)))
    def mul(a,b):
        u,v = X[a],X[b]
        z = np.r_[u[0]*v[0]-u[1:]@v[1:],u[0]*v[1:]+v[0]*u[1:]+np.cross(u[1:],v[1:])]
        return int(np.argmax(X@z))
    table = np.array([[mul(a,b) for b in range(8)] for a in range(8)])
    inv = np.argmin(table,axis=1)
    def mass(p):
        v = X[:,0]
        h = (1+4*p*v+p*p*(4*v*v-1))/8
        assert h.min()>=-1e-14 and abs(h.sum()-1)<1e-13
        return h
    n = 3
    beta = 3.1
    rng = np.random.default_rng(187)
    checks = 0
    worst_identity = 0.
    worst_mean = 0.
    wrong_mean = 0.
    for diag in (False,True):
        K = [(a,a) for a in range(8)] if diag else list(itertools.product(range(8),repeat=2))
        size = len(K)
        # U(g) f(X) = f(g^{-1} X)
        pulls = np.array([table[table[inv[a],:],b] for a,b in K])
        Us = np.eye(8)[pulls]
        P = Us.mean(axis=0)
        T = np.exp(-beta*(1-X@X.T))/8
        if diag:
            v = np.exp(.2*X[:,0])
            T = v[:,None]*T*v[None,:]
        Z = np.trace(P@np.linalg.matrix_power(T,n))
        assert np.max(abs(P@T-T@P))<1e-14
        for iteration in range(4):
            theta = .00025*rng.normal(size=(n,4))
            pars = rng.uniform(.24,.325,size=(n-1,2))
            def probs(b,k):
                p,q = pars[b]**k
                return np.array([mass(p)[a] if diag else mass(p)[a]*mass(q)[c] for a,c in K])
            d = [P]+[np.einsum('a,aij->ij',probs(b,1),Us) for b in range(2)]+[P]
            ps = [probs(b,2) for b in range(2)]
            assert all(np.max(abs(d[b+1]@d[b+1]-np.einsum('a,aij->ij',ps[b],Us)))<1e-12 for b in range(2))
            # Choose middle anchor for first site and initial anchor for second site.
            def correct(j):
                if diag:
                    p = (pars[0,0]**4 if j==0 else (1. if j==1 else pars[1,0]**4))
                    return np.array([1.,p,p,p])
                p = (pars[0,0]**2 if j==0 else (1. if j==1 else pars[1,0]**2))
                q = np.prod(pars[:j,1])**2
                return np.full(4,p*q)
            corrected = np.array([theta[j]/correct(j) for j in range(n)])
            phi = X@corrected.T
            C = [T*np.exp(phi[:,j,None]-phi[None,:,j]) for j in range(n)]
            trace = np.trace(np.linalg.multi_dot([d[j]@C[j]@d[j+1] for j in range(n)]))/Z
            actual = np.trace(np.linalg.multi_dot([P]+[T*np.exp((X@u)[:,None]-(X@u)[None,:]) for u in theta]))/Z
            assert actual<=trace+3e-13
            # Same-side Gram of a linear shift is exactly T, up to the tilt scalar.
            upper = np.exp(np.sum(corrected**2)/(2*beta))
            for b in (1,2):
                ratio = np.trace(np.linalg.matrix_power(T,n) @ np.linalg.matrix_power(d[b],2*n))/Z
                assert ratio<=size*max(probs(b-1,2*n))+2e-13
                upper *= ratio**(1/n)
            assert trace<=upper+3e-13
            # Evaluate every independent pair of rotations. The two anchor choices are simultaneous.
            rot_sums = np.zeros((8,n))
            wrong_sums = np.zeros_like(rot_sums)
            sum_trace = 0.
            for h1,(a,c) in enumerate(K):
                anchor = table[table[a,:],inv[a if diag else 0]]
                j1 = pulls[h1][anchor]
                for h2 in range(size):
                    prob = ps[0][h1]*ps[1][h2]
                    idx = np.array([anchor,j1,pulls[h2][j1]])
                    rot = phi[idx,np.arange(n)[:,None]].T
                    rot_sums += prob*rot
                    sum_trace += prob*np.trace(P@C[0][np.ix_(idx[0],idx[0])]@
                                                C[1][np.ix_(idx[1],idx[1])]@C[2][np.ix_(idx[2],idx[2])])/Z
                    if diag:
                        wrong_sums += prob*rot/np.array([correct(j)[1] for j in range(n)])
            worst_identity = max(worst_identity,abs(trace-sum_trace))
            worst_mean = max(worst_mean,float(np.max(abs(rot_sums-X@theta.T))))
            if diag:
                wrong_mean = max(wrong_mean,float(np.max(abs(wrong_sums-X@theta.T))))
            checks += 1
    assert worst_identity < 2e-11 and worst_mean < 2e-11 and wrong_mean>1e-4
    print('Q8 triple traces', checks, 'trace/mean errors', format(worst_identity,'.3g'),format(worst_mean,'.3g'),
          'negative control',format(wrong_mean,'.3g'))


if __name__=='__main__':
    check_cutoff()
    check_thinning()
    check_poisson()
    check_trace()
