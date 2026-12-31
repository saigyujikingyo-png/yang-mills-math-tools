"""Tests of the zero-sector Ky Fan comparison.  No sampled gauge fields."""
import numpy as np

def check():
    rng = np.random.default_rng(270308)
    counts = [0, 0, 0, 0]
    for n in (3, 4, 5, 7, 9, 12, 17):
        for d in (1, 3, 5, 9):
            # Translation commutes with a real nonnegative, symmetric,
            # positive definite contraction.  The invariant vector may vary.
            for rep in range(4):
                t = rng.exponential(size=(n, d, d))
                b = t[(np.arange(n)[:, None]-np.arange(n))%n].transpose(0, 2, 1, 3).reshape(n*d,n*d)
                K = b.T@b + 0.5*np.eye(n*d)
                K /= np.linalg.eigvalsh(K)[-1]
                assert K.min() > 0 and np.linalg.eigvalsh(K)[0] > 0
                if d > 1:
                    assert np.ptp(K @ np.ones(n*d)) > 1e-9
                j = np.arange(n)
                U = np.kron(np.exp(2j*np.pi*j[:,None]*j/n)/np.sqrt(n),np.eye(d))
                tmp = U.conj().T @ (K@U)
                roots = []
                bases = []
                for i in range(n):
                    a = slice(i*d,(i+1)*d)
                    l, V = np.linalg.eigh(tmp[a,a])
                    roots.append(l[::-1])
                    bases.append(U[:,a]@V[:,::-1])
                    assert np.max(np.abs(K@bases[-1] - bases[-1]*roots[-1])) < 5e-14
                for mode in range(1,n):
                    d0, di = [1-np.asarray(roots[h]) for h in (0,mode)]
                    for r in range(1,d+1):
                        F = bases[mode][:,:r]
                        y = np.sqrt(np.sum(abs(F)**2,axis=1))
                        H = (F[:,:,None]*F[:,None,:].conj()/y[:,None,None]).reshape(n*d,-1)
                        assert np.max(np.abs(H-np.roll(H,d,axis=0))) < 2e-13
                        M = H.conj().T@H
                        assert np.linalg.eigvalsh(M)[-1] < 1+2e-13
                        assert abs(np.trace(M)-r) < 5e-13
                        counts[0]+=1
                        z = (F.conj()@F.T)/y[:,None]/y
                        cost = lambda N: np.vdot(N,N-K@N).real
                        a = 2*cost(F)-cost(y)-cost(H)
                        s = np.sum(K*y[:,None]*y*abs(1-z)**2)
                        assert -2e-13<=a and abs(a-s)<5e-13
                        assert sum(d0[:r])-5e-13<=cost(H)<=2*sum(di[:r])+5e-13
                        counts[1]+=1
                        for c in (2.01, 3, 4, 5, 9):
                            assert sum(d0<=c*di[r-1]+1e-13)+1e-12>=r*(1-2/c)
                            counts[2]+=1
                        # The small-time limit in KyFan needs a true positive semigroup.
                        # This particular semigroup has generator I-K.
                        for h in (1/4,1/32,1/2048):
                            tot = lambda x: -np.expm1(-h*x[:r]).sum()/h
                            assert tot(d0)<=2*tot(di)+1e-12
                            counts[3]+=1
    # Pointwise product with zero rows and no common phase.
    F = np.array([[1,0],[0,1],[1,0],[0,1],[0,0]],complex)/np.sqrt(2)
    y = np.sqrt(np.sum(abs(F)**2,axis=1))
    H = F[:,:,None]*F[:,None,:].conj()/np.where(y>0,y,1)[:,None,None]
    assert (H[-1]==0).all() and abs(np.linalg.norm(H)**2-2)<1e-14
    print("KyFan zero rows 1; projection, identity, counting, time:",*counts)
if __name__ == '__main__':
    check()
