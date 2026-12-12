"""Independent deterministic checks for COVER, CENSOR and SHORT.

Run with OPENBLAS_NUM_THREADS=1. The finite computations exercise the
identities, including singular and negative-spectrum cases. They do not
supply large-beta remainder constants for the Yang--Mills problem.
"""
from fractions import Fraction as F
from itertools import product
from math import cos, log, sqrt, pi
import numpy as np


def require(test, why):
    if not test:
        raise AssertionError(why)


def lattice(side):
    pts = list(product(*(range(m) for m in side)))
    def step(x, i):
        a = list(x)
        a[i] = (a[i]+1) % side[i]
        return tuple(a)
    V = len(pts)
    E = 3*V
    def edge(x, i):
        return 3*pts.index(x)+i
    face = np.zeros((E, E), dtype=int)
    lift = np.zeros((E, V+3), dtype=int)
    for x in pts:
        for i in range(3):
            a = edge(x, i)
            j = (i+1) % 3
            face[a, a] += 1
            face[a, edge(step(x, i), j)] += 1
            face[a, edge(step(x, j), i)] -= 1
            face[a, edge(x, j)] -= 1
            lift[a, pts.index(x)] += 1
            lift[a, pts.index(step(x, i))] -= 1
            lift[a, V+i] = int(x[i]+1 == side[i])
    return face, lift


def rank_mod(a, p):
    a = np.remainder(a, p)
    r = 0
    for j in range(a.shape[1]):
        nz = np.flatnonzero(a[r:, j])
        if not len(nz):
            continue
        k = r+nz[0]
        a[[k,r]] = a[[r,k]]
        a[r] = (a[r]*pow(int(a[r,j]), -1, p)) % p
        col = a[:,j].copy()
        col[r] = 0
        a = (a - col[:,None]*a[r]) % p
        r += 1
    return r


def cover_counts():
    cases = 0
    for side in [(2,2,2),(2,3,4),(3,3,5),(4,4,4),(4,5,6)]:
        curl, lift = lattice(side)
        E = len(lift)
        V = E//3
        require(not np.any(curl@lift), "central lifts preserve faces")
        for p in (2,3,5,7,11):
            f = rank_mod(lift,p)
            require(f == V+2 == E-rank_mod(curl,p), "flat cochains")
            require(V+3-f == 1, "one final global gauge value")
            for n in (2,7,17,64):
                raw = F(p**f * p, p**(E*n+V+3))
                require(raw == F(1,p**(E*n)), "normalized covering degree")
                cases += 1
    # In SO(3), two commuting pi rotations can have anticommuting lifts.
    i = np.array([[1j,0],[0,-1j]])
    j = np.array([[0,1],[-1,0]])
    require(np.array_equal(i@j@i.conj().T@j.T, -np.eye(2)), "flux obstruction")
    return cases


def endpoints():
    cases = 0
    for l in range(3,19):
        for d in (2,3,8,21,39):
            svals = np.array([0, .001, 1/l, .15, 2.5, d])
            C = np.diag(svals)
            # Independent baseline and final endpoint. C may have a kernel.
            b = np.array([2,1,-2,.1,3,-1])
            end = np.array([l,-.2*l, l/4, .1,.3,.1/d])
            D = np.diff(np.eye(l+1), axis=0)
            mat = np.vstack((np.kron(D, np.eye(6)),np.kron(np.eye(l+1), C)))
            mat[-6:] /= sqrt(2)
            mat[6*l:6*l+6] /= sqrt(2)
            const = np.zeros(mat.shape[0])
            const[6*l:] = np.tile(b,l+1)
            const[-6:] /= sqrt(2)
            const[6*l:6*l+6] /= sqrt(2)
            J = mat[:,6:-6]
            rhs = const + mat[:,-6:]@end
            T = np.linalg.solve(J.T@J, J.T)
            mean = np.vstack((np.zeros(6),(-T@rhs).reshape(l-1,6), end))
            z = mean@C.T+b
            require(np.max(abs(np.diff(z,2,axis=0)-z[1:-1]@C@C.T))<2e-11,"recurrence")
            pred = np.outer(np.linspace(0,1,l+1), end)
            w = 2*np.arcsinh(svals[1:]/2)
            f = np.sinh(np.outer(np.arange(l+1), w))/np.sinh(l*w)
            pred[:,1:] = (f*z[-1,1:] + f[::-1]*z[0,1:]-b[1:])/svals[1:]
            require(np.max(abs(mean-pred))<2e-10, "bridge solution")
            projector = J@T
            require(np.max(abs(projector@projector-projector))<1e-10, "projection")
            require(np.max(np.diag(projector))<=1+1e-12, "variance")
            require(np.max(abs(np.diff(mean,axis=0)))<8, "uniform drift in examples")
            cases += 1
    return cases


def circulants():
    # Three inner coordinates per well, two outer ones. Complex sectors
    # are paired using the full ordered spectrum, including multiplicities.
    rng = np.random.default_rng(797011)
    checked, negative = 0, 0
    for m in (2,3,4,5,7,8):
        pieces = [np.zeros((5,5)) for _ in range(m)]
        pieces[0] = np.diag([1.,.95,.95,.15,.02])
        pieces[0][3,4] = pieces[0][4,3] = .11
        for r in range(m):
            mat = .001*rng.uniform(0,1,(5,5))
            pieces[r] += mat
            pieces[-r] += mat.T
        big = np.block([[pieces[(j-i)%m] for j in range(m)] for i in range(m)])
        core = [j for j in range(5*m) if j%5<3]
        other = [j for j in range(5*m) if j%5>=3]
        def sector(k):
            return sum(v*np.exp(2j*pi*k*r/m) for r,v in enumerate(pieces))
        spec = [np.linalg.eigvalsh(sector(k))[::-1] for k in range(m)]
        assert np.allclose(np.sort(np.ravel(spec)), np.linalg.eigvalsh(big))
        negative += sum(int(v[-1]<0) for v in spec)
        for k,tgt in product(range(m),repeat=2):
            if k==tgt:
                continue
            for j in range(3):
                pivot = max(spec[k][j],spec[tgt][j])
                T = big[np.ix_(other,other)]
                require(pivot>np.linalg.norm(T,2), "below exterior spectrum")
                C = big[np.ix_(core,other)]
                R = big[np.ix_(core,core)] + C@np.linalg.solve(pivot*np.eye(len(T))-T,C.T)
                def comp(a):
                    return sum(R[:3,3*r:3*(r+1)]*np.exp(2j*pi*a*r/m) for r in range(m))
                def direct(a):
                    M = sector(a)
                    return M[:3,:3]+M[:3,3:]@np.linalg.solve(pivot*np.eye(2)-M[3:,3:],M[3:,:3])
                require(np.max(abs(direct(k)-comp(k)))<1e-10, "phase")
                exact = np.linalg.norm(comp(k)-comp(tgt),2)
                bound = sum(2*np.linalg.norm(R[:3,3*r:3*(r+1)],2)
                            for r in range(m) if (k-tgt)*r%m)
                require(abs(spec[k][j]-spec[tgt][j])<=exact+1e-12<=bound+2e-12,"pair")
                checked += 1
        for n in (3,6,17):
            norm = np.linalg.matrix_power(big,n)
            for k in range(1,m):
                weighted = sum((1-cos(2*pi*k*r/m))*np.trace(norm[:5,5*r:5*(r+1)])
                               for r in range(m))
                require(abs(sum(spec[0]**n)-sum(spec[k]**n)-weighted)<1e-12,"positive twist")
    require(negative>0,"negative spectrum tested")
    return checked,negative


def clip():
    count = 0
    for a in (.003,.02,.15,.25,1.,4.):
        for x in np.linspace(0,8,301):
            # Loss about one clipped centre over a length x.
            loss = x if x<=a**1.5 else 3*a*x**(1/3)-2*a**1.5
            require(-1e-14 <=loss<=3*a*x**(1/3)+1e-14 and loss<=x+1e-13,"integrable cut")
            count += 1
    gamma = F(49,25)
    require(2*(F(99,100)-F(7,15))==F(157,150)>F(7,10),"P4")
    require(1-3*F(8,25)>0 and 2-5*F(8,25)>0,"Q10")
    require(F(3,10)<F(31,100)<F(8,25),"Q9")
    require(gamma>F(2,3)>0 and F(7,10)>F(2,3),"P7")
    require(2*F(53,50)-2==F(3,25),"Q4 worst exponent")
    return count


def observe():
    """Early and late path norms in the reversible chain in OBSERVE."""
    p,q = 1/8,1/4
    ratio = p/q
    gap = (sqrt(q)-sqrt(p))**2
    checks = 0
    for n in range(7,28):
        D = np.zeros((n,n+1))
        D[np.arange(n),np.arange(n)] = sqrt(p)
        D[np.arange(n),np.arange(n)+1] = -sqrt(q)
        P = np.eye(n+1)-D.T@D
        E = np.diag([0]*n+[p])
        H = np.block([[P-E/2,E/2],[E/2,P-E/2]])
        wt = ratio**np.arange(n+1)
        wt /= wt.sum()
        prob = np.tile(wt/2,2)
        root = np.sqrt(prob)
        odd = P-E
        s,U = np.linalg.eigh(odd)
        alpha = 1-s[-1]
        v = abs(U[:,-1]/np.sqrt(wt))
        v /= sqrt(wt@(v*v))
        require(np.allclose(H@root,root),"normalized transfer")
        require(np.linalg.eigvalsh(P)[-2] < 1-gap+1e-12, "neutral gap")
        require(np.linalg.eigvalsh(H)[0]>0,"positive spectrum")
        require(np.max(abs(odd@(np.sqrt(wt)*v)-(1-alpha)*np.sqrt(wt)*v))<2e-12,"odd state")
        require(.01<alpha/ratio**n<.2,"exponential split")
        psi = np.r_[v,-v]
        excess = wt[0]*(v[0]**2-1)
        require(1<excess/(n*alpha)<20, "logarithmic correction")
        eps = alpha/gap*(1+log(gap/alpha))
        for t in (1,2,n,n*n,int(1/alpha)):
            joint = (root[:,None]*np.linalg.matrix_power(H,t))*root[None,:]
            u = (1-alpha)**t
            cost = joint*(np.outer(psi,psi)/u-1)
            require(abs(cost[[0,n+1]].sum()-excess)<1e-5*alpha*n+1e-6, "initial point")
            require(abs(abs(cost).sum()-(1/u-u))<10*eps/u+1e-6,"path norm")
            checks += 1
    return checks


if __name__ == "__main__":
    print("cover, end bridge, paired spectra with negatives, slope",cover_counts(),endpoints(),circulants(),clip())
    print("signed neutral path checks", observe())
