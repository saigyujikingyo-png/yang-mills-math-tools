"""FL finite algebra tests, Python 3 and NumPy. No field sampling or asymptotic certification."""
from fractions import Fraction as Q
from itertools import product
from math import prod
import numpy as np


def ratio(a):
    n,m = a.shape
    return max(a[i,j]*a[k,l]/(a[i,l]*a[k,j])
               for i,k in product(range(n),repeat=2)
               for j,l in product(range(m),repeat=2))


def cross_tests():
    for t in range(1,13):
        # Product over a tube, with nonuniform boundary weights.
        a = np.array([[Q(1),Q(0)],[Q(0),Q(1)]],dtype=object)
        for k in range(t):
            a = a @ np.array([[Q(3+k),Q(2)],[Q(2),Q(4+k)]],dtype=object)
        r = ratio(a)
        assert r <= ratio(np.array([[Q(3),Q(2)],[Q(2),Q(4)]]))
        m = np.kron(a,a.T)
        hat = np.outer(m.sum(1),m.sum(0))/m.sum()
        assert (hat * (r*r) >= m).all() and (m * (r*r) >= hat).all()
        v = np.diag([Q(1),Q(2),Q(3),Q(11)])
        h = v @ m @ v
        redraw = np.outer(h.sum(1),h.sum(0))/h.sum()
        assert (redraw*(r*r) >= h).all() and (h*(r*r) >= redraw).all()
        assert (redraw != v@hat@v).any()
    print("FL2 | 12 two-tube products with coupled endpoint weights")


def sectors():
    # P is symmetric stochastic PSD. The record sees bit 0 of each state.
    # Joint increments are not independent across bits.
    n = 4
    q = [Q(11,20),Q(3,20),Q(1,5),Q(1,10)]
    P = np.array([[q[i^j] for j in range(n)] for i in range(n)],dtype=object)
    I = np.eye(n,dtype=int)
    H = (I+I[[2,3,0,1]])*Q(1,2)
    assert (H@H==H).all() and (P@H==H@P).all()
    runs = 0
    for t in range(1,6):
        path = {a:np.full((n,n),Q(0)) for a in product(range(2),repeat=t+1)}
        for x in product(range(n),repeat=t+1):
            a = tuple(u%2 for u in x)
            path[a][x[0],x[-1]] += prod(P[u,v] for u,v in zip(x,x[1:]))
        Pt = np.linalg.matrix_power(P,t)
        assert (sum(path.values())==Pt).all()
        C = np.array([b.sum(1)/b.sum() for b in path.values()],dtype=object)
        CT = np.array([b.sum(1) for b in path.values()],dtype=object).T
        C_rev = np.array([path[a[::-1]].sum(1)/b.sum() for a,b in path.items()],dtype=object)
        A = CT @ C_rev
        redraw = sum(np.outer(b.sum(1), b.sum(0))/b.sum() for b in path.values())
        assert (A==redraw).all() and (A==A.T).all()
        D = CT @ C
        marked = {a:Q(sum(a)+1) for a in path}
        B = sum(marked[a]*b for a,b in path.items())
        B2 = sum(marked[a]**2*b for a,b in path.items())
        # Exhaust the first repeated circle by block records and endpoints.
        # Tr((sum Y B)^2) records every insertion on the same circle.
        direct = sum(marked[a]*marked[c]*(b*e.T).sum()
                     for a,b in path.items() for c,e in path.items())
        assert direct == np.trace(B@B)
        err = sum((ratio(b[np.ix_([a[0],a[0]+2],[a[-1],a[-1]+2])])-1)*b
                  for a,b in path.items())
        assert (abs(A-Pt)<=err).all()
        norm = lambda m: np.linalg.norm(np.asarray(m,float),ord=2)
        delta = norm(err)
        assert norm(A-Pt)<=delta+1e-12
        assert np.linalg.eigvalsh(np.array(D-A,float)).min()>=-1e-12
        for G in [I,H]:
            assert (B*B).sum() <= (B2*Pt).sum()
            assert np.trace(G@Pt@B)**2 <= np.trace(G@Pt@Pt)*np.trace(B2@Pt)
            # In this uniform stationary model, each record redraw equals
            # the Haar endpoint replacement (no ground-state endpoint tilt).
            new = np.linalg.eigvalsh(np.array(G@redraw@G,float))[::-1]
            old = np.linalg.eigvalsh(np.array(G@Pt@G,float))[::-1]
            assert abs(new[0]/old[0]-1) <= delta+1e-12
            assert np.max(abs(new.clip(min=0)/new[0]-old/old[0])) <= 2*delta+1e-12
            for r in (1,3,8):
                Hobs = C @ G @ np.linalg.matrix_power(P,r) @ CT
                obs = np.sort(np.linalg.eigvals(np.array(Hobs,float)).real)[::-1][:n]
                pp = np.linalg.eigvalsh(np.array(G@P,float))[::-1]
                lower = np.maximum(0,pp**t-delta)*pp**r
                assert np.all(obs>=lower-1e-10) and np.all(obs<=pp**r+1e-10)
                runs += 1
    print(f"FL3–6 | exact redraw, circle trace and HS, {runs} floating compressed spectrum tests")


def marks():
    runs = 0
    for groups in (2,3,4):
        # Six trials per block, at most one mark within a block.
        # Probability of any specified set is <= d to the size of that set.
        d = Q(1,80)
        a = Q(81,80)
        w = Q(2)
        for trials in (2,4,6):
            left = Q(0)
            for flags in product(range(trials+1),repeat=groups):
                mass = prod(d if z else 1-trials*d for z in flags)
                left += mass*prod(a*(w if z else 1)-1 for z in flags)
            bound = ((a-1)+a*((1+d*(w-1))**trials-1))**groups
            assert 0 <= left <= bound
            runs += 1
    print(f"FL4 | {runs} exact nonempty marked-subset expansions")


if __name__ == "__main__":
    cross_tests()
    sectors()
    marks()
