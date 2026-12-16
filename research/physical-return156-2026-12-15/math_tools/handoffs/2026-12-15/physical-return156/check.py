"""Finite kernel checks for the overlapping extension and the joint projection.
No fitted data, Wilson sampling, formal proof or limit extrapolation.
"""
from itertools import product
import math
import numpy as np


def near(x, y, tol=2e-10):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def rel(p, q):
    return np.sum(p * np.log(p / q))


def normalized(b):
    return b / b.sum()


def path(n, length):
    return np.array(list(product(range(n), repeat=length)))


def weights(T, states, cyclic=True):
    x = states if cyclic else states[:, :-1]
    y = np.roll(states, -1, axis=1) if cyclic else states[:, 1:]
    return np.prod(T[x, y], axis=1)


def marginal(s, v, pos, n):
    index = np.ravel_multi_index(s[:, pos].T, (n,)*len(pos))
    return np.bincount(index, weights=v, minlength=n**len(pos)).reshape((n,)*len(pos))


def entropy_checks(n, w, seed):
    rng = np.random.default_rng(seed)
    T = rng.uniform(.2, 1.5, (n, n))
    T = T @ T.T + np.diag(rng.uniform(.1, 2., n))
    roots, U = np.linalg.eigh(T)
    T /= roots[-1]
    phi = abs(U[:, -1])
    near(T @ phi, phi)
    assert np.std(phi) > 1.e-6 and roots[0] > 0
    S = lambda i: math.log(np.trace(np.linalg.matrix_power(T, i)))
    h, t = 2*w, 4*w
    states = path(n, t)
    p = normalized(weights(T, states))
    # Invariant tilt, involving non-neighbouring sites, rather than a second
    # nearest-neighbour Gibbs law.  Keep complete noninteger strengths.
    T2 = rng.normal(size=(n,n))
    T2 += T2.T.copy()
    a = sum(T2[states[:,k], states[:,(k+2) % t]] for k in range(t))
    a += np.cos(np.sum(states, axis=1))
    s = normalized(p * np.exp(.12 * a))
    left = marginal(states, s, [0], n)
    mu = marginal(states, s, [0,h], n)
    Ih = rel(mu, left[:, None] * left)
    Kh = np.linalg.matrix_power(T,h)
    de = rel(mu, normalized(Kh**2))
    near(normalized(Kh**2), marginal(states, p, [0,h], n))
    assert Ih + 2*rel(left, normalized(np.diag(Kh))) <= de+2*S(h)-S(t)+1.e-10
    short = {}
    costs = {}
    for l in range(1,h+1):
        seg = path(n, l+1)
        short[l] = marginal(states,s,list(range(l+1)),n)
        b = left[seg[:,0]] * weights(T, seg,False)*phi[seg[:,-1]]/phi[seg[:,0]]
        near(b.sum(), 1)
        costs[l] = rel(short[l].flatten(), b)
        assert -1.e-11 <= costs[l] <= rel(s,p)+S(h)-S(t)+1e-10
    ph = marginal(states,p,list(range(h+1)),n)
    near(costs[h], rel(short[h], ph)+(Ih-de-S(t))/2.)
    tests = windows = closed = 0
    for m in range(h, 4*w+1):
        R = 2*m
        paths = path(n,m+1)
        joint = short[w][tuple(paths[:,:w+1].T)].copy()
        chain = costs[w]
        for k in range(w,m,w):
            step = min(m,k+w)
            prefix = short[w][tuple(paths[:,k-w:k+1].T)]
            joint *= short[w+step-k][tuple(paths[:,k-w:step+1].T)]/prefix
            chain += costs[w+step-k] - costs[w]
        pref = left[paths[:,0]] * weights(T,paths,False) * phi[paths[:,-1]] / phi[paths[:,0]]
        near(joint.sum(), 1)
        near(chain, rel(joint,pref))
        assert chain <= math.ceil(m/w)*costs[h]+1.e-10
        for k in range(m-w+1):
            near(marginal(paths,joint,list(range(k,k+w+1)),n), short[w])
            windows += 1
        eta = marginal(paths,joint,[0,m],n)
        Ieta = rel(eta, left[:,None]*left)
        assert Ieta >= -1.e-10
        # Compare with the full, normalized circle Radon--Nikodym derivative,
        # evaluated at both arms.  A transition may have a nonconstant vacuum.
        KL2 = 0.
        for x,y in product(range(n),repeat=2):
            ok = (paths[:,0]==x)&(paths[:,-1]==y)
            j = joint[ok]
            b = weights(T,paths[ok],False)
            KL2 += 2*rel(j,b) + eta[x,y]*(S(R)-np.log(eta[x,y]))
        near(KL2,2*chain+S(R)-Ieta)
        if n**R <= 100000:
            ring = path(n,R)
            indices = (n,)*(m+1)
            a1 = joint[np.ravel_multi_index(ring[:,:m+1].T,indices)]
            a2 = joint[np.ravel_multi_index(ring[:,[0]+list(range(R-1,m-1,-1))].T,indices)]
            ext = a1*a2/eta[ring[:,0],ring[:,m]]
            near(ext.sum(),1.)
            near(rel(ext,normalized(weights(T,ring))), KL2)
            for i in list(range(m-w+1))+list(range(m,R-w+1)):
                near(marginal(ring,ext,[k%R for k in range(i,i+w+1)],n), short[w])
            closed += 1
        assert -1.e-10 <= KL2 <= 6*R/t*(rel(s,p)+S(h)-S(t))+S(R)+1.e-10
        tests += 1
    return tests, windows, closed


def projection_checks(n, seed):
    # Q is a full-support finite-range law on a periodic binary lattice.
    # The target p has a further nonlocal coupling.  Its density is not used
    # to construct Q's heat baths.
    rng = np.random.default_rng(seed)
    spins = path(2,n)
    s = spins*2-1
    pair = np.sum(s*np.roll(s,1,axis=1),axis=1)
    q = normalized(np.exp(rng.uniform(-.35,.45)*pair))
    p = normalized(q*np.exp(rng.uniform(.2,.55)*np.prod(s,axis=1)))
    d = len(p)
    idx = np.arange(d)
    perms = []
    for i in range(n):
        ix = np.roll(spins,i,axis=1)
        j = np.ravel_multi_index(ix.T,(2,)*n)
        perms.extend([j, d-1-j])
    Pi = np.zeros((d,d))
    for j in perms:
        Pi[idx,j] += 1./len(perms)
    near(Pi@Pi,Pi)
    near(Pi@q,q)
    ps = []
    proj = []
    total = 0.
    for i in range(n):
        j = idx ^ 2**(n-1-i)
        H = np.zeros_like(Pi)
        H[idx,idx] = q/(q+q[j])
        H[idx,j] = q[j]/(q+q[j])
        near(H@H,H)
        near(q@H,q)
        U = np.sqrt(q[:,None]/q[None,:])*H
        near(U.T,U)
        ps.append(H)
        proj.append(U)
        # RT19--20 for one colour.  Count full and local discrepancies separately.
        if i%2==0:
            total += rel(p,(p+p[j])*q/(q+q[j]))
            indices = [(i-1)%n,i,(i+1)%n]
            p3 = marginal(spins,p,indices,2)
            q3 = marginal(spins,q,indices,2)
            p2 = p3.sum(axis=1,keepdims=True)
            q2 = q3.sum(axis=1,keepdims=True)
            sep = rel(p3,p2*q3/q2)
            full = rel(p,(p+p[j])*q/(q+q[j]))
            assert -1.e-10 <= sep <= full+1.e-10
            if i==0:
                local_total = sep
            else:
                local_total += sep
    assert local_total <= rel(p,q)+1.e-10
    order = rng.permutation(n)
    F = Pi.copy()
    G = Pi.copy()
    V = Pi.copy()
    for j in order:
        F = F @ ps[j]
        V = proj[j] @ V
    for j in order[::-1]:
        G = G @ ps[j]
    V = Pi@V
    near(np.trace(F@Pi@G@Pi),np.sum(V*V))
    near(np.sqrt(q[:,None]/q[None,:])*(G@Pi),V)
    H0 = sum(np.eye(d)-P for P in proj)
    near(Pi@H0,H0@Pi)
    return float(total > rel(p,q)+1.e-10)


def main():
    out = np.zeros(3, dtype=int)
    for n,w in [(2,1),(3,1),(4,1),(2,2),(3,2),(2,3)]:
        for k in range(4):
            out += entropy_checks(n,w,6023+11*k)
    print('RT4-8          extended lengths %d overlapping windows %d full circle enumerations %d'%tuple(out))
    over = 0
    for n in (4,6,8):
        for k in range(11):
            over += projection_checks(n,251*k+12847)
    print('RT19-21        33 full sweep quotients with exact reversal, 33 colour projections')
    print('full instead of local conditioning would exceed budget in %d examples'%over)
    assert over > 0
    print('RT checks passed')


if __name__ == '__main__':
    main()
