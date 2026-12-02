"""Compare every disclosed edge against a fresh sparse solve on the 4d Wilson graph."""

from fractions import Fraction as Q
from itertools import combinations
from math import cos, exp, pi, sqrt
import os

for variable in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[variable] = '1'
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu
from scipy.optimize import brentq

if __package__:
    from .mixed_paired_spatial_block_entropy import density_cap
else:
    from mixed_paired_spatial_block_entropy import density_cap


def continuants(k, beta):
    a = beta/2
    v = 12*a*a/(1-6*a)
    eta, d = a+v, 1-12*a-2*v
    det = [1, d]
    for j in range(2, 2*k):
        det.append(d*det[j-1]-eta*eta*det[j-2])
    alpha = det[2*k-1]/det[k-1]**2
    omega = 2*eta**k/det[k-1]
    return alpha, omega, det


def criticals(k):
    def threshold(theta):
        c = cos(theta)
        return 2/(9+c+sqrt(c*c+30*c+33))
    ordinary = threshold(pi/(2*k))
    both = threshold(pi/k)
    forest = brentq(lambda b: continuants(k,b)[0]+1.5*b, ordinary, both-1e-12)
    return ordinary, forest, both


def geometry(l, k):
    site = np.arange(2*k*l**3).reshape(2*k,l,l,l)
    shifted = [np.roll(site,-1,axis=3-i) for i in range(4)]
    loops = []
    for i, j in combinations(range(4), 2):
        loops.append(np.stack([4*site+i, 4*shifted[i]+j, 4*shifted[j]+i, 4*site+j], axis=-1))
    faces = np.concatenate([f.reshape(-1,4) for f in loops])
    incidence = sparse.csr_matrix((np.ones(faces.size), (np.repeat(np.arange(len(faces)),4),
                                                        faces.ravel())), shape=(len(faces),4*site.size))
    neighbors = (incidence.T@incidence-6*sparse.eye(4*site.size)).tocsr()
    neighbors.eliminate_zeros()
    assert np.all(neighbors.sum(axis=1).A1==18)
    planes = [np.sort((4*site[t].ravel()[:,None]+np.arange(3)).ravel()) for t in (0, k)]
    tree = []
    for z, y, x in np.ndindex(l,l,l):
        cut = ((y+z)%2)*(l//2) if l%2==0 else 0
        base = 4*site[k,z,y,x]
        if x != cut:
            tree.append(base)
        if x == 0 and y+1 < l:
            tree.append(base+1)
        if x == y == 0 and z+1 < l:
            tree.append(base+2)
    assert len(tree) == l**3-1
    root = list(range(site.size))
    def top(x):
        while x != root[x]:
            x = root[x]
        return x
    for e in tree:
        head = np.unravel_index(e//4, site.shape)
        v, w = top(e//4), top(int(shifted[e%4][head]))
        assert v != w
        root[v] = w
    return neighbors, *planes, np.array(tree)


def sparse_audit(l, k, beta, tree_start=False):
    counts, X, Y, tree = geometry(l,k)
    a = beta/2
    c = a*counts
    n = c.shape[0]
    matrix = (sparse.eye(n)-c).tocsr()
    D = np.setdiff1d(np.arange(n), X)
    R = np.setdiff1d(D, Y)
    tail = np.setdiff1d(Y,tree)
    source = np.asarray(c[:,X].sum(axis=1)).ravel()
    ray = eigsh(c[D][:,D], k=1, which='LA', v0=np.ones(len(D)), return_eigenvectors=False)[0]
    tighter = np.setdiff1d(D,tree)
    ray_tree = eigsh(c[tighter][:,tighter],k=1,which='LA',v0=np.ones(len(tighter)),
                     return_eigenvectors=False)[0]
    base, _, _ = criticals(k)
    assert abs(ray-beta/base) < 1e-10
    inner = splu(matrix[R][:,R].tocsc())
    couple = c[Y][:,R]
    schur = matrix[Y][:,Y].toarray()-couple@inner.solve(couple.T.toarray())
    flux = source[Y]+couple@inner.solve(source[R])
    alpha, omega, _ = continuants(k,beta)
    assert np.max(abs(schur.sum(axis=1)-alpha)) < 1e-11
    assert np.max(abs(flux-omega)) < 1e-11
    free_y = np.searchsorted(Y,tail)
    gamma = np.min(np.sum(schur[np.ix_(free_y,free_y)],axis=1))
    if l%2 == 0:
        assert np.min(counts[tail][:,tree].sum(axis=1).A1) >= 3
        assert gamma >= alpha+3*a-1e-11
    energies = {}
    if tree_start:
        assert ray > 1 > ray_tree and gamma > 0
        active, order = tighter, tail
    else:
        assert ray < 1
        active, order = D, np.concatenate([tree,tail])
    perm = np.random.default_rng(812099).permutation(len(tail))
    order[-len(tail):] = tail[perm]

    def solve(active):
        lu = splu(matrix[active][:,active].tocsc())
        h = lu.solve(source[active])
        return lu, h, source[active]@h

    lu, h_full, energy = solve(active)
    pos = np.searchsorted(active,order)
    rhs = np.zeros((len(active),len(order)))
    rhs[pos,np.arange(len(order))] = 1
    green = lu.solve(rhs)[pos,:]
    h_short = h_full[pos].copy()
    if not tree_start:
        assert np.max(abs(green.sum(axis=1)-1/alpha)) < 2e-11
        assert np.max(abs(h_short-omega/alpha)) < 2e-11
    error = total = charged = 0.
    energies['start'] = energy
    if tree_start:
        energies['tree'] = energy
    for i, e in enumerate(order):
        ix = np.searchsorted(active,e)
        unit = np.zeros(len(active))
        unit[ix] = 1
        diagonal = lu.solve(unit)[ix]
        hn, gn = h_short[0], green[0,0]
        error = max(error,abs(hn-h_full[ix]),abs(gn-diagonal))
        next_active = np.delete(active,ix)
        lu_next, h_next, next_energy = solve(next_active)
        direct = source[e]+(c[e,next_active]@h_next).item()
        q = hn/gn
        error = max(error,abs(q-direct),abs(energy-next_energy-hn*q))
        assert gn >= 1-1e-12 and hn*q+1e-12 >= q*q
        total += q*q
        if tree_start or i >= len(tree):
            charged += q*q
        if not tree_start and i+1 == len(tree):
            energies['tree'] = next_energy
        v = green[1:,0]
        h_short = h_short[1:]-v*q
        green = green[1:,1:]-np.outer(v,v)/gn
        active, lu, h_full, energy = next_active, lu_next, h_next, next_energy
    drop = energies['tree']-energy
    expected = omega**2*np.sum(np.linalg.solve(schur[np.ix_(free_y,free_y)],np.ones(len(tail))))
    error = max(error,abs(expected-drop))
    assert charged <= drop+1e-10
    if not tree_start:
        assert abs(energies['start']-energy-len(Y)*omega**2/alpha) < 1e-9
        assert drop <= len(tail)*omega**2/alpha+1e-10
    if l%2 == 0:
        assert drop <= len(tail)*omega**2/(alpha+3*a)+1e-10
    assert error < 5e-9
    print(f'{l}^3 x {2*k}, beta={beta}, pivots={len(order)}, max residual={error:.3g}, '
          f'rho before/after tree={ray:.9g}/{ray_tree:.9g}, '
          f'charged sum={charged:.12g}, tree energy drop={drop:.12g}, min Schur row={gamma:.12g}')


def exp_lower(x):
    result = term = Q(1)
    for j in range(1,16):
        term *= -x/j
        result += term
    return result


def certificate(l,k,beta,ordinary_lo,tree_lo):
    alpha, omega, det = continuants(k,beta)
    assert min(det)>0 and alpha>0
    c_upper = density_cap(6*beta,32)
    terms = []
    for row, cutoff in [(alpha, ordinary_lo),(alpha+3*beta/2,tree_lo)]:
        budget = Q(8,3)*c_upper*(2*l**3+1)*omega**2/row
        assert exp_lower(budget/2)>cutoff
        terms.append((float(budget),exp(-float(budget/2))))
    print(l,2*k,str(beta),*terms)


def mass_from_seed(start, seed, end, cutoff):
    if __package__:
        from .mixed_paired_fractional_scale import Interval, integer_certificate
    else:
        from mixed_paired_fractional_scale import Interval, integer_certificate
    _, bound = integer_certificate(start, Interval(seed), end)
    lattice_gap = bound/start
    assert lattice_gap.low > Interval(cutoff).high
    print("fixed-coupling spectral gap in lattice units from the short circle:",
          start, seed, end, lattice_gap.low)


def extended_certificates():
    for k in (2,3,6,12,48):
        alpha, omega, _ = continuants(k,Q(1,9))
        assert alpha == omega == Q(2,9*k)
        assert omega**2/(alpha+Q(1,6)) == Q(8,9*k*(3*k+4))
    k, l = 128, 4
    beta = Q(111113,10**6)
    alpha, omega, det = continuants(k,beta)
    assert min(det[:k]) > 0 and alpha < 0 < alpha+3*beta/2
    cost = Q(4,3)*density_cap(6*beta,32)*(2*l**3+1)*omega**2/(alpha+3*beta/2)
    assert cost < Q('.020596') and exp_lower(Q('.020596')) > Q('.97961')
    print('outside one-plane range:',l,2*k,float(beta),float(alpha),float(omega),
          'purity lower',exp(-float(cost)))


if __name__ == '__main__':
    sparse_audit(3,3,.07)
    sparse_audit(4,3,.07)
    sparse_audit(4,3,.114,tree_start=True)
    for k in [2,3,6,12]:
        print('k, one plane, sufficient forest, both planes:',k,*criticals(k))
    certificate(12,3,Q('.0775'),Q('.93797'),Q('.94992'))
    certificate(24,6,Q('.09975'),Q('.91911'),Q('.94811'))
    certificate(48,12,Q('.105'),Q('.998924'),Q('.999419'))
    mass_from_seed(6, ".94992", 192, ".03267")
    mass_from_seed(12, ".94811", 192, ".01724")
    extended_certificates()
