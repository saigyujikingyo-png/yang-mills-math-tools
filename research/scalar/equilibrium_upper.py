"""Deterministic checks for the periodic Wilson upper bound; no simulation."""

from itertools import product
from math import prod

import numpy as np
from scipy.special import ive, logsumexp


def plus(x, i, L):
    y = list(x)
    y[i] = (y[i]+1) % L[i]
    return tuple(y)


def previous(x, i):
    out = list(x)
    out[i] -= 1
    return tuple(out)


def check_periodic_faces(L):
    d = len(L)
    sites = list(product(*(range(n) for n in L)))
    tree = set()
    for x in sites:
        nonzero = [j for j in range(d) if x[j]]
        if nonzero:
            j = nonzero[-1]
            tree.add((previous(x,j), j))
    assert len(tree) == prod(L)-1
    fixed = set(tree)
    selected = set()

    def recover(face, child):
        x, i, j = face
        edges = {(x,i), (plus(x,i,L),j), (plus(x,j,L),i), (x,j)}
        assert edges - fixed == {child}
        key = (x, min(i,j), max(i,j))
        assert key not in selected
        selected.add(key)
        fixed.add(child)

    for x in sorted(sites, key=sum):
        for i in range(d):
            if x[i] == L[i]-1 or (x,i) in fixed:
                continue
            j = max(k for k in range(i+1,d) if x[k])
            recover((previous(x,j),i,j),(x,i))
    for i in range(d):
        ordered = sorted((x for x in sites if x[i] == L[i]-1), key=sum)
        fixed.add((ordered[0],i))  # One undetermined wrapping holonomy per direction.
        for x in ordered[1:]:
            j = max(k for k in range(d) if k != i and x[k])
            recover((previous(x,j),i,j),(x,i))
    assert len(fixed) == d*prod(L)
    assert len(selected) == (d-1)*prod(L)+1-d
    print(f"periods {L}: {len(selected)} distinct triangular plaquettes, {d} wrapping roots")


def character_moment(beta, volume):
    # On a periodic 2D U(1) lattice each plaquette carries the same Fourier integer.
    n = np.arange(0, max(100, int(12*np.sqrt(beta))+1))
    multiplicity = np.where(n == 0, 0., np.log(2.))
    with np.errstate(divide="ignore"):
        a = np.log(ive(n,beta))
        b = np.log(ive(n,7*beta/8))
    normal = logsumexp(multiplicity + volume*a)
    local = np.exp(logsumexp(multiplicity + (volume-1)*a + b)-normal)
    spread = np.exp((logsumexp(multiplicity + volume*b)-normal)/volume)
    assert 1 <= local <= spread+8e-14
    return local, spread


def check_frequencies():
    worst = 0.
    for J in (4, 9, 14, 31):
        times = np.arange(J)
        for m in range(1, J):
            omega = 2*np.pi*m/J
            z = np.exp(1j*omega)
            phases = np.exp(1j*omega*times)
            worst = max(worst, abs(times@phases/J + 1/(1-z)))
            for x in (.01, .4, .85, .997):
                direct = np.dot(phases, (x**times+x**(J-times))/(1+x**J))
                factor = (1-x**J)/(1+x**J)*(1-x*x)/abs(1-x*z)**2
                worst = max(worst, abs(direct-factor))
                bound = 1/abs(np.sin(omega)) if np.cos(omega)>0 else 1.
                assert factor <= bound + 8e-13
    assert worst < 8e-13
    print(f"finite Fourier-window first moment and full periodic transfer factors: error {worst:.2g}")


def check_remote_blocks():
    size = 12
    entries = np.arange(size)
    basis = np.sqrt(2/size)*np.cos(np.pi*(entries[:,None]+.5)*entries/size)
    basis[:,0] /= np.sqrt(2)
    near = basis[:,:4] @ basis[:,:4].T
    far = basis[:,4:7] @ basis[:,4:7].T
    full = near+far
    errors = []
    for window in (3,6,9):
        for freq in range(1,window):
            phase = np.zeros(size,complex)
            phase[:window] = np.exp(2j*np.pi*freq*np.arange(window)/window)/window
            d = np.diag(phase)
            squared = lambda mat: np.linalg.norm(mat,"fro")**2
            residual = squared(full@d@full)-squared(near@d@near)
            other = squared(near@d@far)+squared(far@d@near)+squared(far@d@far)
            errors.append(abs(residual-other))
    assert max(errors) < 1e-13
    print(f"orthogonal near/far tensor decomposition for complex frequencies: error {max(errors):.2g}")


if __name__ == "__main__":
    for shape in ((4,4,4,4), (4,6,8,10), (5,3,4,7)):
        check_periodic_faces(shape)
    for beta in (4,16,64,256):
        local, spread = character_moment(beta,16)
        print(f"2D U(1), 4x4, beta={beta}: local exponential moment {local:.9f}, "
              f"chessboard partition ratio {spread:.9f}")
    check_frequencies()
    check_remote_blocks()
