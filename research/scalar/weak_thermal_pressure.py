"""Wilson boxes periodic in time, gauge-fixed determinants, and thermal dispersion."""

from itertools import combinations, product
from math import gcd, pi

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse
from scipy.linalg import eigh_tridiagonal
from scipy.special import ive

from .equilibrium_energy import logdet
from .physical_spin_cutoff import magnetic_loop


def cylinder_determinants(width, steps, boundary):
    sites = list(product(range(width), range(width), range(width), range(steps)))
    origin = (0, 0, 0)
    root_released = boundary == "root"

    def next_site(x, axis):
        y = list(x)
        y[axis] += 1
        if axis == 3:
            y[axis] %= steps
        return tuple(y)

    def variable_site(x):
        if root_released:
            return x[:3] != origin
        return all(0 < s < width-1 for s in x[:3])

    def internal_edge(x, axis):
        return axis == 3 or x[axis] < width-1

    all_edges = [(x, axis) for x in sites for axis in range(4) if internal_edge(x, axis)]
    edges = [e for e in all_edges if not (root_released and e[0][:3] == origin and e[1] == 3)]
    labels = {edge: i for i, edge in enumerate(edges)}
    vertices = [x for x in sites if variable_site(x)]
    vertex_labels = {x: i for i, x in enumerate(vertices)}
    rows, cols, values = [], [], []
    face_count = 0
    for x in sites:
        for mu, nu in combinations(range(4), 2):
            if not (internal_edge(x,mu) and internal_edge(x,nu)):
                continue
            for edge, sign in [((x,mu),1), ((next_site(x,mu),nu),1),
                               ((next_site(x,nu),mu),-1), ((x,nu),-1)]:
                if edge in labels:
                    rows.append(face_count)
                    cols.append(labels[edge])
                    values.append(sign)
            face_count += 1
    curl = sparse.csr_matrix((values,(rows,cols)), shape=(face_count,len(edges)))
    face_hessian = (curl.T @ curl).tocsr()
    if not root_released:
        weights = [2*sum(i != axis and x[i] in (0,width-1) for i in range(3))
                   for x, axis in edges]
        face_hessian = face_hessian + sparse.diags(weights,format="csr")
        assert all(weights[labels[x,3]] >= 2 for x in sites if not variable_site(x))

    rows, cols, values = [], [], []
    for i, (x, axis) in enumerate(edges):
        for point, sign in [(x,-1), (next_site(x,axis),1)]:
            if point in vertex_labels:
                rows.append(i)
                cols.append(vertex_labels[point])
                values.append(sign)
    gradient = sparse.csr_matrix((values,(rows,cols)),shape=(len(edges),len(vertices)))
    assert (face_hessian @ gradient).nnz == 0
    tree = set()
    for x in vertices:
        axis = next(i for i in range(3) if x[i] > 0) if root_released else 0
        parent = list(x)
        parent[axis] -= 1
        tree.add(labels[tuple(parent),axis])
    chords = sorted(set(range(len(edges))) - tree)
    assert len(tree) == len(vertices)
    direct = logdet(face_hessian[chords][:,chords])
    gauge_fixed = logdet(face_hessian+gradient @ gradient.T)-2*logdet(gradient.T @ gradient)
    np.testing.assert_allclose(direct,gauge_fixed,rtol=1e-13,atol=1e-12)
    print(f"r={width}, n={steps}, {boundary} box: {len(chords)} chords, log det={direct:.7f}")


def ring_projection(beta, cutoff, steps=4):
    # A real SU(2) Wilson spatial square. Root Gauss keeps angular momentum l=0.
    # The magnetic weight acts by a class-angle Jacobi matrix in every l channel.
    channel_traces = []
    first_spectrum = None
    for ell in range(cutoff):
        j = np.arange(ell,cutoff)
        diagonal = np.zeros(len(j))
        off_diagonal = .5*np.sqrt((j[:-1]-ell+1)*(j[:-1]+ell+2)/((j[:-1]+1)*(j[:-1]+2)))
        if len(j) == 1:
            magnet = np.array([[np.exp(-beta)]])
        else:
            nodes, vecs = eigh_tridiagonal(diagonal,off_diagonal)
            magnet = (vecs*np.exp(beta*(nodes-1))) @ vecs.T
        d_sqrt = (ive(j+1,beta)/ive(1,beta))**2
        transfer = (d_sqrt[:,None]*magnet)*d_sqrt[None,:]
        spectrum = np.linalg.eigvalsh(transfer)
        if ell == 0:
            first_spectrum = spectrum
        channel_traces.append((2*ell+1)*sum(spectrum**steps))
    physical = np.linalg.eigvalsh(magnetic_loop(beta,cutoff))
    np.testing.assert_allclose(first_spectrum[-6:]/first_spectrum[-1], physical[-6:],
                               atol=1e-12,rtol=1e-12)
    return sum(channel_traces)/channel_traces[0]


def rescaled_thermal_integral(n, order=60):
    # Integrate over one octant using q = n*p. The largest continuum q is 65.
    nodes, weights = leggauss(order)
    radius = min(n*pi,65.)
    unit = (1+nodes)/2
    q = radius*unit**2
    w = radius*unit*weights
    dispersion = np.sin(q/(2*n))**2
    energy = 2*n*np.arcsinh(np.sqrt(dispersion[:,None,None]+dispersion[None,:,None]
                                   +dispersion[None,None,:]))
    kernel = -np.log(-np.expm1(-energy))
    return np.einsum("i,j,k,ijk->",w,w,w,kernel)/pi**3


def sheared_eigenvalues(length, n, numerator, denominator):
    # Independent lattice Fourier coordinates in the two fundamental domains.
    assert length % denominator == 0 and gcd(numerator,denominator) == 1
    shift = numerator*length//denominator
    px = 2*pi*np.arange(length)/length
    old_time = (2*pi*np.arange(n)[:,None]-px[None,:]*shift)/n
    old = 4*(np.sin(px[None,:]/2)**2 + np.sin(old_time/2)**2)
    inverse = pow(numerator,-1,denominator)
    new_length = length//denominator
    pt = 2*pi*np.arange(denominator*n)/(denominator*n)
    new_space = (2*pi*np.arange(new_length)[:,None]-pt[None,:]*inverse*n)/new_length
    new = 4*(np.sin(pt[None,:]/2)**2+np.sin(new_space/2)**2)
    np.testing.assert_allclose(np.sort(old.ravel()),np.sort(new.ravel()),atol=1e-13)


def check_pressure():
    target, gas = pi**2/8, pi**2/15
    cutoff_entropy = pi**4/20
    cutoff_polarization = 4*pi**4/945
    for n in (4,8,16,32,64,128):
        a = rescaled_thermal_integral(n)
        double = rescaled_thermal_integral(2*n)
        normalized = 12*a-.75*double
        np.testing.assert_allclose(a,rescaled_thermal_integral(n,86),atol=3.e-8,rtol=2.e-8)
        assert normalized > target
        correction = n**2*(normalized-target)
        print(f"n={n}: scaled free log heat trace={6*a:.8f}, scaled S2={normalized:.8f}, "
              f"first cutoff coefficient={correction:.7f}")
    np.testing.assert_allclose(n**2*(6*a-gas),6*cutoff_polarization,rtol=.002)
    np.testing.assert_allclose(correction,cutoff_entropy,rtol=.002)
    for q in (2,3,4,5):
        n = 128
        one = rescaled_thermal_integral(n)
        longer = rescaled_thermal_integral(q*n)
        screw = 6*(one-longer/q**4)
        leading = gas*(1-q**-4)
        np.testing.assert_allclose(n**2*(screw-leading),6*cutoff_polarization*(1-q**-6),
                                   rtol=.002)
    for p, q in ((1,2),(1,4),(3,4),(2,5)):
        sheared_eigenvalues(40,5,p,q)
    print("Four shifted two-torus dispersion spectra agree in both sets of coordinates")


if __name__ == "__main__":
    for size, period in ((3,3),(4,4),(5,3)):
        for kind in ("root","pinned"):
            cylinder_determinants(size,period,kind)
    ratio = ring_projection(5.,26)
    np.testing.assert_allclose(ratio,ring_projection(5.,34),rtol=2e-12)
    assert ratio > 1
    print(f"Magnetic SU(2) square, beta=5, four time steps: root/full trace={ratio:.8f}")
    check_pressure()
