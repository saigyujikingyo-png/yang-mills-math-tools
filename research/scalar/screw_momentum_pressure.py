"""Independent finite-cylinder and heat-kernel checks for spatially shifted time."""

from collections import deque
from itertools import combinations, product
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse
from scipy.integrate import quad
from scipy.special import ive

from .equilibrium_energy import logdet


def shear_box(width, times, shift, angle, boundary):
    """Build a covariant curl and fix a forest on a moving three-dimensional box."""
    offsets = [
        tuple((t+1)*w//times-t*w//times for w in shift)
        for t in range(times)
    ]
    sites = set(product(range(times), *([range(width)]*3)))
    center = (width//2,)*3

    def move(x, axis, orientation=1):
        t, *coords = x
        if axis == 0:
            layer = t if orientation == 1 else (t-1) % times
            return ((t+orientation) % times,
                    *(u-orientation*d for u, d in zip(coords, offsets[layer])))
        coords[axis-1] += orientation
        return (t, *coords)

    def phase(x, axis):
        return np.exp(1j*angle) if axis == 0 and x[0] == times-1 else 1.

    # Every edge in D touches the box, including edges entering from a ghost.
    edges = {(x, mu) for x in sites for mu in range(4)}
    if boundary == "free":
        edges = {e for e in edges if move(*e) in sites}
    elif boundary == "fixed":
        edges.update((move(x, mu, -1), mu) for x in sites for mu in range(4))
    else:
        raise ValueError(boundary)
    pinned = set()
    roots = set()
    if boundary == "free":
        for t in range(times):
            x = (t, *center)
            pinned.add((x, 0))
            roots.add(x)
            x = move(x, 0)
            roots.add(x)
            for axis, delta in enumerate(offsets[t], 1):
                sign = 1 if delta >= 0 else -1
                for _ in range(abs(delta)):
                    nxt = move(x, axis, sign)
                    pinned.add((x if sign == 1 else nxt, axis))
                    x = nxt
                    roots.add(x)
            assert x == ((t+1) % times, *center)
        assert roots <= sites and pinned <= edges and len(roots) == len(pinned)
    elif angle != 0.:
        raise ValueError("The fixed exterior uses the identity connection")

    columns = {e: i for i, e in enumerate(sorted(edges-pinned))}
    vertices = {x: i for i, x in enumerate(sorted(sites-roots))}
    grad = sparse.lil_matrix((len(columns), len(vertices)), dtype=complex)
    for (x, axis), row in columns.items():
        if x in vertices:
            grad[row, vertices[x]] = -1.
        nxt = move(x, axis)
        if nxt in vertices:
            grad[row, vertices[nxt]] = phase(x, axis)
    grad = grad.tocsr()

    # A face can be anchored at the tail of an edge or one transverse step back.
    candidates = set()
    for x, mu in edges:
        for nu in range(4):
            if nu != mu:
                pair = min(mu,nu), max(mu,nu)
                candidates.add((x, *pair))
                candidates.add((move(x,nu,-1), *pair))
    rows, cols, entries = [], [], []
    faces = 0
    for x, mu, nu in sorted(candidates):
        terms = [((x,mu),1.), ((move(x,mu),nu),phase(x,mu)),
                 ((move(x,nu),mu),-phase(x,nu)), ((x,nu),-1.)]
        complete = all(edge in edges for edge, _ in terms)
        if boundary == "free" and not complete:
            continue
        factor = 1. if complete else np.sqrt(2.)
        for edge, sign in terms:
            if edge in columns:
                rows.append(faces)
                cols.append(columns[edge])
                entries.append(factor*sign)
        faces += 1
    curl = sparse.csr_matrix((entries, (rows,cols)), shape=(faces,len(columns)))
    assert np.linalg.norm((curl @ grad).data) < 1e-11

    forest = set()
    if boundary == "free":
        seen = roots.copy()
        queue = deque(sorted(seen))
        while queue:
            x = queue.popleft()
            for axis, sign in product(range(1,4), (-1,1)):
                nxt = move(x,axis,sign)
                if nxt in sites and nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
                    forest.add((x if sign == 1 else nxt, axis))
        assert seen == sites
    else:
        forest = {(move(x,1,-1), 1) for x in sites}
    assert len(forest) == len(vertices) and not (forest & pinned)
    chords = [i for edge, i in columns.items() if edge not in forest]
    reduced_curl = curl[:, chords]
    tree = logdet(reduced_curl.getH() @ reduced_curl)
    charge = logdet(grad.getH() @ grad)
    lifted = logdet(curl.getH() @ curl + grad @ grad.getH()) - 2*charge
    np.testing.assert_allclose(tree,lifted,atol=6e-10,rtol=1e-12)
    print(f"{boundary} {width}^3 x {times}, shift={shift}, angle={angle:.2f}, "
          f"{len(chords)} chords, determinant discrepancy={tree-lifted:.2e}")


def dispersion_quadrature(n, order=58):
    nodes, weights = leggauss(order)
    radius = min(n*pi,65.)
    u = (1+nodes)/2
    p = radius*u*u/n
    weights = radius*u*weights
    h = np.sin(p/2)**2
    exponent = 2*n*np.arcsinh(np.sqrt(h[:,None,None]+h[None,:,None]+h[None,None,:]))
    def integrate(kernel):
        return np.einsum("i,j,k,ijk->",weights,weights,weights,kernel)/pi**3
    return np.ix_(p,p,p), exponent, integrate


def reflected_octants(p, shift):
    # The squared trigonometric kernels are invariant under simultaneous inversion.
    active = [i for i, v in enumerate(shift) if v]
    if not active:
        yield 0.
        return
    for tail in product((-1,1),repeat=len(active)-1):
        yield sum(s*shift[i]*p[i] for i,s in zip(active,(1,*tail)))


def scaled_deficit(n, shift):
    p, exponent, integrate = dispersion_quadrature(n)
    rad = 4*np.exp(-exponent)/np.expm1(-exponent)**2
    samples = [integrate(np.log1p(rad*np.sin(theta/2)**2))
               for theta in reflected_octants(p,shift)]
    return 3*np.mean(samples)  # g=3, two transverse polarizations


def one_winding(v):
    n, *shift = v
    p, exponent, integrate = dispersion_quadrature(n,70)
    expected = 2*np.mean([integrate(np.exp(-exponent)*np.cos(theta))
                          for theta in reflected_octants(p,shift)])/n**4
    def kernel(logtime):
        return 2*np.prod(ive(np.abs(v),2*np.exp(logtime)))
    integral, _ = quad(kernel,-16,17,epsabs=2e-14,epsrel=2e-12)
    np.testing.assert_allclose(expected,integral,atol=4e-14,rtol=2e-11)
    return integral


def finite_torus(size=9, n=3):
    p = np.arange(size)*2*pi/size
    px = np.array(np.meshgrid(p,p,p,indexing="ij")).reshape(3,-1)[:,1:]
    exponent = 2*n*np.arcsinh(np.linalg.norm(np.sin(px/2),axis=0))
    rad = 4*np.exp(-exponent)/np.expm1(-exponent)**2
    ratios = np.zeros((size,)*3)
    for shift in np.ndindex(ratios.shape):
        theta = sum(w*k for w,k in zip(shift,px))
        ratios[shift] = np.exp(-3*np.log1p(rad*np.sin(theta/2)**2).sum())
    probs = np.fft.fftn(ratios)/size**3
    assert abs(probs.imag).max() < 1e-14 and probs.real.min() > 0
    np.testing.assert_allclose(probs.sum(),1.,atol=1e-14)
    np.testing.assert_allclose(np.max(ratios.ravel()[1:]),ratios[1,0,0],rtol=2e-12)
    signed = 1-2*ratios[1,0,0]+ratios[1,1,0]
    mixed = (1-np.cos(p[:,None,None]))*(1-np.cos(p[None,:,None]))
    np.testing.assert_allclose(np.sum(probs.real*mixed),signed,atol=2e-14)
    print(f"free {size}^3 x {n}: max nontrivial ratio={ratios[1,0,0]:.8g}, "
          f"mixed response={signed:.8f}, max rel momentum imbalance="
          f"{np.max(np.abs(size**3*probs.real-1)):.6g}")


if __name__ == "__main__":
    for theta in (0., .81):
        shear_box(4,3,(2,1,0),theta,"free")
    shear_box(4,4,(-1,2,1),.52,"free")
    shear_box(4,3,(2,1,0),0.,"fixed")
    for v in [(3,0,0,0),(3,1,0,0),(3,1,1,0),(4,2,1,0),(2,4,0,1)]:
        print(f"single winding {v}: {one_winding(v):.10g}")
    assert one_winding((3,0,0,0)) > one_winding((3,1,0,0)) > one_winding((3,1,1,0))
    np.testing.assert_allclose(one_winding((4,2,1,0)),one_winding((2,4,0,1)))
    gas = pi**2/15
    for n in (8,16,32,64,128):
        axial = n**2*scaled_deficit(n,(1,0,0))
        diagonal = n**2*scaled_deficit(n,(1,1,0))
        tilted = scaled_deficit(n,(n,0,0))
        print(f"n={n:3d}: one step={axial:.8f}, diagonal={diagonal:.8f}, "
              f"unit slope={tilted:.8f}")
    np.testing.assert_allclose([axial,diagonal,tilted],[2*gas,4*gas,3*gas/4],rtol=.002)
    finite_torus()
