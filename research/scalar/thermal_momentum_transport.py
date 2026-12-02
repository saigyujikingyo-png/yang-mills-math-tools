"""Checks of the thermal momentum cut, its spectral estimate, and the mixed shift."""

from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import linprog


def flow_and_cut(probability, shifts, receiver):
    q = len(probability)
    edges = [(i,(i+d)%q) for i in range(q) for d in shifts]
    incidence = np.zeros((2*q,len(edges)))
    for col,(i,j) in enumerate(edges):
        incidence[i,col] = incidence[q+j,col] = 1.
    capacity = np.r_[probability, receiver*probability]
    solved = linprog(-np.ones(len(edges)),A_ub=incidence,b_ub=capacity,bounds=(0,None),
                     method="highs")
    assert solved.success
    best = (float("inf"),None,None)
    for choices in product((False,True),repeat=q):
        keep = np.array(choices)
        target = np.logical_or.reduce([np.roll(keep,d) for d in shifts])
        cut = probability[~keep].sum()+receiver*probability[target].sum()
        if cut < best[0]:
            best = (cut,~keep,target)
    np.testing.assert_allclose(-solved.fun,best[0],atol=2e-12)
    return best


def finite_spectral_test():
    q,N,h,k = 8,28,2,4
    position_kernel = np.exp(2.3*np.cos(2*pi*np.arange(q)/q))
    lam = np.fft.fft(position_kernel).real/position_kernel.sum()
    assert min(lam)>0
    probability = lam**N /sum(lam**N)
    energies = -np.log(lam)
    rng = np.random.default_rng(20985)
    source = rng.normal(size=(q,q))+1j*rng.normal(size=(q,q))
    shifts = (1,2)
    gap,rate = .32,.51
    cut,A,B = flow_and_cut(probability,shifts,np.exp(rate*N))
    def moment(kernel):
        band = kernel.conj().T @ (lam[:,None]**h*kernel)
        trace = (lam**(N-k*h)) @ np.diag(np.linalg.matrix_power(band,k)).real
        return (trace/sum(lam**N))**(1/k)
    left,right = moment(source),moment(source.conj().T)
    differences = energies[None,:]-energies[:,None]
    scores = probability[:,None]*np.exp(-h*differences)*np.abs(source.T)**2
    indices = np.arange(q)
    allowed = np.isin((indices[None,:]-indices[:,None])%q,shifts)
    low = scores[allowed & (np.abs(differences)<=gap)].sum()
    tau = 1.-1./k
    direct = left*probability[A].sum()**tau+right*np.exp(N*gap)*probability[B].sum()**tau
    assert low <= direct <= (left+right)*cut**tau*(1.+1e-12)
    print(f"positive circulant transfer: window={low:.8g}, endpoint bound={direct:.8g}, "
          f"capacity={cut:.8g}")


def scalar_deficits(period,mass=.4,step=1.):
    radius = int(np.ceil(12*np.sqrt(mass*period)/(2*pi)+12))
    n = np.arange(-radius,radius+1)
    x,y,z = np.ix_(n,n,n)
    energy = np.sqrt((mass*period)**2+(2*pi)**2*(x*x+y*y+z*z))
    occ = np.exp(-energy)
    def deficit(integer):
        phase = 2*pi*step*integer/period
        cost = .5*np.log1p(4*occ*np.sin(phase/2)**2/(1-occ)**2).sum()
        return -np.expm1(-cost)
    one, diagonal = deficit(x), deficit(x+y)
    visible = 2*one-diagonal
    # Three regular axial representations share a single Perron state.
    reg = 3*period*np.exp(-1/period)/(1+(3*period-1)*np.exp(-1/period))
    mixed = (1.-reg)*visible+reg*(2*one+visible)/3
    axial_hidden = reg/3+(1-reg/3)*one
    return visible, mixed, axial_hidden


def scalar_shifts(period,mass=.4,step=1.):
    visible, mixed, _ = scalar_deficits(period,mass,step)
    leading = (mass*period/(2*pi))**1.5*np.exp(-mass*period)
    return visible/(step**4*mass**2/(4*period**2)*leading),mixed/(step**2*mass/(3*period)*leading)


def orbit_polynomial():
    q = 6
    grid = np.array(list(product(range(q),repeat=3)))
    coord = 1-np.cos(2*pi*grid/q)
    poly = np.sum(coord*np.roll(coord,1,axis=1),axis=1).reshape((q,)*3)
    kernel = poly+np.roll(poly,(-1,-1,-1),axis=(0,1,2))
    assert kernel.min() >= (1-np.cos(pi/q))**2
    # Exact cubic rotation/reflection invariance on a finite momentum torus.
    weights = np.exp(-.7*coord.sum(axis=1)-.2*poly.ravel())
    weights /= weights.sum()
    def shift_phase(d):
        return weights @ np.cos(2*pi*(grid @ d)/q)
    signed = 1-2*shift_phase([1,0,0])+shift_phase([1,1,0])
    np.testing.assert_allclose(weights @ poly.ravel(),3*signed,atol=2e-15)
    print(f"three shifted partitions: mixed response={signed:.7f}, "
          f"minimum two-end test weight={kernel.min():.7f}")

    # Verify the direct time-spectral proof on every ordered pair of characters.
    for i, position in enumerate(grid):
        phase_difference = 2*pi*(grid-position)/q
        product_difference = np.prod(1-np.cos(phase_difference),axis=1)
        upper = 64/3*(poly.ravel()[i]+poly.ravel())
        assert np.all(product_difference <= upper+1e-13)


def parity_overlap():
    """Check both optimizers of the half-period antipodal pairing."""
    bits = np.array(list(product((0,1),repeat=3)))
    signs = 1-2*bits
    weight = bits.sum(axis=1)
    rng = np.random.default_rng(21486)
    examples = [[.5,1/6,0,0],[.25,0,.25,0],[1/8]*4]
    # Autoconvolution gives a nonnegative cubic distribution whose Fourier
    # coefficients are squares, as required by positive shifted integrals.
    for coefficients in rng.random((120,4)):
        base = coefficients[weight]
        convolution = np.fft.ifftn(np.fft.fftn(base.reshape(2,2,2))**2).real.ravel()
        examples.append([convolution[weight==k][0] for k in range(4)])
    samples = 0
    for coefficients in examples:
        probability = np.asarray(coefficients)[weight]
        probability /= probability.sum()
        transforms = np.prod(np.where(bits[:,None,:],signs[None,:,:],1),axis=-1) @ probability
        assert min(transforms) >= -1e-14
        overlap = np.minimum(probability,probability[::-1]).sum()
        axial = probability @ signs[:,0]
        body = probability @ signs.prod(axis=1)
        majority = probability @ np.sign(signs.sum(axis=1))
        np.testing.assert_allclose(majority,(3*axial-body)/2,atol=2e-15)
        np.testing.assert_allclose(overlap,1-max(body,majority),atol=2e-15)
        samples += 1
    print(f"eight half-period labels: {samples} cubic distributions "
          "verified, including both limiting optimizers")
    assert samples == len(examples)


def positive_excess(rare, reference, ratio, multiplicity, power):
    """Integrate only the positive excess between two finite stop-loss curves."""
    def difference(x):
        return (np.maximum(rare-x,0).sum()
                -multiplicity*np.maximum(ratio*reference-x,0).sum())

    knots = np.unique(np.r_[0.,rare,ratio*reference])
    roots = []
    for lo, hi in zip(knots[:-1],knots[1:]):
        left, right = difference(lo), difference(hi)
        if left*right < 0:
            roots.append(lo+(hi-lo)*left/(left-right))
    knots = np.sort(np.r_[knots,roots])
    result = 0.
    for lo, hi in zip(knots[:-1],knots[1:]):
        if difference((lo+hi)/2) <= 0:
            continue
        slope = (difference(hi)-difference(lo))/(hi-lo)
        intercept = difference(lo)-slope*lo
        result += (power*intercept*(hi**(power-1)-lo**(power-1))
                   +(power-1)*slope*(hi**power-lo**power))
    independent = quad(lambda x: (power*(power-1)*x**(power-2)*max(difference(x),0.)),
                       0.,knots[-1],points=knots[1:-1],epsabs=1e-13)[0]
    np.testing.assert_allclose(result,independent,atol=2e-13)
    assert np.sum(rare**power) <= (multiplicity*ratio**power*np.sum(reference**power)
                                   +result+2e-13)
    return result


def compressed_block_check():
    rare = np.array([.95,.11,.07])
    reference = np.array([1.,.83])
    assert positive_excess(rare,reference,.98,2.,2.5) == 0.
    excess = positive_excess(rare,reference,.78,1.1,2.5)
    assert 0. < excess < np.sum(rare**2.5)

    # A block projection need not commute with the eigenvectors inside its
    # symmetry sector. Compare with the exact, uncompressed occupation.
    rng = np.random.default_rng(20261129)
    basis = np.linalg.qr(rng.normal(size=(3,2)))[0]
    block = basis.T @ (rare[:,None]*basis)
    for power in (1.2,2.5,4.75):
        denominator = np.sum(rare**power)+np.sum(reference**power)
        loss = (np.sum(rare**power)-np.sum(np.linalg.eigvalsh(block)**power))/denominator
        missed = np.dot(1-np.sum(basis*basis,axis=1),rare**power)/denominator
        assert 0 <= loss <= power*missed+1e-13
    print(f"one physical block: weighted excess={excess:.8f}, "
          f"compression loss={loss:.8f} <= {power*missed:.8f}")


def three_site_references():
    data_dir = Path(__file__).with_name("mixed_wilson_measure_data")
    def readings(n):
        archive = json.loads((data_dir/f"t{n}.json").read_text())
        _, _, axial, diagonal, mixed = archive["result"]["values"]
        marginal = 2*(1-axial)/3
        pair = 4*mixed/9
        zero = (1+4*axial+4*diagonal)/9
        rays = np.array([pair,3*(marginal-pair),1-3*(marginal-pair),zero])
        # Coordinates of the moments of 1, j, and j(j-1).
        moment = np.array([1.,3*marginal,6*pair])
        return mixed, rays, moment

    d2, rays2, moments2 = readings(2)
    d3, rays3, moments3 = readings(3)
    j = np.arange(4)
    nonnegative = np.column_stack([np.ones(4),j,j*(j-1)])
    optimal = linprog(moments2,A_ub=-nonnegative,b_ub=np.zeros(4),
                      A_eq=[moments3],b_eq=[1.],bounds=[(None,None)]*3)
    if not optimal.success:
        raise RuntimeError(optimal.message)
    ratios = rays2/rays3
    np.testing.assert_allclose(optimal.fun,min(ratios),atol=1e-12)
    bound = np.e*d3/d2*optimal.fun
    print("3^3 Wilson reference ratios (measured central values): "
          f"{np.array2string(ratios,precision=6)}, aE<=1 upper estimate={bound:.6f}")


def coarse_reference_cone():
    """All physical grids have the same positivity cone for these three moments."""
    for q in (2,3,5,8,13):
        cosine = np.cos(2*pi*np.arange(q)/q)
        v = (1-cosine)/(1-min(cosine))
        x,y,z = np.meshgrid(v,v,v,indexing="ij")
        one = x+y+z
        two = x*y+y*z+z*x
        design = np.stack((np.ones_like(x),one,two),axis=-1).reshape(-1,3)
        moments, rays = [], []
        for damping in (.2,1.3):
            density = np.exp(-damping*(one+.7*two))
            density /= density.sum()
            moments.append(density.ravel() @ design)
            first = np.sum(density*one)/3
            pair = np.sum(density*two)/3
            rays.append(np.array([pair,3*(first-pair),1-3*(first-pair),1-2*first+pair]))
        result = linprog(moments[0],A_ub=-design,b_ub=np.zeros(q**3),
                         A_eq=[moments[1]],b_eq=[1.],bounds=[(None,None)]*3)
        assert result.success
        np.testing.assert_allclose(result.fun,min(rays[0]/rays[1]),atol=2e-12)


if __name__ == "__main__":
    weights = np.array([.76,.015,.015,.05,.10,.06])
    for enlargement in (1.,2.,4.):
        cost,_,_ = flow_and_cut(weights,(1,5),enlargement)
        print(f"six labels: receiver capacity x{enlargement}, exact max flow={cost:.7f}")
    finite_spectral_test()
    orbit_polynomial()
    parity_overlap()
    compressed_block_check()
    three_site_references()
    coarse_reference_cone()
    for period in (48,96,192,384):
        visible,with_axes = scalar_shifts(period)
        print(f"P={period}: mixed response / asymptote, visible={visible:.6f}, "
              f"three hidden momentum axes={with_axes:.6f}")
    assert abs(visible-1)<.08 and abs(with_axes-1)<.05
