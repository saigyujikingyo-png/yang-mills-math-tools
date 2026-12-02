"""Cyclic Fourier transfer across Wilson slabs and the information in plaquette boundaries."""

from itertools import combinations, product
from math import pi

import numpy as np
from scipy.special import ive

from .link_swap_clusters import haar, mul


def magnetic_square(beta, order):
    """SU(2) square on its Gauss space, in the Haar class-angle quadrature basis."""
    labels = np.arange(1, order+1)
    angle = labels*pi/(order+1)
    transform = np.sqrt(2/(order+1))*np.sin(angle[:, None]*labels)
    electric = (ive(labels, beta)/ive(1, beta))**4
    half_magnet = np.exp(.5*beta*(np.cos(angle)-1))
    weighted = half_magnet[:, None]*transform
    return (weighted*electric) @ weighted.T


def prefix_gains(beta, order, steps=4):
    """Two equal, independent magnetic squares. Read the two far holonomies successively."""
    transfer = magnetic_square(beta, order)
    half_kernel = np.linalg.matrix_power(transfer, steps//2)
    single = half_kernel**2 / np.sum(half_kernel**2)
    original = single[:, None, :, None]*single[None, :, None, :]
    moved = original.swapaxes(2, 3)
    mixture = (original+moved)/2
    score = (original-moved)/(original+moved)
    first_score = (original-moved).sum(axis=3)/(original+moved).sum(axis=3)
    gains = np.array([np.sum(mixture.sum(axis=3)*first_score**2),
                      np.sum(mixture*(score-first_score[..., None])**2)])
    total = np.sum(mixture*score**2)
    np.testing.assert_allclose(sum(gains), total, rtol=2e-14)
    deficit = np.sum((np.sqrt(original)-np.sqrt(moved))**2)/2
    spectrum = np.linalg.eigvalsh(transfer)**steps
    trace_deficit = 2*np.triu(spectrum[:, None]*spectrum, k=1).sum()/spectrum.sum()**2
    np.testing.assert_allclose(deficit, trace_deficit, rtol=4e-7)
    assert deficit <= total*(1+1e-10) and total <= 2*deficit*(1+1e-8)
    return gains, deficit


def product_matrix(matrices):
    value = matrices[0]
    for matrix in matrices[1:]:
        value = value @ matrix
    return value


def fourier_kernels(kernel, shift):
    columns = np.arange(len(shift))
    orbit = []
    while not orbit or np.any(columns != np.arange(len(shift))):
        orbit.append(kernel[:, columns])
        columns = shift[columns]
    return np.fft.fft(np.stack(orbit), axis=0)/len(orbit)


def cyclic_bounds(transfer, shift, lengths):
    transfer = transfer/np.linalg.eigvalsh(transfer)[-1]
    kernels = [np.linalg.matrix_power(transfer, h) for h in lengths]
    sectors = [fourier_kernels(kernel, shift) for kernel in kernels]
    full = np.linalg.matrix_power(transfer, sum(lengths))
    total = np.trace(full)
    half = np.linalg.matrix_power(transfer, sum(lengths)//2)
    probabilities = np.sum(np.abs(fourier_kernels(half,shift))**2,axis=(1,2))/total
    np.testing.assert_allclose(probabilities.sum(), 1.)
    estimates = []
    for k in range(1, len(probabilities)):
        ratios = [np.abs(parts[k])/parts[0].real for parts in sectors]
        for ratio in ratios:
            assert np.max(ratio) <= 1+1e-13
            np.testing.assert_allclose(ratio, ratio.T, atol=1e-13)
        resolved = np.trace(product_matrix([parts[k] for parts in sectors]))/total
        np.testing.assert_allclose(resolved, probabilities[k], rtol=2e-6,atol=1e-24)
        unsigned = np.trace(product_matrix([np.abs(parts[k]) for parts in sectors]))/total
        ordinary_bound = np.trace(product_matrix([kernel*w for kernel,w in zip(kernels,ratios)]))/total
        assert probabilities[k] <= unsigned*(1+2e-6)+1e-24
        assert unsigned <= ordinary_bound*(1+1e-13)
        assert ordinary_bound <= len(probabilities)*unsigned*(1+1e-13)
        estimates.append(ordinary_bound)
        if len(lengths) == 4:
            first, second = sectors[0][k], sectors[1][k]
            signed = first @ second
            majorant = np.abs(first) @ np.abs(second)
            losses = majorant**2-np.abs(signed)**2
            x,z = np.unravel_index(losses.argmax(),losses.shape)
            paths = first[x,:]*second[:,z]
            weights = np.abs(paths)
            phase = np.divide(paths,weights,out=np.zeros_like(paths),where=weights>0)
            two_midpoints = .5*weights @ np.abs(phase[:,None]-phase[None,:])**2 @ weights
            np.testing.assert_allclose(losses[x,z],two_midpoints,rtol=1e-10,
                                       atol=1e-13*np.max(majorant)**2)
            np.testing.assert_allclose(np.sum(np.abs(signed)**2)/total,probabilities[k],
                                       rtol=2e-6,atol=1e-24)
        if len(set(lengths)) == 1:
            m = len(lengths)
            ratio, kernel = ratios[0], kernels[0]
            u = float(np.quantile(ratio, .65))
            restricted = kernel*(ratio > u)
            all_bad = np.trace(np.linalg.matrix_power(restricted,m))/total
            chessboard = (u+(1-u)*all_bad**(1/m))**m
            assert ordinary_bound <= chessboard+1e-13
            for count in range(1,m+1):
                for indices in combinations(range(m), count):
                    joint = np.trace(product_matrix([restricted if i in indices else kernel
                                                      for i in range(m)]))/total
                    assert joint <= all_bad**(count/m)+1e-13
    return probabilities[1:], estimates


def spin_slice():
    sites = np.array(list(product((-1,1), repeat=6)))
    ids = {tuple(x):i for i,x in enumerate(sites)}
    shift = np.array([ids[tuple(np.roll(x,2))] for x in sites])
    half_magnet = .22*(sites*np.roll(sites,1,axis=1)).sum(axis=1)
    transfer = np.exp(.58*(sites @ sites.T)+half_magnet[:,None]+half_magnet[None,:])
    return transfer, shift


def face_disclosure(size):
    """Spatial planes on an ordinary three-torus, with each directed edge read at its base."""
    counts = np.zeros(size,dtype=int)
    for x in product(range(size), repeat=3):
        for i,j in combinations(range(3),2):
            last = max(x[0],(x[0]+int(i==0))%size,(x[0]+int(j==0))%size)
            counts[last] += 1
    np.testing.assert_array_equal(counts,[size**2]+[3*size**2]*(size-2)+[5*size**2])
    assert counts.sum() == 3*size**3
    return counts


def odd_plaquette_features(rng,size,count):
    links = haar(rng,(count,size,size,size,3))
    differences = []
    for i,j in combinations(range(3),2):
        left = mul(links[...,i,:],np.roll(links[...,j,:],-1,axis=i+1))
        right = mul(links[...,j,:],np.roll(links[...,i,:],-1,axis=j+1))
        trace = 2*np.sum(left*right,axis=-1)
        odd = (trace[:,:size//2]-trace[:,size//2:])/np.sqrt(2)
        differences.append(odd.reshape(count,-1))
    return np.concatenate(differences,axis=1)


def signed_square_bounds(beta,order=16,h=2,background_steps=0):
    """One odd plaquette trial state for the two interchangeable SU(2) squares."""
    one = magnetic_square(beta,order)
    half = np.linalg.matrix_power(one,h)
    coupled = np.kron(half,half)
    shifted = np.arange(order**2).reshape(order,order).T.ravel()
    odd = (coupled-coupled[:,shifted])/2
    angles = pi*np.arange(1,order+1)/(order+1)
    vacuum = np.sqrt(2/(order+1))*np.sin(angles)
    loop = np.sqrt(2/(order+1))*np.sin(2*angles)
    trial = (np.kron(vacuum,loop)-np.kron(loop,vacuum))/np.sqrt(2)
    if background_steps:
        dressed = np.linalg.matrix_power(one,background_steps) @ vacuum
        trial *= np.kron(dressed/vacuum,dressed/vacuum)
        trial /= np.linalg.norm(trial)
    propagated = odd @ trial
    gram = propagated @ propagated
    residual = np.sum((odd-np.outer(trial,propagated))**2)
    twice = odd @ odd
    true = np.sum(twice**2)
    lower, upper = gram**2,(gram+residual)**2
    assert lower <= true*(1+2e-13) and true <= upper*(1+2e-13)
    outside = np.sum((twice-np.outer(twice @ trial,trial))**2)
    assert outside <= true-lower+2e-13*true
    assert true-lower <= 2*outside+2e-13*true
    return lower/true,upper/true


def haar_volume_loss(size,batches=36,group_size=12):
    """Unbiased four-slice Haar integral, using four independent groups per batch."""
    rng = np.random.default_rng(116811+size)
    dimension = 3*size**3//2
    estimates = []
    for _ in range(batches):
        features = odd_plaquette_features(rng,size,4*group_size)
        groups = features.reshape(4,group_size,dimension)
        scores = np.array([groups[i] @ groups[(i+1)%4].T/np.sqrt(dimension) for i in range(4)])
        ratio = np.trace(product_matrix(np.abs(scores)))/group_size**4
        estimates.append([np.mean(scores**2),np.mean(scores**4),ratio])
    estimates = np.array(estimates)
    mean = estimates.mean(axis=0)
    stderr = estimates.std(axis=0,ddof=1)/np.sqrt(batches)
    assert np.all(np.abs(mean[:2]-[1.,3.+13/(4*dimension)]) < 8*stderr[:2])
    print(f"{size}^3 Wilson Haar slices, d={dimension}: E(G^4/d^2)={mean[1]:.5f} "
          f"+/- {stderr[1]:.5f}, four-block loss / d={mean[2]:.5f} +/- {stderr[2]:.5f}")
    return mean[2], stderr[2]


if __name__ == "__main__":
    for beta in (.36,.6,1.,3.):
        gains, deficit = prefix_gains(beta,16)
        stable, stable_deficit = prefix_gains(beta,24)
        np.testing.assert_allclose(gains,stable,rtol=1e-7)
        np.testing.assert_allclose(deficit,stable_deficit,rtol=1e-7)
        b = ive(2,beta)/ive(1,beta)
        print(f"SU(2) square pair beta={beta}, H^2={deficit:.8g}, "
              f"block gains / (2 b^16)={gains/(2*b**16)}")
        lo,hi = signed_square_bounds(beta)
        np.testing.assert_allclose([lo,hi],signed_square_bounds(beta,20),rtol=3e-7)
        dressed = signed_square_bounds(beta,background_steps=2)
        print(f"Signed Gram lower / truth={lo:.8f}, upper / truth={hi:.8f}; "
              f"with two-step background: {dressed[0]:.8f}, {dressed[1]:.8f}")
    print("6^3 torus, newly closed elementary squares by plane:",face_disclosure(6))
    ring = magnetic_square(4.,10)
    shift = np.arange(100).reshape(10,10).T.ravel()
    for lengths in ((2,3,3,2),(2,)*6):
        prob, bound = cyclic_bounds(np.kron(ring,ring),shift,lengths)
        print(f"SU(2) square pair, h={lengths}: odd probability={prob[0]:.9g}, "
              f"ordinary product bound={bound[0]:.9g}")
    for lengths in ((2,3,3,2),(2,)*6):
        prob, bound = cyclic_bounds(*spin_slice(),lengths)
        print(f"Three cyclic sectors, h={lengths}: nonzero probabilities={prob}, "
              f"ordinary product bounds={np.array(bound)}")
    for size in (6,8):
        haar_volume_loss(size)
