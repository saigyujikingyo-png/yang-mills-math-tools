"""Fixed final time, consistent positive bridges, and the two measured Wilson sectors."""

import json
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np
from scipy.stats import t as student


def shift_transfer(q):
    # Regular orbit, an orbit on one axis only, and a translation-fixed point.
    # The last two make different labels coincide at the same slice.
    size = q*q+q+1
    group = []
    for dx,dy in product(range(q),repeat=2):
        shift = [((x+dx)%q)*q+(y+dy)%q for x,y in product(range(q),repeat=2)]
        shift.extend(q*q+(x+dx)%q for x in range(q))
        shift.append(size-1)
        group.append(np.asarray(shift))
    identity = np.eye(size)
    rng = np.random.default_rng(352)
    columns = rng.uniform(.1,1.,(size,6))
    mixing = columns @ columns.T
    mixing = np.mean([mixing[np.ix_(g,g)] for g in group],axis=0)
    transfer = identity+.28*mixing/np.linalg.norm(mixing,2)
    transfer += .12*(identity[group[q]]+identity[group[q]].T)
    transfer += .07*(identity[group[1]]+identity[group[1]].T)
    eigenvalues = np.linalg.eigvalsh(transfer)
    assert eigenvalues[0]>0 and transfer.min()>0
    return transfer/eigenvalues[-1], group


def verify_bridges(n, q=3, four_corners=False):
    transfer, group = shift_transfer(q)
    size = len(transfer)
    labels = list(product(range(2 if four_corners else q), repeat=2))
    shifts = [group[q*x+y] for x,y in labels]
    prior = np.full(len(labels), 1/len(labels))
    if four_corners:
        score0 = np.array([(-1)**(x+y) for x,y in labels])
        variance0 = 1.
    else:
        score0 = np.array([(q*(x==0)-1)*(q*(y==0)-1) for x,y in labels])
        variance0 = (q-1)**2
    # Column z is a point mass at g(z); for q>2 the soft kernel is asymmetric.
    identity = np.eye(size)
    atoms = [identity[shift].T for shift in shifts]
    plus = sum(weight*atom for weight,atom in zip(prior,atoms))
    minus = sum(weight*score*atom for weight,score,atom in zip(prior,score0,atoms))
    kernels = [np.linalg.matrix_power(transfer,b) for b in range(n+1)]
    positive = [kernel @ plus for kernel in kernels]
    signed = [kernel @ minus for kernel in kernels]
    normalization = np.trace(plus.T @ positive[n])
    prior_mass = np.array([p*positive[n][shift,np.arange(size)].sum()/normalization
                           for p,shift in zip(prior,shifts)])
    np.testing.assert_allclose([prior_mass.sum(),prior_mass@(score0**2)],[1,variance0])
    if four_corners and q>2:
        assert not np.allclose(plus,plus.T)
    elif not four_corners:
        np.testing.assert_allclose(prior_mass,prior)
    bmax = n//2
    endpoints = sorted(set([0,1,(bmax+1)//2,bmax]))
    variance = variance0
    retained = 1.
    for b,c in zip(endpoints[:-1],endpoints[1:]):
        outer = positive[c]*positive[n-c]/normalization
        observed = signed[c]/positive[c]
        mass = np.zeros_like(outer)
        loss = 0.
        for y,z in np.ndindex(outer.shape):
            if b == 0:
                positions = np.array([shift[z] for shift in shifts])
                cond = kernels[c][y,positions]*prior/positive[c][y,z]
                scores = score0
            else:
                positions = np.arange(size)
                cond = kernels[c-b][y]*positive[b][:,z]/positive[c][y,z]
                scores = signed[b][:,z]/positive[b][:,z]
            np.testing.assert_allclose([cond.sum(),cond@scores],[1,observed[y,z]],
                                       atol=1e-13)
            np.add.at(mass[:,z],positions,outer[y,z]*cond)
            differences = scores[:,None]-scores[None,:]
            loss += .5*outer[y,z]*np.einsum("i,j,ij->",cond,cond,differences**2)
        np.testing.assert_allclose(mass,positive[b]*positive[n-b]/normalization,atol=1e-14)
        next_variance = np.sum(outer*observed**2)
        np.testing.assert_allclose(variance-loss,next_variance,atol=2e-13)
        retained *= 1-loss/variance
        variance = next_variance
    central_loss = 0.
    if n%2:
        b = bmax
        ratio = signed[b]/positive[b]
        for z in range(size):
            measure = positive[b][:,z,None]*transfer*positive[b][None,:,z]/normalization
            diff = ratio[:,z,None]-ratio[None,:,z]
            central_loss += .5*np.sum(measure*diff**2)
        retained *= 1-central_loss/variance
    exact = np.trace(minus.T @ signed[n])/normalization
    np.testing.assert_allclose(variance0*retained,exact,rtol=1e-11,atol=2e-14)
    method = "four translated slices" if four_corners else "character projections"
    print(f"{method}, {size}-state kernel, N={n}: endpoint ratio={exact:.9f}, "
          f"retained initial variance={retained:.9f}, odd central loss={central_loss:.8f}")


def wilson_strong_coupling_bound():
    size = 6**3
    beta = Fraction(1, 256)
    exponent = 24*beta*size
    subdivisions = 4096
    # e^x <= (1-x/m)^(-m) when 0<=x<m.
    retention = (1-exponent/subdivisions)**(-subdivisions)*(beta/4)**8
    assert retention < Fraction(6,10**16)
    print(f"actual 6^3 Wilson, beta=1/256: all post-initial dynamic steps "
          f"retain at most {float(retention):.5e} per step (rational certificate)")
    large_volume = 4000**3
    beta = Fraction(1,100000)
    # e^(2 beta) <= 1/(1-2 beta). Each component surviving Gauss has >=4 edges.
    edge_bound = 36*(1/(1-2*beta)-1)
    assert edge_bound < 1
    sum_weights = large_volume*edge_bound**4/(1-edge_bound)
    assert sum_weights <= Fraction(1,20)
    ratio = Fraction(10,9)
    assert (ratio**3-1)**2 == Fraction(73441,531441) < Fraction(1,7)
    print(f"actual 4000^3 Wilson, beta=1e-5: component sum <= {float(sum_weights):.6f}, "
          "all dynamic steps retain less than 1/7 per step (rational certificate)")


def measured_soft_variance(result):
    x, diagonal, deficit = result["values"][2:]
    denominator = 1+2*x+diagonal
    gradient = np.array([-2*deficit/denominator**2,-deficit/denominator**2,1/denominator])
    covariance = np.asarray(result["covariance"])[2:,2:]
    return deficit/denominator, np.sqrt(gradient @ covariance @ gradient)


def measured_step_losses(data):
    # In each even circle one fine step has the same physical thickness 1/(8 Tc).
    # Two one-sided 97.5% component bounds yield a 95% working simultaneous bound.
    for time in (4,6):
        sample = json.loads((data/f"refine-t{time}.json").read_text())
        degrees = min(len(path["per_chain"]) for path in sample["paths"])-1
        mean, error = measured_soft_variance(sample["result"])
        upper = min(1., mean+student.ppf(.975,degrees)*error)
        assert upper > 0
        segments = time//2
        largest_loss = 1-upper**(1/segments)
        average_loss = (1-upper)/segments
        print(f"matched 6^3 Wilson, N={time}, four-corner variance {mean:.8f} ± {error:.8f}: "
              f"joint working upper={upper:.8f}, largest step loss >= {largest_loss:.6f}, "
              f"uniformly chosen step mean loss >= {average_loss:.6f}")


if __name__ == "__main__":
    for time, four in product((2,3,8,9,13),(False,True)):
        verify_bridges(time, four_corners=four)
    wilson_strong_coupling_bound()
    data = Path(__file__).with_name("mixed_wilson_measure_data")
    for time in (2,3):
        result = json.loads((data/f"t{time}.json").read_text())["result"]
        kept = result["D_over_p_xy_zero"]/9
        error = result["se_D_over_p_xy_zero"]/9
        soft, soft_error = measured_soft_variance(result)
        print(f"actual 3^3 Wilson, N={time}: fraction of initial variance "
              f"retained, projections={kept:.8f} ± {error:.8f}, "
              f"four corners={soft:.8f} ± {soft_error:.8f}")
    measured_step_losses(data)
