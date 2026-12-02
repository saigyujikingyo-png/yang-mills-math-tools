"""Certified all-coupling scalar benchmark on a single dynamical Wilson square."""

from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, floor, isqrt, lcm

import numpy as np
from scipy.linalg import eigh_tridiagonal


def root_bounds(value, scale=10**14):
    """Rational enclosure for a nonnegative square root."""
    if value < 0:
        raise ValueError("Expected a nonnegative square.")
    n = isqrt(value.numerator*scale**2//value.denominator)
    return Q(n,scale), Q(n+1,scale)


def sturm_count(diagonal, off, threshold):
    """Count eigenvalues below a rational point using tridiagonal integer minors."""
    shifted = [v-threshold for v in diagonal]
    scale = lcm(off.denominator, *(v.denominator for v in shifted))
    off_square = int(off*scale)**2
    previous, current = 0, 1
    negative, changes = False, 0
    for value in shifted:
        previous, current = current, int(value*scale)*current-off_square*previous
        if current:
            changes += negative != (current < 0)
            negative = current < 0
    if current == 0:
        raise ArithmeticError("The proposed Sturm endpoint is an eigenvalue.")
    return changes


def enclosed_ritz(diagonal, off, count=3):
    floats = np.asarray(diagonal,dtype=float)
    values, vectors = eigh_tridiagonal(floats, np.full(len(floats)-1,float(off)),
                                       select="i", select_range=(0,count-1))
    grid = 10**9
    intervals = []
    for j, val in enumerate(values):
        lo, hi = Q(floor(val*grid)-1,grid), Q(ceil(val*grid)+1,grid)
        if sturm_count(diagonal,off,lo) != j or sturm_count(diagonal,off,hi) != j+1:
            raise ArithmeticError("The proposed Ritz interval failed its integer check.")
        intervals.append((lo,hi))
    return intervals, vectors


def apply_plaquette(vec):
    """Multiply a finite character polynomial by Tr(U)/2, retaining its new mode."""
    padded = [Q(0), *vec, Q(0), Q(0)]
    return [(padded[i]+padded[i+2])/2 for i in range(len(vec)+1)]


def dot(left, right):
    return sum(x*y for x,y in zip(left,right))


def trial_state_error(vec, levels, index, coupling):
    """L2 distance, up to a phase, from a normalized trial state to its eigenstate."""
    action = [-coupling*p for p in apply_plaquette(vec)]
    for n,x in enumerate(vec):
        action[n] += 2*n*(n+2)*x
    norm = dot(vec,vec)
    energy = dot(vec,action)/norm
    residual = [hv-energy*v for hv,v in zip(action, [*vec,0])]
    separation = levels[index+1][0]-energy
    if index:
        separation = min(separation, energy-levels[index-1][1])
    if separation <= 0:
        raise ArithmeticError("Trial energy is not separated from both neighbours.")
    return root_bounds(2*dot(residual,residual)/norm)[1]/separation


@lru_cache(None)
def square_certificate(coupling, cutoff=None):
    coupling = Q(coupling)
    if coupling < 0:
        raise ValueError("Use nonnegative magnetic coupling.")
    if coupling == 0:
        return ((Q(6),Q(6)), (Q(1,4),Q(1,4)), Q(1))
    size = isqrt(ceil(coupling))+18 if cutoff is None else cutoff
    if size < 4:
        raise ValueError("Keep at least four modes.")
    diagonal = [Q(2*n*(n+2)) for n in range(size)]
    off = -coupling/2
    # n=0,1,2 are three variational trial modes with largest energy <=16+lambda.
    upper = 16+coupling
    separation = 2*size*(size+2)-coupling-upper
    if separation <= 0:
        raise ValueError("Increase the cutoff to separate the omitted tail.")
    lower_diagonal = diagonal.copy()
    lower_diagonal[-1] -= off**2/separation
    lower, _ = enclosed_ritz(lower_diagonal,off)
    upper, vectors = enclosed_ritz(diagonal,off)
    levels = [(lo[0],hi[1]) for lo,hi in zip(lower,upper)]

    # Floating eigenvectors only choose integer trial vectors. Every quantity
    # used thereafter is rational, including their full-space residual norms.
    ground, excited = [[Q(int(round(x*10**14))) for x in vec] for vec in vectors.T[:2]]
    ground_error = trial_state_error(ground,levels,0,coupling)
    excited_error = trial_state_error(excited,levels,1,coupling)
    pg = apply_plaquette(ground)
    norm_g, norm_e = dot(ground,ground), dot(excited,excited)
    variance = dot(pg,pg)/norm_g - (dot(ground,pg)/norm_g)**2
    variance_interval = (variance-6*ground_error, variance+6*ground_error)
    overlap = root_bounds(dot(excited,pg)**2/(norm_g*norm_e))[0]
    weight_min = max(Q(0),overlap-ground_error-excited_error)**2/variance_interval[1]
    gap = levels[1][0]-levels[0][1], levels[1][1]-levels[0][0]
    return gap, variance_interval, weight_min


if __name__ == "__main__":
    for lam in (1,4,16,64,256,1024):
        gap, variance, weight = square_certificate(lam)
        print(lam, "gap_x1e6", floor(gap[0]*10**6), ceil(gap[1]*10**6),
              "lambda_var_x1e6", floor(lam*variance[0]*10**6), ceil(lam*variance[1]*10**6),
              "weight_min_x1e6", floor(weight*10**6))
