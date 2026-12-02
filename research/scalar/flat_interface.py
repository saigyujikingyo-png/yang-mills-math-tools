"""Certified Green-integral and flat-interface twist witnesses for three spatial dimensions."""

from fractions import Fraction as Q
from math import ceil, factorial, floor

import numpy as np


def atan_inverse_bounds(q, n=16):
    x = Q(1,q)
    partial = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    next_sum = partial + (-1)**n*x**(2*n+1)/(2*n+1)
    return min(partial,next_sum), max(partial,next_sum)


def pi_bounds():
    a = atan_inverse_bounds(5)
    b = atan_inverse_bounds(239)
    return 16*a[0]-4*b[1], 16*a[1]-4*b[0]


def frequency_bounds(n, scale):
    pi_lo, pi_hi = pi_bounds()
    lower, upper = [], []
    for i in range(n+1):
        z = pi_lo*i/(2*n)
        # |sin(x)-sin(z)| <= |x-z|, and z<=pi/2. Alternate through degree 15.
        sin_lo = sum((-1)**j*z**(2*j+1)/factorial(2*j+1) for j in range(8))
        sin_hi = sin_lo + z**17/factorial(17) + (pi_hi-pi_lo)*i/(2*n)
        lower.append(floor(4*scale*sin_lo**2))
        upper.append(ceil(4*scale*sin_hi**2))
    return np.array(lower,dtype=np.int64), np.array(upper,dtype=np.int64)


def green_enclosure(n=128):
    """Outward Riemann bound on integral 1 / [2 sum_i (1-cos k_i)] in 3D."""
    if not 4 <= n <= 512:
        raise ValueError("Use 4..512 subdivisions per octant axis for the int64 work arrays.")
    scale, inverse_scale = 10**8, 10**7
    lo, hi = frequency_bounds(n,scale)
    # Octant averages. Only a 2D slab is held in memory; total accumulation is Python integer.
    plane_lo = lo[:-1,None]+lo[None,:-1]
    plane_hi = hi[1:,None]+hi[None,1:]
    numerator = scale*inverse_scale
    total_lo = total_hi = 0
    for i in range(n):
        denom = plane_lo+lo[i]
        if i == 0:
            denom[0,0] = numerator
        upper_plane = (numerator+denom-1)//denom
        if i == 0:
            upper_plane[0,0] = 0
        total_hi += int(upper_plane.sum())
        total_lo += int((numerator//(plane_hi+hi[i+1])).sum())
    scale_avg = n**3*inverse_scale
    # Origin cell: bound 1/D(k) by pi^2/(4 |k|^2), integrate on an octant ball.
    return Q(total_lo,scale_avg), Q(total_hi,scale_avg) + Q(11,16*n)


def twist_witness(beta, green_upper):
    """Liminf lower bounds on antipodal correlations and paired log-kernel responses."""
    beta = Q(beta)
    if beta <= 0:
        raise ValueError("Use positive temporal coupling.")
    spin = max(Q(0), 1-4*green_upper/beta)
    adjoint = (4*spin**2-1)/3
    # Full centre projection sums four transverse spin boundary conditions and
    # retains the even sector of longitudinal transfer in each.
    projected = max(Q(0), (adjoint-Q(1,2))/4)
    return spin, spin**2, projected, projected**2


if __name__ == "__main__":
    lower, upper = green_enclosure()
    print("G3_x1e6",floor(lower*10**6),ceil(upper*10**6))
    for beta in map(Q, ("2.6","8","12","64")):
        values = twist_witness(beta,upper)
        print(beta, "spin, centre_mixed_log, projected_spin, projected_mixed_log; lower_x1e6",
              *(floor(v*10**6) for v in values))
