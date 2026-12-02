"""Deterministic checks for the full 4D spatially periodic Dirichlet slab."""

from collections import Counter
from fractions import Fraction as Q
import math


def classical_center(length, time, phi):
    """Fixed finite slab, beta -> infinity before changing length or time."""
    if length < 3 or time < 4 or time % 2 or not 0 <= phi < math.pi:
        raise ValueError("Require L>=3, even T>=4 and 0<=phi<pi.")
    return math.sin(phi/(2*length*time))**2 / 3


def incident_types(t, mu):
    """Neighboring links of one interior link, aggregated over spatial translations."""
    result = Counter()
    if mu == 0:
        result[t,0] = 6
        for i in (1,2,3):
            result[t,i] = result[t+1,i] = 2
    else:
        result[t,mu] = 4
        result[t-1,mu] = result[t+1,mu] = 1
        result[t,0] = result[t-1,0] = 2
        for i in (1,2,3):
            if i != mu:
                result[t,i] = 4
    return result


def center_oscillations(time):
    """Per-link oscillations summed over the spatial support of the probe."""
    h = time//2
    coeffs = Counter()
    for i in (1,2,3):
        for t in (h-1,h):
            coeffs[t,0] += Q(4,12)
            coeffs[t,i] += Q(2,12)
            coeffs[t+1,i] += Q(2,12)
        for j in range(i+1,4):
            coeffs[h,i] += Q(4,6)
            coeffs[h,j] += Q(4,6)
    return coeffs


def strong_bound(length, time, beta, phi=Q(2), terms=80):
    """Certified upper bounds for the central scalar boundary response.

    Bound tanh(beta x) by beta x. The diffuse temporal profile is summed
    by integer walk counts. The alternate gauge puts the twist on a seam.
    """
    beta, phi = Q(beta), Q(phi)
    rho = 18*beta
    if length<3 or time<6 or time%2 or beta<=0 or rho>=1 or not 0<=phi<math.pi or terms<1:
        raise ValueError("Outside the single-link sufficient domain.")
    types = [(t,mu) for t in range(time) for mu in range(4) if t>0 or mu==0]
    neighbors = {i:incident_types(*i) for i in types}
    walks = {i:neigh.get((time,1),0) for i,neigh in neighbors.items()}
    probe = center_oscillations(time)
    small_angle = min(Q(1), phi/(2*length))
    weight = small_angle*beta
    partial = Q(0)
    for _ in range(terms):
        partial += weight*sum(c*walks[i] for i,c in probe.items())
        walks = {i:sum(count*walks.get(j,0) for j,count in neigh.items()) for i,neigh in neighbors.items()}
        weight *= beta
    tail = 8*small_angle*rho**(terms+1)/(1-rho)
    seam_distance = time//2 + length//2 - 1
    seam = 8*min(Q(1),phi/2)*rho**seam_distance/(1-rho)
    return partial + tail, seam


if __name__ == "__main__":
    print("L T  classical_center(phi=2)  diffuse_strong_bound(beta=1/32)  seam_bound")
    for L in (4,8,16):
        for T in (6,10,18):
            profile, seam = strong_bound(L,T,Q(1,32))
            print(L,T,format(classical_center(L,T,2),".10g"),format(float(profile),".8g"),
                  format(float(seam),".8g"))
