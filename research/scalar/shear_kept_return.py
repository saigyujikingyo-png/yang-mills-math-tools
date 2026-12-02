"""Certified finite return witnesses for the fixed magnetic sign-source control."""

from fractions import Fraction as F
from functools import cache
from math import ceil, floor

from .flat_interface import pi_bounds
from .local_cost import exp_bounds
from .mixed_paired_cold_sewing import asin_bounds


GRID = 10**35


def rounded(lo, hi):
    return F(floor(lo*GRID), GRID), F(ceil(hi*GRID), GRID)


@cache
def sign_moment(n):
    if n == 0:
        return F(1), F(1)
    # Each exp(-1/2^k) is enclosed once; integer powers give lag n.
    lo, hi = F(0), F(1,64**20)
    for k in range(1,21):
        x, y = exp_bounds(F(1,2**k))
        a,b = rounded(1/y,1/x)
        w = F(63,64**k)
        lo += w*a**n
        hi += w*b**n
    lo, hi = rounded(lo,hi)
    pi_l,pi_h = pi_bounds()
    return rounded(2*asin_bounds(lo,48)[0]/pi_h,2*asin_bounds(hi,48)[1]/pi_l)


def returns(last):
    c = [sign_moment(n) for n in range(last+1)]
    u = [(F(0),F(0))]
    for n in range(1,last+1):
        lo = c[n][0]-sum(u[j][1]*c[n-j][1] for j in range(1,n))
        hi = c[n][1]-sum(u[j][0]*c[n-j][0] for j in range(1,n))
        assert hi >= 0
        u.append(rounded(max(lo,F(0)),hi))
    return u


def audit():
    # Cover two specified starts and all path lengths >=3, using a geometric union.
    rate = F(7,100)
    eps = 2*rate**3/(1-rate)
    u = returns(19)
    for target,order in ((F(3,4),4),(F(4,5),8)):
        j = order
        norm,energy = u[2*j+2],u[2*j+3]
        raw_lower = energy[0]/norm[1]
        lower = (1-eps)*energy[0]-target*norm[1]
        assert norm[0] > 0 and lower > 0
        print("q",target,"j",j,"original Rayleigh >",floor(raw_lower*10**8)/10**8,
              "unnormalized kept violation >",floor(lower*10**12)/10**12)
    print("two-start relative loss at lengths >=3",eps)


if __name__ == "__main__":
    audit()
