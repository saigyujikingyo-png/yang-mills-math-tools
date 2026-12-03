"""Uniform original-Wilson color lower bound for the one-slice magnetic shear."""
from fractions import Fraction as Q
from math import ceil, factorial
import json


def partition_derivatives(r):
    # Z = sum (r^2/4)^j/[j!(j+1)!] for the Haar law on the unit 3-sphere.
    # At j >= 40 and 0 <= r <= 16 all successive term ratios for the
    # three series are < 1/2, including the two derivative factors.
    assert 0 <= r <= 16
    out = []
    for d in range(3):
        terms = [Q(factorial(2*j),factorial(2*j-d)*4**j*factorial(j)*factorial(j+1))*r**(2*j-d)
                 for j in range(42) if 2*j >= d]
        low = sum(terms[:-1])
        out.append((low, low+2*terms[-1]))
    return out


def lower_decimal(x, digits):
    scale = 10**digits
    return Q((scale*x).__floor__(),scale)


def leaf(beta):
    radius = 6*beta
    covariance = Q(1,4)
    for j in range(1,ceil(16*radius)+1):
        r = Q(j,16)
        z,first,second = partition_derivatives(r)
        radial = second[0]/z[1]-(first[1]/z[0])**2
        transverse = first[0]/(r*z[1])
        covariance = min(covariance,radial,transverse)
    # Density comparison at the nearest grid point costs exp(-2/32) >= 15/16.
    covariance = lower_decimal(Q(15,16)*covariance,12)
    z,first,_ = partition_derivatives(radius)
    unique_staple = lower_decimal(1-(first[1]/z[0])**2,12)
    lower = lower_decimal(covariance*unique_staple/2,12)
    assert lower > 0
    return {"beta":str(beta),"all_fields_covariance_lower":str(covariance),
            "unique_staple_variance_lower":str(unique_staple),
            "unnormalized_bare_shear_bridge_lower":str(lower), "rounded_down_decimal":float(lower)}


if __name__=="__main__":
    print(json.dumps([leaf(Q(2299188,10**6)),leaf(Q(2510363,10**6))],indent=2))
