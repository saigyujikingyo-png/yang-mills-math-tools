"""Outward bounds for a spatial Wilson link in a one-slice time-gauge bridge."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json

from columns.certificate import bessel, exp_upper


def outward(value, digits, up=False):
    grid = 10**digits
    return F(-((-grid*value).__floor__()) if up else (grid*value).__floor__(), grid)


def sqrt_upper(value):
    grid = 10**16
    return F(isqrt((value*grid**2).__floor__()) + 1, grid)


def partition(h):
    lo, hi = bessel(1, h)
    return 2*lo/h, 2*hi/h


def flat(beta):
    # The bounded observable exp[3 beta (tr(UW*)/2 - 1)] sees all twelve changes.
    a = 3*beta
    def ratio(k):
        num, den = partition(k*beta+a), partition(k*beta)
        return num[0]/den[1], num[1]/den[0]
    high, low = ratio(6), ratio(4)
    exp_lower = sum_exponential(a, 90)
    response = (12*(high[0]-low[1])/exp_upper(a), 12*(high[1]-low[0])/exp_lower)
    assert response[0] > F(131,100)
    def character_jump(j):
        def mean(k):
            num,den = bessel(j+1,k*beta),bessel(1,k*beta)
            return num[0]/den[1],num[1]/den[0]
        hi,lo = mean(6),mean(4)
        return hi[0]-lo[1],hi[1]-lo[0]
    fundamental = character_jump(1)
    third = character_jump(3)
    # cos(3 theta)=(chi_3-chi_1)/2; both traces use the same temporal plaquette.
    tripled = (3*(4*third[0]-2*fundamental[1]),3*(4*third[1]-2*fundamental[0]))
    assert tripled[0] > F(137,100)
    def bounds(pair):
        return [str(outward(pair[0],9)),str(outward(pair[1],9,True))]
    return {"smooth_exponential":bounds(response),"single_plaquette_three_windings":bounds(tripled),
            "single_plaquette_one_winding":bounds([6*v for v in fundamental])}


def sum_exponential(x, terms):
    term = total = F(1)
    for k in range(1,terms+1):
        term *= x/k
        total += term
    return total


def bridge(beta):
    # Conditional variance of |U_0-mean| on the Haar hemisphere opposite the mean.
    pi_lo = F(333,106)
    half_variance = (F(1,4)-16/(9*pi_lo**2))/2
    h = 6*beta
    haar_fraction = 1/(exp_upper(h)*partition(h)[1])
    mad = sqrt_upper(F(1,4)-haar_fraction*half_variance)
    influence = beta*mad
    assert 14*influence < 1
    rho = 2*influence/(1-12*influence)
    return {"row_per_neighbour_upper":str(outward(influence,12,True)),
            "endpoint_discrepancy_upper":str(outward(rho,12,True)),
            "relative_variance_lower":str(outward(1-rho*rho,12))}


def geometry(side):
    # x=1, z=3 in signed steps; the test path detours two sites in x.
    origin = (0,0,0)
    def path(start, steps):
        x = list(start)
        edges = []
        for step in steps:
            axis = abs(step)-1
            if step < 0:
                x[axis] = (x[axis]-1)%side
            edges.append((tuple(x),axis))
            if step > 0:
                x[axis] = (x[axis]+1)%side
        return tuple(x),edges
    target, central = path(origin,[3])
    neighbours = []
    for axis,sign in product((1,2),(-1,1)):
        end, edges = path(origin,[sign*axis,3,-sign*axis])
        assert end == target
        neighbours.extend(edges)
    end,test = path(origin,[-3,1,1,3,3,3,-1,-1,-3])
    assert end == target and len(set(neighbours)) == 12
    assert not set(test).intersection(neighbours+central)


def main():
    for side in (4,5,6,7,8):
        geometry(side)
    result = {"flat_first_order":{str(b):flat(F(b)) for b in ("2.299188","2.510363")},
              "full_bridge":{str(b):bridge(b) for b in (F(31,400),F(1,7),F(73,500))}}
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
