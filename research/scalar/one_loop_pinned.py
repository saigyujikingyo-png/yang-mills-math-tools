"""Certified single-plaquette Wilson bridge bounds and separate folded-link quadrature."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, lcm

import numpy as np
from scipy.linalg import svdvals


UNIT = 1 << 112


@lru_cache(maxsize=None)
def bessel_interval(beta, n):
    """Positive rational series stopped with a geometric upper remainder."""
    half = beta / 2
    term = half**n / factorial(n)
    total = term
    for k in range(1, 350):
        term *= half**2 / (k * (k+n))
        total += term
        ratio = half**2 / ((k+1) * (k+n+1))
        if ratio < 1 and term * ratio / (1-ratio) < total / (UNIT**2):
            return total, total + term * ratio / (1-ratio)
    raise ArithmeticError("increase the positive-series limit")


def character_weight(beta, j, fourth=False):
    a, b = bessel_interval(beta, j+1)
    c, d = bessel_interval(beta, 1)
    low, high = a/d, b/c
    if fourth:
        return low**4, high**4
    return (j+1)*low, (j+1)*high


def lower_dyad(interval):
    lo, hi = interval
    v = (lo*UNIT).__floor__()
    assert 0 <= lo - F(v, UNIT) and hi - F(v, UNIT) < F(2, UNIT)
    return v


def tail_bound(beta, cutoff):
    _, high = character_weight(beta, cutoff+1, fourth=True)
    ratio = beta**4 / (16 * (cutoff+2)**2 * (cutoff+3)**2)
    assert ratio < 1
    return (cutoff+2)**2 * high / (1-ratio)


def odd_even(beta, cutoff):
    odd_hi, even_lo = F(0), F(0)
    for j in range(cutoff+1):
        lo, hi = character_weight(beta, j, fourth=True)
        if j % 2:
            odd_hi += (j+1)**2 * hi
        else:
            even_lo += (j+1)**2 * lo
    return (odd_hi + tail_bound(beta, cutoff)) / even_lo


def bernstein_characters(degree, cutoff):
    """Columns are exact Bernstein coefficients of U_j(2u-1), times den."""
    assert degree >= cutoff
    polys = [[1], [-2, 4]]
    for j in range(2, cutoff+1):
        above, below = polys[j-1], polys[j-2]
        z = [0]*(j+1)
        for k, c in enumerate(above):
            z[k] -= 2*c
            z[k+1] += 4*c
        for k, c in enumerate(below):
            z[k] -= c
        polys.append(z)
    den = lcm(*(comb(degree, k) for k in range(cutoff+1)))
    coeff = np.empty((degree+1,cutoff+1),dtype=object)
    for i in range(degree+1):
        basis = [comb(i,k) * (den//comb(degree,k)) for k in range(min(i,cutoff)+1)]
        for j in range(cutoff+1):
            coeff[i,j] = sum(c*b for c,b in zip(polys[j],basis))
            if i in (0,degree):
                assert coeff[i,j] == den*(j+1)*((-1)**j if i == 0 else 1)
    return den, coeff


def max_cross_ratio(a):
    """Exact extremum for a positive matrix, with a shortcut when TP2 holds."""
    assert a.min() > 0
    if np.all(a[:-1,:-1]*a[1:,1:] >= a[1:,:-1]*a[:-1,1:]):
        return F(a[0,0]*a[-1,-1], a[0,-1]*a[-1,0]), True
    rows = a.tolist()
    maximum = F(1)
    for i, left in enumerate(rows):
        for right in rows[:i]:
            low = high = 0
            for j in range(1,len(left)):
                if left[j]*right[low] < left[low]*right[j]:
                    low = j
                if left[j]*right[high] > left[high]*right[j]:
                    high = j
            maximum = max(maximum, F(left[high]*right[low],left[low]*right[high]))
    return maximum, False


def ceiling_dyad(x):
    return F(-(-x * UNIT).__floor__(), UNIT)


def magnetized(beta_t, beta_s, steps, cutoff, degree):
    d = [lower_dyad(character_weight(beta_t,j,True)) for j in range(cutoff+1)]
    mult = [lower_dyad(character_weight(beta_s,j)) for j in range(2*cutoff+1)]
    # chi_i chi_j = sum chi_k, in unit steps in spin (two in highest weight).
    gram = np.array([[sum(mult[abs(i-j):i+j+1:2]) for j in range(cutoff+1)]
                     for i in range(cutoff+1)],dtype=object)
    diag = np.array(d,dtype=object)
    middle = np.diag(diag)
    for _ in range(1,steps):
        middle = (middle @ gram) * diag[None,:]
    den, bern = bernstein_characters(degree,cutoff)
    a = bern @ middle @ bern.T
    assert np.array_equal(a,a.T)
    denominator = den**2 * UNIT**(2*steps-1)
    amin = F(a.min(),denominator)
    diameter, tp = max_cross_ratio(a)
    # Exact absolute error of the full central kernel before end magnetic factors.
    error_link = ceiling_dyad(tail_bound(beta_t,cutoff)) + F(2,UNIT)*sum((j+1)**2 for j in range(cutoff+1))
    size = sum(F(v,UNIT)*(j+1)**2 for j,v in enumerate(d))
    error = steps*error_link*(size+error_link)**(steps-1) + (steps-1)*F(2,UNIT)*size**steps
    delta = error / amin
    assert delta < 1
    cross = diameter * ((1+delta)/(1-delta))**2
    return cross, amin, delta, tp


def ceiling_q(cross, denom=1000000):
    """Return rational p with cross <= ((1+p)/(1-p))^2, by integer tests."""
    low, high = 0, denom
    while high-low > 1:
        mid = (low+high)//2
        if cross.numerator*(denom-mid)**2 <= cross.denominator*(denom+mid)**2:
            high = mid
        else:
            low = mid
    return F(high,denom)


def ceiling_sqrt(squared, denom=1000000):
    low, high = 0, denom
    assert squared <= 1
    while high - low > 1:
        mid = (low+high)//2
        if squared.numerator*denom**2 <= squared.denominator*mid**2:
            high = mid
        else:
            low = mid
    return F(high,denom)


def certificate():
    results = {}
    odd_uniform = tail_bound(F(3),15) + sum((j+1)**2*character_weight(F(3),j,True)[1]
                                            for j in range(1,16,2))
    assert odd_uniform <= F(416859,1000000)
    print("all 0 <= beta_t <= 3, any magnetic weights: c_1 <= 0.416859")
    print("beta    b degree     q bound     min Bernstein   rel error   TP2 coefficients")
    for literal, steps, cutoff, degree in CASES:
        beta = F(literal)
        q = odd_even(beta,cutoff)
        assert q < 1
        lo, hi = 0, 1
        # Use dyadic enclosures in this optional comparison to keep integer powers modest.
        if literal in ("2.299188","3","4","5","6","8","10"):
            q_upper = F((q*10**10).__ceil__(), 10**10)
            while q_upper**hi >= F(1,2):
                hi *= 2
            while hi-lo > 1:
                mid = (lo+hi)//2
                if q_upper**mid < F(1,2):
                    hi = mid
                else:
                    lo = mid
            print("  arbitrary magnetic weights:",literal,"q <=",f"{float(q_upper):.10f}","sufficient b",hi)
        if steps==1:
            certified = F((q*10**6).__ceil__(),10**6)
            print(literal,steps,"closed form",f"{float(certified):.6f}")
        else:
            cross, amin, delta, tp = magnetized(beta,beta,steps,cutoff,degree)
            certified = ceiling_q(cross)
            print(literal,steps,degree,f"{float(certified):.6f}",f"{float(amin):.3e}",
                  f"{float(delta):.3e}",tp)
        assert certified < F(1,2)
        target = 1 if beta <= 6 else 2
        cross2, _, delta2, _ = magnetized(beta,beta,2*target,cutoff,degree)
        q2 = ceiling_q(cross2,denom=10**10)
        tighter = ceiling_sqrt(q2*(1+q2)/(1-q2)**2)
        assert tighter < F(1,2)
        near = {"2.299188": F("0.016"), "6": F("0.0008")}
        radius = F("0.008") if beta >= 8 else near.get(literal)
        if radius is not None:
            nearby = q2 + (10*target-1)*radius
            assert 4*nearby*(1+nearby) < (1-nearby)**2
        print("  true shared outer pin:",literal,"b",target,"q_2b",f"{float(q2):.10f}",
              "c_b <=",f"{float(tighter):.6f}","relative error",f"{float(delta2):.3e}")
        results[literal] = (float(q2), float(tighter))
    return results


def quadrature(beta, steps, order):
    theta = np.pi*np.arange(1,order+1)/(order+1)
    nodes, weights = np.cos(theta), 2*np.sin(theta)**2/(order+1)
    pins = np.linspace(-1,1,7)
    x = np.concatenate((nodes,pins))
    radial = np.sqrt(1-x*x)
    arg = beta * np.outer(radial,radial)
    sinc = np.ones_like(arg)
    np.divide(np.sinh(arg),arg,out=sinc,where=arg!=0)
    z = weights@np.exp(beta*nodes)
    one = np.exp(beta*np.outer(x,x))*sinc/z
    assert np.max(abs(one[:,:order]@weights-1)) < 3.e-13
    def join(a, measure, b):
        return (a[:,:order]*measure) @ b[:order,:]
    two = join(one,weights,one)
    four = join(two,weights,two)
    mu = np.exp(beta*nodes)*weights/z
    block = four
    for _ in range(1,steps):
        block = join(block,mu,four)
    # Each outer pin is a true Wilson slice. End-only half-weights cancel.
    hg = []
    for i in range(len(pins)):
        for j in range(i+1):
            a = block[order+i,:order]*mu
            b = block[:order,order+j]*mu
            joint = a[:,None]*block[:order,:order]*b[None,:]
            norm = joint / np.sqrt(np.outer(joint.sum(axis=1),joint.sum(axis=0)))
            singular = svdvals(norm)
            assert abs(singular[0]-1) < 3.e-14
            hg.append((singular[1],pins[i],pins[j]))
    # Corner cross-ratio also compares to the certified character calculation.
    def corners(kernel):
        idx = [order,order+len(pins)-1]
        c = kernel[np.ix_(idx,idx)]
        r = np.sqrt(c[0,0]*c[1,1]/(c[0,1]*c[1,0]))
        return (r-1)/(r+1)
    return corners(block), corners(join(block,mu,block)), max(hg)


CASES = (("2.299188",1,14,30),("3",1,15,30),("4",2,16,40),
         ("5",2,17,45),("6",2,18,50),("8",2,20,64),("10",2,22,80),
         ("12",3,24,90),("15",3,26,104),("20",3,30,130))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("certify","quadrature","all"),nargs="?",default="all")
    args = parser.parse_args()
    certificates = certificate() if args.mode in ("all","certify") else {}
    if args.mode in ("all","quadrature"):
        print("beta b  b-step and 2b-step corner coefficients   sampled HGR and a pin pair")
        for literal, _, _, _ in CASES:
            steps = 1 if F(literal) <= 6 else 2
            low = quadrature(float(literal),steps,32)
            high = quadrature(float(literal),steps,64)
            assert abs(low[0]-high[0]) < 2.e-9
            assert abs(low[1]-high[1]) < 2.e-9
            assert abs(low[2][0]-high[2][0]) < 1.e-9
            if literal in certificates:
                q2, upper = certificates[literal]
                assert -1.e-11 < q2 - high[1] < 2.e-9
                assert high[2][0] < upper
            print(literal,steps,f"{high[0]:.9f}",f"{high[1]:.9f}",high[2])
