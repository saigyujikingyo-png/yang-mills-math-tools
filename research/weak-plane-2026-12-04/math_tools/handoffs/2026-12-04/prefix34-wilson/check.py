"""Exact finite checks for the spatial-prefix comparison. Run from any directory."""

from fractions import Fraction as F
from itertools import product
from math import factorial


def conditional(law, observable, sites):
    mass, weighted = {}, {}
    for state, probability in law.items():
        key = tuple(state[i] for i in sites)
        mass[key] = mass.get(key, 0) + probability
        weighted[key] = weighted.get(key, 0) + probability * observable[state]
    return {state: weighted[key] / mass[key]
            for state in law for key in [tuple(state[i] for i in sites)]}


def inner(law, first, second):
    return sum(p * first[state] * second[state] for state, p in law.items())


def subtract(first, second):
    return {state: value - second[state] for state, value in first.items()}


def normalized(weights):
    total = sum(weights.values())
    return {state: F(weight, total) for state, weight in weights.items()}


def innovations():
    # Two revealed coordinates share the original exterior Z. The source is Z.
    states = list(product((-1, 1), repeat=3))
    law = normalized({s: (4 if s[0] == s[2] else 1) *
                         (3 if s[1] == s[2] else 2) for s in states})
    source = {s: s[2] for s in law}
    previous = conditional(law, source, ())
    paid = total = 0
    readers = []
    for e, matched_floor in enumerate((F(2, 5), F(4, 5))):
        sites = tuple(range(e + 1))
        predicted = conditional(law, source, sites)
        increment = subtract(predicted, previous)
        exterior = tuple(i for i in range(3) if i != e)
        residual = subtract(predicted, conditional(law, predicted, exterior))
        reader = conditional(law, residual, sites)
        variance = inner(law, increment, increment)
        cost = inner(law, residual, residual)
        assert inner(law, source, residual) == 0
        assert inner(law, source, reader) == cost > 0
        assert matched_floor * variance <= cost <= variance
        assert all(x == 0 for x in conditional(law, reader, sites[:-1]).values())
        assert all(inner(law, reader, earlier) == 0 for earlier in readers)
        readers.append(reader)
        previous, total, paid = predicted, total + variance, paid + cost
    assert total == inner(law, previous, previous)
    return paid, total


def two_walls():
    states = list(product((-1, 1), repeat=8))
    weights = {}
    for state in states:
        weight = 1
        for i, value in enumerate(state):
            if value == state[(i+1) % 8]:
                weight *= 4
        weights[state] = weight
    law = normalized(weights)
    m = conditional(law, {s: s[2] for s in law}, (0, 4))
    inward = conditional(law, {s: s[2] for s in law}, (1, 3))
    outward = conditional(law, {s: s[6] for s in law}, (7, 5))
    d0, d1 = inner(law, m, m), inner(law, inward, inward)
    assert inner(law, inward, outward) == d0
    assert inner(law, inward, m) == inner(law, outward, m) == d0
    fitted = {s: d0 * (inward[s] + outward[s]) / (d1 + d0) for s in law}
    error = subtract(m, fitted)
    ceiling = (d1 - d0) / (d1 + d0)
    assert inner(law, error, error) == d0 * ceiling
    optimal = conditional(law, m, (1, 3, 5, 7))
    optimal_error = subtract(m, optimal)
    assert inner(law, optimal_error, optimal_error) <= d0 * ceiling
    return ceiling


def spectral_ceilings():
    checked = 0
    for weights in ((F(1), F(0), F(0)), (F(2), F(5), F(1))):
        modes = tuple(zip(weights, (F(1, 4), F(2, 3), F(1))))
        norms = [sum(w*s**(2*j) for w, s in modes) for j in range(9)]
        for j in range(1, 9):
            for k in range(1, 6):
                error = sum(w*s**(2*j)*(1-s**(2*k))/(1+s**(2*k))
                            for w, s in modes) / norms[j]
                odds = (1+error)/(1-error)
                for width in range(1, j+1):
                    bound = (norms[j-width] / norms[j])**k
                    assert odds**width <= bound
                    if weights[1] == 0:
                        assert odds**width == bound
                    checked += 1
    return checked


def arctan_interval(x, terms=48):
    terms_sum = sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(terms))
    other = terms_sum + (-1)**terms * x**(2*terms+1) / (2*terms+1)
    return min(terms_sum, other), max(terms_sum, other)


def overlap_interval(r, places=12, n=120):
    # m[k]=E|u1|^k, with pi factored out of each odd moment.
    a, b = arctan_interval(F(1, 5))
    c, d = arctan_interval(F(1, 239))
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    moments = [F(1), F(4, 3)]
    for k in range(n-1):
        moments.append(moments[k] * F(k+1, k+4))
    even = sum(r**k * moments[k] / factorial(k) for k in range(0, n+1, 2))
    odd = sum(r**k * moments[k] / factorial(k) for k in range(1, n+1, 2))
    tail = r**(n+1) / (factorial(n+1) * (1-r/(n+2)))
    lower = (even-odd/pi_lo-tail) / (even+tail)
    upper = (even-odd/pi_hi+tail) / even
    scale = 10**places
    return lower * scale // 1, -(-upper * scale // 1), scale


def half_share_degree(numerator, scale):
    # T_r((1+alpha)/(1-alpha)) >= 3, using integer recurrence.
    a, b = scale+numerator, scale-numerator
    previous, current, bpower, degree = 1, a, b, 1
    while current < 3*bpower:
        previous, current = current, 2*a*current-b*b*previous
        bpower *= b
        degree += 1
    return degree


def coefficient_warning(degree, gamma_upper):
    # A rigorous lower bound on the sum of absolute lag coefficients.
    t = (1+gamma_upper) / (1-gamma_upper)
    previous, current = F(1), t
    low_previous, low_current = 1, 3
    for _ in range(1, degree):
        previous, current = current, 2*t*current-previous
        low_previous, low_current = low_current, 6*low_current-low_previous
    assert current < 4
    return len(str((low_current-1)//5))-1


if __name__ == '__main__':
    paid, variance = innovations()
    print(f'raw payment {paid}, full innovation {variance}, fraction {paid/variance}')
    print(f'two-wall ceiling {two_walls()}')
    print(f'exact spectral ceiling checks {spectral_ceilings()}')
    for beta in (F('2.299188'), F('2.510363')):
        lo, hi, scale = overlap_interval(6*beta)
        assert hi-lo == 1 and lo > 0
        degree = half_share_degree(lo, scale)
        assert half_share_degree(hi, scale) == degree
        exponent = coefficient_warning(degree, F(hi, scale))
        print(f'beta {beta}: {lo}/{scale} < overlap < {hi}/{scale}, '
              f'half-share polynomial degree {degree}, '
              f'absolute coefficient sum > 10^{exponent}')
