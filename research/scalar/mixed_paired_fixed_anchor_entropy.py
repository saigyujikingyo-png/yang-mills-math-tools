"""Jeffreys divergence of opposite ordinary Wilson slices as a thermal purity criterion."""

import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

if __package__:
    from .mixed_paired_reflected_path import Interval, pi_interval, fraction_enclosure
else:
    from mixed_paired_reflected_path import Interval, pi_interval, fraction_enclosure


def divergence_threshold(p):
    w = Interval.of(p)
    t = (1-w*w).sqrt()
    return t*((1+t)/w).ln()


def finite_check():
    single = np.array([[2.4,.71,.39],[.71,1.85,.58],[.39,.58,1.62]])
    m = 6
    kernel = np.linalg.matrix_power(single,m//2)
    joint = kernel**2 / np.sum(kernel**2)
    independent = np.outer(joint.sum(axis=1),joint.sum(axis=0))
    jeffreys = np.sum((joint-independent)*np.log(joint/independent))
    pairs = np.kron(kernel,kernel)
    order = np.arange(9).reshape(3,3).T.ravel()
    swapped = pairs[:,order]
    log_ratio = np.log(pairs/swapped)
    roots = pairs**2/np.sum(pairs**2)
    mu = np.sum(roots*log_ratio)
    p = np.sum(roots/np.cosh(log_ratio))
    trace_ratio = np.trace(np.linalg.matrix_power(single,2*m))/np.trace(np.linalg.matrix_power(single,m))**2
    assert abs(jeffreys-mu) < 1e-13 and abs(p-trace_ratio) < 1e-13
    assert divergence_threshold(str(p)).high < Interval(str(mu)).low
    base = np.kron(single,single)
    slope = np.log(base[:,order]/base)
    arm = np.linalg.matrix_power(base,(m//2-1)//2)
    total = 0.
    nodes,weights = roots_legendre(32)
    for s, weight in zip((nodes+1)/4,weights/4):
        seam = base*np.exp(s*slope)
        h = (arm @ (seam*slope) @ arm)/(arm @ seam @ arm)
        total += weight*np.sum(roots*(h[:,order]-h))
    assert abs(total-mu) < 1e-13
    return dict(p=float(p),mu=float(mu),fixed_anchor_arm_integral=float(total))


def continuum():
    radius = 12
    pi = pi_interval()
    indices = range(-radius,radius+1)
    counts = Counter(i*i+j*j+k*k for i in indices for j in indices for k in indices)
    mu = Interval(0)
    log_p = Interval(0)
    uniform = None
    for n2, count in counts.items():
        w = (pi*pi*n2 + 64).sqrt()
        r = (-w).exp()
        log_factor = ((1-r)/(1+r)).ln()
        term = 24*count*r/((1-r)*(1-r))
        mu += term
        log_p += 6*count*log_factor
        if n2 == 0:
            uniform = term,6*log_factor
    start = radius+1
    mu_tail = fraction_enclosure(Fraction(1400*start**2,20**start))
    # For each real mode -log[(1-r)/(1+r)] <= 2r/(1-r) <= 4r/(1-r)^2.
    results = {}
    for name, mass, logpurity in (('all',mu,log_p),('nonzero',mu-uniform[0],log_p-uniform[1])):
        enclosed = Interval(mass.low,(mass+mu_tail).high)
        purity = Interval((logpurity-mu_tail).exp().low,logpurity.exp().high)
        low, high = Interval('.94').low,Interval('.95').high
        for i in range(58):
            mid=(low+high)/2
            if divergence_threshold(mid).low > enclosed.high:
                low=mid
            else:
                high=mid
        results[name] = dict(mu=[str(enclosed.low),str(enclosed.high)],p=[str(purity.low),str(purity.high)],
                             linear_lower=str((1-enclosed/2).low),sharp_lower=str(low))
    assert Interval(results['all']['sharp_lower']).low > Interval('.94287524').high
    assert (1-Interval(results['all']['mu'][0])/2).high < Interval('.942305524').low
    return results


if __name__ == '__main__':
    result = {'finite':finite_check(),'continuum_x8':continuum(),
              'thresholds':{p:str(divergence_threshold(p).low) for p in ('.942305524','.94636','.94418')}}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
