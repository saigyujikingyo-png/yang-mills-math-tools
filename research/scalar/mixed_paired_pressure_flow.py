"""Signed Wilson pressure windows and two exactly soluble SU(2) Wilson paths."""

from decimal import Decimal
import json
from math import exp, expm1, isqrt, log, log1p, sqrt
from pathlib import Path

import numpy as np
from scipy.special import ive

if __package__:
    from .mixed_paired_fractional_scale import Interval as I, cost, integer_certificate, purity
else:
    from mixed_paired_fractional_scale import Interval as I, cost, integer_certificate, purity


HERE = Path(__file__).parent
GAMMA = 7/6


def contraction():
    r, rho, b = I(1)/84, I(1)/82, 1+I(1)/256
    u = -purity(r).ln()
    c = 3*cost(rho)
    assert (r*(c*(b-1)).exp()).high < rho.low
    g = (1-r)/((1+r)*(1+r*r))
    release = g*(-r.ln()-b*c)
    assert release.low > (I(7)/6).high
    return u, release


def critical_escape():
    """Certify the local unstable exponent and check the actual integer comparison map."""
    r = I("0.03064221046", "0.03064221048")
    q = (1+r*r)*(1+r).ln()-r*r*r.ln()
    dq = 2*r*(1+r).ln()+(1+r*r)/(1+r)-2*r*r.ln()-r
    denom = r*(1-r)
    dk = ((q+(1+r)*dq)*denom-(1+r)*q*(1-2*r))/(denom*denom)
    exponent = 1+3*r*dk
    critical_entropy = I((-purity(I(r.low)).ln()).low,(-purity(I(r.high)).ln()).high)
    assert exponent.low > Decimal("1.4156333") and exponent.high < Decimal("1.4156335")
    print("critical entropy and growth exponent:",critical_entropy.low,critical_entropy.high,
          exponent.low,exponent.high)
    xcrit = -log(.03064221047)
    power = 1/float((exponent.low+exponent.high)/2)
    for initial in (.04,.02,.01,.005):
        start = n = 8192
        x = xcrit+initial
        while x < xcrit+.10:
            b = 1+1/n
            odds = exp(-x)
            for _ in range(3):
                entropy = 2*b*log1p(odds)-log1p(odds**(2*b))
                odds = -2*expm1(-entropy)/(1+sqrt(2*exp(-entropy)-1))**2
            x = -b*log(odds)
            n += 1
            assert n < 20*start
        print(f"integer near-critical comparison, y0={initial:g}: n_exit={n}, "
              f"n_exit/n0={n/start:.7f}, scaled ratio={n/start*initial**power:.7f}")
    return critical_entropy


def four_dimensional():
    source = json.loads((HERE/"mixed_paired_electric_seed.json").read_text())
    row, = [row for row in source if row["beta"] == "41/100"]
    _, two_step_rate = integer_certificate(2, I(row["certified_purity_lower"]), 40)
    assert (two_step_rate/2).low > Decimal("0.07854")
    rate = I("0.07854")
    first = 2*(-rate*256).exp()
    return first, first/(1-(-rate).exp())


def continuum(coupling_length):
    """Outward exponential series for the fundamental-flux tower in two dimensions."""
    v = I(coupling_length)
    T = v*v/4
    levels = 7
    def sums(power):
        z, energy = I(0), I(0)
        for j in range(levels):
            t = T*j*(j+2)
            w = (-power*t).exp()
            z += w
            energy += t*w
        q = (-3*power*T).exp()
        ztail = q.power(levels)/(1-q)
        etail = 3*T*levels**2*q.power(levels)/(1-q*(1+I(1)/levels).power(2))
        return z+I(0,ztail.high), energy+I(0,etail.high)
    z1,e1 = sums(1)
    z2,e2 = sums(2)
    return 2*z1.ln()-z2.ln(), 4*(e1/z1-e2/z2)


def wilson_entropy(size, beta):
    if beta == 0:
        return 0.
    area = 2*size**2
    orders = np.arange(1,16)
    cs = ive(orders, beta)
    exponents = area*np.log1p((cs[1:]-cs[0])/cs[0])
    return 2*np.log1p(np.exp(exponents).sum())-np.log1p(np.exp(2*exponents).sum())


def entropy_response(size, beta):
    """Bessel recurrence for the signed bare-coupling response of a 2D torus."""
    area = 2*size**2
    js = np.arange(15)
    cs = ive(np.arange(1,17),beta)
    logflux = area*np.log(cs[:-1]/cs[0])
    derivative = js/beta + cs[1:]/cs[:-1] - cs[1]/cs[0]
    w = np.exp(logflux)
    w2 = w*w
    s = 2*np.log(w.sum())-np.log(w2.sum())
    response = 2*area*(np.dot(w,derivative)/w.sum()-np.dot(w2,derivative)/w2.sum())
    return s, response


def floating_shapes(cap, critical_entropy):
    """One bare lattice at two physical lengths, with an independent pressure integral."""
    lam = 100
    s1,_ = continuum("1.8")
    s2,_ = continuum("2.7")
    arithmetic = (s1+s2)/2
    smooth = s2-((1+(-lam*(s1-s2)).exp())/2).ln()/lam
    assert smooth.high < cap.low < critical_entropy.low < critical_entropy.high < arithmetic.low
    print("2D physical lengths 1.8 and 2.7: entropies, arithmetic, exponential mean",
          s1.low,s2.low,arithmetic.low,smooth.high)
    nodes,weights = np.polynomial.legendre.leggauss(96)
    for scale in (1,4,16):
        sizes = 18*scale,27*scale
        beta_end = 400*scale**2
        entropies = [wilson_entropy(m,beta_end) for m in sizes]
        soft = -np.logaddexp(-lam*entropies[0],-lam*entropies[1])/lam+np.log(2)/lam
        integral = 0.
        for node,weight in zip(nodes,weights):
            beta = (1+node)*beta_end/2
            s,derivative = np.array([entropy_response(m,beta) for m in sizes]).T
            shape_weights = np.exp(-lam*(s-s.min()))
            integral += weight*np.dot(shape_weights,derivative)/shape_weights.sum()
        integral *= beta_end/2
        assert abs(soft-integral) < 1e-8
        assert soft < float(cap.low) < float(critical_entropy.high) < np.mean(entropies)
        print(f"2D common beta={beta_end}, shapes={sizes}: entropies={entropies}, "
              f"arithmetic={np.mean(entropies):.9f}, soft={soft:.9f}, "
              f"pressure integral={integral:.9f}, difference={integral-soft:.2g}")


def examples(coupling_length="3.2", first=256, last=4096):
    k = float(coupling_length)
    def staircase(m):
        return 4*isqrt(m)**4/k**2
    def alternating(m):
        return 4*m*m/k**2 * exp((-1 if m % 2 else 1)/m**.5)
    for name, path in (("square steps",staircase), ("alternating",alternating)):
        beta = path(first)
        signed = signed_positive = peak = 0.
        envelope = wilson_entropy(first, beta)
        max_envelope = envelope
        for m in range(first+1,last+1):
            new_beta = path(m)
            debit = wilson_entropy(m, new_beta)-wilson_entropy(m, beta)
            weight = ((m-1)/m)**GAMMA
            signed = weight*signed + debit
            signed_positive = weight*signed_positive + max(debit,0.)
            envelope = weight*envelope+debit
            peak = max(peak,m*debit)
            max_envelope = max(max_envelope,envelope)
            beta = new_beta
            if m in (1024,4096):
                print(f"{name} m={m}: step peak={peak:.8g}, signed={signed:.8g}, "
                      f"positive part={signed_positive:.8g}, max prefix={max_envelope:.8g}")
        assert max_envelope < .02352
    print(f"late ramp endpoint at g*ell=2: s={wilson_entropy(last,last**2):.10f}")


if __name__=="__main__":
    u, release = contraction()
    first, total = four_dimensional()
    print("4D U(1/84), certified differential margin:",u.low,release.low)
    print("4D |J_256|, complete tail m>=256:",first.high,total.high)
    s,c = continuum("3.2")
    s_late,_ = continuum("2")
    print("2D g*ell=3.2: s, c, c/gamma",s.low,c.low,(c/(I(7)/6)).high)
    print("2D g*ell=2: limiting late entropy",s_late.low)
    assert (c/(I(7)/6)).high < u.low and c.low > Decimal(".01417")
    assert s_late.low > Decimal(".09533")
    critical_entropy = critical_escape()
    floating_shapes(u,critical_entropy)
    examples()
