"""Checks of the short-circle estimate and the growing-width massive scalar comparison."""
import json
from fractions import Fraction
from itertools import product
from math import ceil, exp, expm1, floor, log, log1p, pi, sin, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from scalar.mixed_odd_replica import arm, z2_wilson


def finite_gauge():
    transfer, shifts, _ = z2_wilson()
    T = np.asarray(transfer, dtype=float)
    T /= np.linalg.eigvalsh(T)[-1]
    eye = np.eye(len(T))
    px = sum(eye[:, shifts[g, 0]] for g in range(3))/3
    py = (eye+eye[:, shifts[0, 1]])/2
    Q, M = px@py, (eye-px)@(eye-py)
    pos, signed = (v/8 for v in arm(eye, shifts, 1))
    np.testing.assert_allclose(M@signed, signed, atol=1e-15)
    k, n = 2, 4
    powers = [eye]
    for _ in range(28):
        powers.append(T@powers[-1])
    z_m = np.linalg.norm(powers[k]@M)**2
    z_q = np.linalg.norm(powers[k]@Q)**2
    z_q_double = np.linalg.norm(powers[n]@Q)**2
    xi = z_m*z_q/z_q_double
    at_start = xi**(2/n)
    multiplier = 2*xi**(1/n)
    records = []
    for half in (4, 9, 14):
        live = T@pos
        W = np.linalg.norm(powers[half]@pos)**2
        for b in range(2, half+1):
            c, d = T@live, powers[b]@signed
            q = d/c
            rest = powers[half-b]
            propagated = rest@c
            h = np.sum(propagated**2)
            deficit = np.sum(propagated*(rest@(c*q**2)))/h
            cap = at_start*multiplier**(b-2)
            assert deficit <= cap+3e-15
            signed_mid = np.linalg.norm(rest@d)**2/h
            mirror = 2*(deficit-signed_mid)
            assert -1e-14 <= mirror <= 2*cap+1e-14
            live = c*(1+q*q)/2
            next_h = np.linalg.norm(rest@live)**2
            assert 1-1e-12 <= 4*next_h/h <= 1+3*deficit+2e-14
            if b in (2, 3, half-1, half):
                records.append(dict(half=half, cut=b, deficit=deficit, upper=cap,
                                    mirror_square=mirror, positive_weight=next_h/W))
    # The whole character subspace commutes with T; project after taking shorter powers.
    for n_long in (4, 6, 8, 12):
        zr = np.linalg.norm(powers[n_long//2]@M)**2
        assert zr <= xi**(n_long/n)+1e-27
    return dict(short_steps=n, xi=xi, multiplier=multiplier, cuts=records)


def entropy_counterexamples():
    # On N+2 states, a spatial involution swaps two points and fixes the rest.
    # T=r I+(1-r)11*/(N+2). The nontrivial character has just one eigenvalue r.
    r, n, fixed = Fraction(99, 100), 4, 10**6
    signed, ref, ref2 = r**n, 1+fixed*r**n, 1+fixed*r**(2*n)
    u, xi = signed/ref, signed*ref/ref2
    assert u < Fraction(1, 10**5) and r**n < xi < 1
    z = Fraction(3, 4)
    spectator = (1+z**n)**2/(1+z**(2*n))
    bad = Fraction(1, 2)**n * spectator**24
    assert bad > 1
    return dict(near_gapless_ratio=float(u), corrected_xi=float(xi), one_step_eigenvalue=float(r),
                spectator_count=24, gapped_spectator_xi=float(bad))


def log_one_particle_upper(lengths, mass, tau):
    """Whichever axes have aliased momenta use their physical shift in lengths."""
    c = sqrt(2.)-1.
    gaussian = sum(log1p(sqrt(pi*mass/(c*tau))*length/(2*pi)) for length in lengths)
    geometric = -sum(log(tanh(pi*c*tau/(sqrt(3)*length))) for length in lengths)
    return logsumexp((gaussian, geometric))-mass*tau


def log_excitations_upper(period, mass, tau):
    """Log of an analytic bound on Z(tau)-1 for the full continuum Fock space."""
    log_s = log_one_particle_upper((period,)*3, mass, tau)
    log_log_z = log_s-log(-expm1(-mass*tau))
    if log_log_z < -35:
        # exp(x)-1 <= x*exp(x) for x>=0. Avoid subtracting two nearly equal 1s.
        return log_log_z + exp(log_log_z)
    if log_log_z > 6:
        return exp(log_log_z)
    return log(expm1(exp(log_log_z)))


def upper_on_registration_error(d, mass, width, fraction):
    """Low-band Gaussian error bound for all relative spatial shifts, s=1."""
    radius = floor(fraction*d)
    line = 2*radius+1
    split = min(d//2+1, ceil(1/fraction)+1)
    dirichlet = [abs(sin((line/d)*pi*g)/(line*sin(pi*g/d))) for g in range(1,split)]
    if split <= d//2:
        dirichlet.append(d/(2*line*split))
    gap = 1-max(dirichlet)
    max_energy = sqrt(mass*mass + 3*(2*pi*radius/d)**2)
    wrapping = (exp(-mass*(d-width))+exp(-mass*(d+width)))/-expm1(-mass*d)
    signal = max(0., gap*exp(-width*max_energy)-2*wrapping)
    cov_norm = 2/tanh(mass*d/2)
    exponent = line**3*signal**2/(16*cov_norm**2)
    blocks = round(d/width)
    log_product_loss = log(2*blocks)+2*log(d)-exponent
    return dict(period=d, width=width, low_band_axes=line, min_mean_factor=gap,
                largest_mode_energy=max_energy, chernoff_exponent=exponent,
                log10_positive_product_loss_upper=min(0., log_product_loss/log(10.)))


def growing_width():
    mass=1.
    upper=[]
    for period in (100, 10**4, 10**6, 10**12):
        for rule in ("threshold", "2 log", "log squared"):
            scale = log1p(period)
            nominal = {"threshold":1.5*scale,"2 log":2*scale,"log squared":scale**2}[rule]
            blocks = floor(period/nominal)
            width = period/blocks
            total = log_excitations_upper(period, mass, 2*width)
            log_z = np.logaddexp(0.,total)
            single = log_one_particle_upper((1.,1.,period),mass,2*width)
            rhs = min(total, single+log_z)
            lower = max(0., -rhs/(2*width))
            ceiling = sqrt(mass**2+8*pi*pi/period**2)
            # Z_0(P)<=Z(P), and a single mode h=(1,1,0) has the desired character.
            log_z_upper = np.logaddexp(0., log_excitations_upper(period,mass,period))
            upper.append(dict(period=period, thickness_rule=rule, width=width, blocks=blocks,
                              all_excitations_rate_lower=max(0.,-total/(2*width)),
                              positive_rate_lower=lower, positive_rate_upper=ceiling+log_z_upper/period))
    lower=[]
    for d in (10**12,10**16,10**20):
        blocks = floor(d/log1p(d))
        lower.append(upper_on_registration_error(d, mass, d/blocks, .035))
    # At moderate volumes, compare the inequality with an independent finite-mode sum.
    line = np.arange(-15,16)
    h = np.stack(np.meshgrid(line,line,line,indexing="ij"), axis=-1)
    for d, tau in ((7, 2.), (17, 4.), (30, 12.), (7, 30.)):
        energy = np.sqrt(1+(2*pi/d)**2*np.sum(h*h,axis=-1))
        log_z = -np.sum(np.log1p(-np.exp(-tau*energy)))
        assert log(expm1(log_z)) <= log_excitations_upper(d,1.,tau)+1e-12
        for x in range(d):
            for y in range(d):
                select = (h[...,0]%d==x) & (h[...,1]%d==y)
                weight = np.exp(-tau*energy[select]).sum()
                assert weight <= exp(log_one_particle_upper((1.,1.,d),1.,tau))*(1+1e-13)
    # Removing one occupied mode preserves positivity, including repeated occupation.
    sector_weights, one_mode = np.zeros(6), np.zeros(6)
    labels, weights = (0,1,1,3,5), (.3,.2,.1,.4,.18)
    for g,w in zip(labels,weights):
        one_mode[g] += w
    for occ in product(range(5),repeat=len(weights)):
        g = sum(i*q for i,q in zip(occ,labels))%6
        sector_weights[g] += np.prod([p**i for i,p in zip(occ,weights)])
    for g in range(1,6):
        with_mark = sum(one_mode[q]*sector_weights[(g-q)%6] for q in range(6))
        assert sector_weights[g] <= with_mark <= max(one_mode)*sum(sector_weights)+1e-13
    return dict(superlog_comparison=upper, subcritical_registration=lower)


if __name__=="__main__":
    result = dict(gauss_projected_finite_group=finite_gauge(),
                  finite_spectrum_counterexamples=entropy_counterexamples(),
                  massive_scalar=growing_width())
    Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("finite projected gauge xi", result["gauss_projected_finite_group"]["xi"])
    for row in result["massive_scalar"]["superlog_comparison"]:
        print(row["period"],row["thickness_rule"],row["positive_rate_lower"],row["positive_rate_upper"])
    for row in result["massive_scalar"]["subcritical_registration"]:
        print(row["period"], "log10 product loss <=", row["log10_positive_product_loss_upper"])
