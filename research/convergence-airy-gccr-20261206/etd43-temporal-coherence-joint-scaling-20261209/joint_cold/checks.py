#!/usr/bin/env python3
"""ETD43 JC1--JC3: exact polynomial checks and actual SU(2) radial diagnostics.

Run: python checks.py --output checks.json
The rational computations are exact. mpmath quadratures are diagnostics,
not certified intervals. Infinite Fourier tails are bounded in the proofs.
No random seed, Gibbs sampling, representation cutoff claim or 4D gap claim.
"""
from __future__ import annotations

import argparse
import json
import platform
from pathlib import Path

import mpmath as mp
import sympy as sp


def decimal(x, n=32):
    return mp.nstr(x, n)


def require(test, message):
    if not test:
        raise AssertionError(message)


def exact_polynomials():
    z, e = sp.symbols("z e")
    f = z**2 / 24 - z / 3 + sp.Rational(3, 8)
    g = -z**3 / 720 - z**2 / 90 + sp.Rational(3, 16)
    h, k = (z - 3) / 24, (z - 1) / 8
    # Compute log pullback from the primitive quadratic Gaussian exponent,
    # exact radial/tangential Jacobian eigenvalues and original local score.
    z_t = z * (1 + e * h) ** 2
    log_pullback = sp.series(
        -(z_t - z) / 2 + e * f.subs(z, z_t) + e**2 * g.subs(z, z_t)
        + 2 * sp.log(1 + e * h) + sp.log(1 + e * k), e, 0, 3
    ).removeO().expand()
    first = sp.simplify(log_pullback.coeff(e, 1))
    second = sp.factor(log_pullback.coeff(e, 2))
    expected_h = (3 * z**3 - 41 * z**2 + 65 * z + 105) / 640
    require(first == 0, "first transported score did not cancel")
    require(sp.expand(second - expected_h) == 0, "second transported score mismatch")

    def expectation(poly):
        terms = sp.Poly(sp.expand(poly), z)
        return sp.simplify(sum(c * sp.factorial2(2 * p[0] + 1)
                               for p, c in terms.terms()))

    h4 = z**2 - 10 * z + 15
    values = {
        "E_f": expectation(f), "E_f_squared": expectation(f**2),
        "E_g_plus_f_squared_over_2": expectation(g + f**2 / 2),
        "E_H": expectation(second), "E_H_squared": expectation(second**2),
        "E_H4": expectation(h4), "E_z_H4": expectation(z * h4),
        "E_H4_squared": expectation(h4**2),
        "E_irreducible_score_squared": expectation((h4 / 24)**2),
    }
    targets = {"E_f": 0, "E_f_squared": sp.Rational(1, 4),
               "E_g_plus_f_squared_over_2": 0,
               "E_H": 0, "E_H_squared": sp.Rational(2721, 10240),
               "E_H4": 0, "E_z_H4": 0, "E_H4_squared": 120,
               "E_irreducible_score_squared": sp.Rational(5, 24)}
    require(values == targets, "exact moment mismatch")
    require(sp.simplify(f - h4 / 24 - (z - 3) / 12) == 0,
            "Hermite score decomposition mismatch")
    # Exact geometric tail identity, independently differentiated.
    q = sp.symbols("q")
    geom = 1 / (1 - q)
    n1sq = sp.factor(q * sp.diff(q * sp.diff(geom, q), q)
                     + 2 * q * sp.diff(geom, q) + geom - 1)
    require(sp.simplify(n1sq - q * (4 - 3 * q + q**2) / (1-q)**3) == 0,
            "complete geometric tail mismatch")
    return {"f": str(f), "g": str(g), "transport_H": str(second),
            "moments": {key: str(val) for key, val in values.items()},
            "affinity_constants": {"plain": "1/32", "calibrated": "5/192",
                                   "transport": "2721/81920"}}


class RadialWilson:
    def __init__(self, beta):
        self.beta = mp.mpf(beta)
        self.root = mp.sqrt(self.beta)
        self.limit = mp.pi * self.root
        self.zmag = 2 * mp.besseli(1, self.beta) * mp.exp(-self.beta) / self.beta

    def p(self, r):
        if r <= 0 or r >= self.limit:
            return mp.mpf(0)
        theta = r / self.root
        return 2 / mp.pi * mp.sin(theta)**2 * mp.exp(
            self.beta * (mp.cos(theta) - 1)) / (self.root * self.zmag)

    @staticmethod
    def gamma(r, variance=1):
        if r <= 0:
            return mp.mpf(0)
        return mp.sqrt(2 / mp.pi) * r**2 * variance**(-mp.mpf("1.5")) * mp.exp(
            -r**2 / (2 * variance))

    @staticmethod
    def gamma_cdf(r):
        return mp.erf(r / mp.sqrt(2)) - mp.sqrt(2/mp.pi) * r * mp.exp(-r*r/2)

    def integrate(self, func, limit=None):
        end = self.limit if limit is None else limit
        # Extra fixed break points keep large-beta normalization independent
        # of an adaptive quadrature's ability to find the concentrated region.
        breaks = [mp.mpf(0)] + [mp.mpf(t) for t in (1, 2, 4, 8, 12, 20) if t < end] + [end]
        return mp.quad(func, breaks)

    def transport(self, r):
        return r * (1 + (r*r - 3) / (24 * self.beta))

    def transport_prime(self, r):
        return 1 + (r*r - 1) / (8 * self.beta)

    def transport_preimage_limit(self):
        lo, hi = mp.mpf(0), self.limit * 2
        for _ in range(220):
            mid = (lo + hi) / 2
            if self.transport(mid) < self.limit:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    def affinities(self):
        variance = 1 + 1 / (6 * self.beta)
        a = self.integrate(lambda r: mp.sqrt(self.p(r) * self.gamma(r)))
        a_cal = self.integrate(lambda r: mp.sqrt(self.p(r) * self.gamma(r, variance)))
        y_max = self.transport_preimage_limit()
        mass = self.gamma_cdf(y_max)
        a_transport = self.integrate(
            lambda r: mp.sqrt(self.p(self.transport(r)) * self.transport_prime(r)
                              * self.gamma(r)), y_max) / mp.sqrt(mass)
        norm = self.integrate(self.p)
        require(abs(norm - 1) < mp.mpf("1e-45"), "Haar/Bessel normalization mismatch")
        for val in (a, a_cal, a_transport):
            require(0 < val <= 1 + mp.mpf("1e-45"), "invalid affinity")
        return a, a_cal, a_transport, norm, mass

    def cdf(self, r):
        if r <= 0:
            return mp.mpf(0)
        if r >= self.limit:
            return mp.mpf(1)
        return self.integrate(self.p, r)

    def quantile_radius(self, y):
        target = self.gamma_cdf(y)
        lo, hi = mp.mpf(0), self.limit
        x = min(y, self.limit / 2)
        for _ in range(150):
            cdf = self.cdf(x)
            error = cdf - target
            if abs(error) < mp.mpf("1e-48"):
                return x, error
            if error < 0:
                lo = x
            else:
                hi = x
            candidate = x - error / self.p(x)
            x = candidate if lo < candidate < hi else (lo + hi) / 2
        raise AssertionError("quantile safeguarded Newton did not converge")


def radial_checks():
    rows, cache = [], {}
    for beta in (4, 8, 16, 32, 64, 128, 256):
        model = RadialWilson(beta)
        a, cal, tr, norm, mass = model.affinities()
        cache[beta] = (a, cal, tr)
        rows.append({"beta": beta, "affinity": decimal(a),
                     "calibrated_affinity": decimal(cal), "transport_affinity": decimal(tr),
                     "beta2_plain_loss": decimal(beta**2 * (1-a)),
                     "beta2_calibrated_loss": decimal(beta**2 * (1-cal)),
                     "beta4_transport_loss": decimal(beta**4 * (1-tr)),
                     "normalization_error": decimal(abs(norm-1)),
                     "transport_chart_tail": decimal(1-mass)})
    # Asymptotic coefficient diagnostics at beta=256, independently evaluated
    # by actual Haar quadrature instead of substituting the formal expansion.
    a, cal, tr = cache[256]
    require(abs(256**2*(1-a)/(mp.mpf(1)/32)-1) < mp.mpf("0.02"), "plain coefficient")
    require(abs(256**2*(1-cal)/(mp.mpf(5)/192)-1) < mp.mpf("0.02"), "calibrated coefficient")
    require(abs(256**4*(1-tr)/(mp.mpf(2721)/81920)-1) < mp.mpf("0.04"), "transport coefficient")
    quantiles = []
    for beta in (1, 4, 16, 64):
        model = RadialWilson(beta)
        for y in (mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf(1), mp.mpf(2), mp.mpf(3)):
            x, error = model.quantile_radius(y)
            require(0 < x < model.limit and abs(error) < mp.mpf("1e-45"), "quantile CDF error")
            # Check the derivative of the inverse CDF with independent finite
            # differences; its exact analytic derivative is gamma(y)/p(x).
            step = mp.mpf("1e-7")
            x_plus, _ = model.quantile_radius(y+step)
            x_minus, _ = model.quantile_radius(y-step)
            finite = (x_plus - x_minus) / (2 * step)
            exact = model.gamma(y) / model.p(x)
            deriv_error = abs(finite / exact - 1)
            require(deriv_error < mp.mpf("1e-10"), "inverse CDF derivative mismatch")
            quantiles.append({"beta": beta, "gaussian_radius": decimal(y),
                              "wilson_chart_radius": decimal(x), "cdf_error": decimal(abs(error)),
                              "derivative_relative_error": decimal(deriv_error)})
    product = []
    for exponent in (8, 16, 32, 64):
        beta = mp.mpf(exponent) * mp.log(2)
        model = RadialWilson(beta)
        a, _, tr, _, _ = model.affinities()
        count = 2**(2*exponent)
        product.append({"L": str(2**exponent), "faces_M": str(count), "beta_log_L": decimal(beta),
                        "negative_log_plain_fidelity": decimal(-2*count*mp.log(a)),
                        "negative_log_transport_fidelity": decimal(-2*count*mp.log(tr)),
                        "exact_quantile_fidelity": "1 (analytic identity)"})
    return {"radial_affinities": rows, "quantile_checks": quantiles, "joint_geometry": product}


def tail(r, z):
    return z**(r+1) * ((r+2)**2 / (1-z) + 2*(r+2)*z/(1-z)**2
                       + z*(1+z)/(1-z)**3)


def character_checks():
    coefficient_errors = []
    for beta in (mp.mpf("0.5"), mp.mpf(1), mp.mpf(4), mp.mpf(16)):
        model = RadialWilson(beta)
        for n in range(1, 7):
            d = n+1
            haar_value = 2/(mp.pi*model.zmag) * mp.quad(
                lambda angle: mp.sin(angle)*mp.sin(d*angle)
                *mp.exp(beta*(mp.cos(angle)-1)), [0, mp.pi/4, mp.pi/2, mp.pi])
            exact = d*mp.besseli(n+1, beta)/mp.besseli(1,beta)
            error = abs(haar_value-exact)
            require(error < mp.mpf("1e-45"), "Haar character coefficient mismatch")
            coefficient_errors.append(error)
    bessel_count = 0
    largest_ratio = mp.mpf(0)
    for beta in (mp.mpf("0.1"), mp.mpf(1), mp.mpf(4), mp.mpf(16), mp.mpf(64), mp.mpf(256)):
        partial = mp.mpf(0)
        for n in range(1, 97):
            c = mp.besseli(n+1,beta)/mp.besseli(1,beta)
            partial += mp.asinh((mp.mpf(n)+mp.mpf("0.5"))/beta)
            bound = mp.exp(-partial)
            simple = mp.exp(-mp.mpf(n)/(2*(beta+1)))
            require(c < bound <= simple, "global Bessel majorant mismatch")
            largest_ratio = max(largest_ratio, c/bound)
            bessel_count += 1
    heat = []
    for t in (mp.mpf("0.5"), mp.mpf(1), mp.mpf(2)):
        previous = None
        for beta in (8, 16, 32, 64, 128):
            count = int(t*beta)
            cutoff = 120
            finite = mp.fsum((n+1)**2 * abs(
                (mp.besseli(n+1,beta)/mp.besseli(1,beta))**count
                - mp.exp(-t*n*(n+2)/2)) for n in range(1,cutoff+1))
            actual_tail = tail(cutoff, mp.exp(-mp.mpf(count)/(2*(beta+1))))
            heat_tail = tail(cutoff, mp.exp(-3*t/2))
            total = finite+actual_tail+heat_tail
            if previous is not None:
                require(total < previous, "heat comparison diagnostic failed to improve")
            previous = total
            heat.append({"t": decimal(t), "beta": beta, "faces_M": count, "cutoff_R": cutoff,
                         "finite_character_sum": decimal(finite),
                         "analytic_actual_tail": decimal(actual_tail),
                         "analytic_heat_tail": decimal(heat_tail),
                         "complete_supnorm_upper_bound_diagnostic": decimal(total)})
    haar = []
    for beta, count in ((4,16), (8,64), (16,256), (32,1024)):
        z=mp.exp(-mp.mpf(count)/(beta+1))
        tv=min(mp.mpf(1),mp.sqrt(z*(4-3*z+z*z)/(1-z)**3)/2)
        haar.append({"beta":beta,"faces_M":count,"analytic_TV_to_Haar_upper_bound":decimal(tv)})
    return {"haar_character_quadratures": len(coefficient_errors),
            "max_haar_character_absolute_error": decimal(max(coefficient_errors)),
            "global_bessel_inequalities_checked": bessel_count,
            "max_c_over_Riccati_bound": decimal(largest_ratio),
            "heat_comparisons_with_full_tail": heat,
            "coarse_Haar_bounds": haar}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,default=Path(__file__).with_name("checks.json"))
    args=parser.parse_args()
    mp.mp.dps=70
    result={"status":"PASS", "scope":"exact finite polynomials plus numerical continuous SU(2) diagnostics; no interval or 4D certificate",
            "precision_decimal_digits":mp.mp.dps,
            "versions":{"python":platform.python_version(),"sympy":sp.__version__,"mpmath":mp.__version__},
            "exact":exact_polynomials(), "radial":radial_checks(), "characters":character_checks()}
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"status":result["status"], "output":str(args.output),
                      "affinity_rows":len(result["radial"]["radial_affinities"]),
                      "quantiles":len(result["radial"]["quantile_checks"]),
                      "character_quadratures":result["characters"]["haar_character_quadratures"],
                      "Bessel_bounds":result["characters"]["global_bessel_inequalities_checked"],
                      "heat_comparisons":len(result["characters"]["heat_comparisons_with_full_tail"])}))


if __name__=="__main__":
    main()
