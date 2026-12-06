"""Independent finite checks for MAGNETIC-TRANSFER-AND-CLOCK.md.

Analytic operator-tail bounds are proved in the note. The floating-point
checks here are diagnostics, not interval certificates or 4D Wilson data.
"""
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ive


def exact_cap_margin():
    eps = Fraction(1, 10**9)
    # Lower bound obtained with exp(-1/8)>7/8, tanh(1)>3/4,
    # pi<22/7, exp(1)<3. Strict transcendental inequalities are proved
    # in the note; these checks verify their final rational arithmetic.
    lower_t_squared = Fraction(21, 8)**2 * Fraction(7, 11)
    target_t_squared = Fraction(33, 16)**2
    margin = Fraction(1, 52496) - 1264*eps
    denominator = Fraction(1, 3281) - 88*eps
    if not (lower_t_squared > target_t_squared and margin > 0 and denominator > 0):
        raise RuntimeError("cap perturbation arithmetic failed")
    return {
        "epsilon": str(eps),
        "lower_margin_8R_minus_2H": str(margin),
        "lower_denominator_H": str(denominator),
        "conclusion": "beta G_U(beta)>2 at beta=4 for the explicit cap F",
    }


def magnetic_matrix_quadrature():
    checks = 0
    worst = 0.0
    for lam in (0.0, 0.2, 1.0, 4.0, 16.0):
        for m in range(8):
            for n in range(8):
                # Scaled multiplication by exp(lambda cos(theta)).
                direct, _ = quad(
                    lambda th: 2/math.pi * math.exp(lam*(math.cos(th)-1))
                    * math.sin((m+1)*th)*math.sin((n+1)*th),
                    0, math.pi, epsabs=2e-13, epsrel=2e-13,
                )
                formula = ive(abs(m-n), lam)-ive(m+n+2, lam)
                error = abs(direct-formula)
                worst = max(worst,error)
                if error > 2e-11:
                    raise RuntimeError((lam,m,n,direct,formula,error))
                checks += 1
    return {"direct_quadratures":checks,"maximum_absolute_difference":worst}


def ising_endpoint():
    rows = []
    for beta in (1.0,3.0,4.0,5.0,16.0,64.0,256.0,1024.0):
        # This form avoids the exponentially small H_I and R_I separately.
        integral, error = quad(
            lambda z: math.exp(-z*z/(2*beta)) / math.cosh(z)**2,
            -40, 40, epsabs=1e-13, epsrel=1e-13,
        )
        t = 2*beta*integral/math.sqrt(2*math.pi*beta)
        asymptotic = 2*math.sqrt(2*beta/math.pi)
        rows.append({"beta":beta,"terminal_beta_G":t,
                     "terminal_G":t/beta,"ratio_to_sqrt_asymptotic":t/asymptotic,
                     "quad_error_estimate":error,
                     "full_clock_cost_J":2*beta})
    if rows[2]["terminal_beta_G"] <= 33/16:
        raise RuntimeError("Ising analytic lower bound contradicted")
    return rows


def main():
    output = {
        "scope":"finite exact arithmetic and floating-point diagnostics; no interval arithmetic",
        "cap_counterexample":exact_cap_margin(),
        "magnetic_character_formula":magnetic_matrix_quadrature(),
        "ising_endpoint":ising_endpoint(),
    }
    target = Path(__file__).with_name("magnetic_checks.json")
    target.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(output,indent=2))


if __name__ == "__main__":
    main()
