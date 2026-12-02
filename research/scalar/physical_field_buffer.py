"""检查三维涂抹常数及四维自由场的横墙条件均值和窗口误差。"""

from math import exp, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import kv


def single_slice_constant():
    return 4 * pi * quad(lambda u: u**2 / (1 + u*u)**4, 0, np.inf)[0]


def spatial_wall(r, mass):
    """平面切向动量积分与四维点核的独立计算。"""
    def integrand(p):
        omega = sqrt(p*p + mass*mass)
        return p*p * exp(-2*r*omega) / (4*pi**2 * omega)

    via_plane = quad(integrand, 0, np.inf, epsabs=1e-13)[0]
    via_bulk = mass * kv(1, 2*mass*r) / (8*pi**2*r)
    np.testing.assert_allclose(via_plane, via_bulk, rtol=2e-11)
    return via_plane


def poisson(radius, r, mass):
    s = sqrt(r*r + radius*radius)
    return r * mass**2 * kv(2, mass*s) / (2*pi**2*s*s)


def strip_loss_bound(r, mass, width):
    # On each two-sphere the part with |t|>width has area fraction 1-width/radius.
    def integrand(radius):
        return radius * (radius-width) * poisson(radius, r, mass)**2
    return (2*pi/mass) * quad(integrand, width, np.inf, epsabs=1e-35)[0]


def trace_mass_constants():
    # In the model d rho(s) = A s^2 / log(s)^2 ds above e^2, take dim G = 1.
    moment = quad(lambda u: u**6 * kv(1, u), 0, np.inf, epsabs=1e-11)[0]
    density_coefficient = (3/pi**4) * 8*pi**2 / moment
    np.testing.assert_allclose(density_coefficient / 3, 1/(48*pi**2), rtol=2e-12)
    ratios = []
    for log_s in (10., 30., 100.):
        def integral(power):
            return quad(lambda v: exp(-power*v)/(1-v/log_s)**2, 0, log_s-2)[0]
        ratios.append(integral(3) / integral(2.5))
    assert abs(ratios[-1] - 5/6) < 0.002
    # Per finite mass the stochastic completion changes just a contact polynomial in p^2.
    for p_squared, mass_squared, shift in ((0.3, 2., 1.), (4., 0.7, 2.)):
        propagator = 1/(p_squared + mass_squared)
        completed = ((shift-p_squared)/(shift+mass_squared))**2 * propagator
        contact = (p_squared-mass_squared-2*shift)/(shift+mass_squared)**2
        np.testing.assert_allclose(completed-propagator, contact, atol=4e-16)
    return density_coefficient / 3, ratios


if __name__ == "__main__":
    result = single_slice_constant()
    np.testing.assert_allclose(result, pi**2/8, rtol=2e-12)
    print(f"space-smearing factor {result:.12f}")
    for r, mass in ((0.3, 1.0), (0.5, 0.7), (1., 0.2)):
        total = 4*pi * quad(lambda radius: radius**2 * poisson(radius, r, mass),
                            0, np.inf, epsabs=2e-13)[0]
        np.testing.assert_allclose(total, exp(-mass*r), rtol=2e-11)
        print(f"r={r:g}, M={mass:g}, projected variance={spatial_wall(r,mass):.12g}, "
              f"Poisson integral={total:.12g}")
    for width in (1., 2., 4., 8.):
        print(f"r=0.5, M=0.7, w={width:g}, R(w) <= {strip_loss_bound(.5,.7,width):.8g}")
    mass_constant, ratios = trace_mass_constants()
    print(f"cumulative mass coefficient for dim G=1: {mass_constant:.12g}")
    print("cumulative to weighted mass ratio at log S=10,30,100:",
          ", ".join(f"{value:.9f}" for value in ratios))
