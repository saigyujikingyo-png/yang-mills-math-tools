"""The exact stationary identity and the central-phase asymptotic."""
from fractions import Fraction as F
from cmath import exp as cexp
from math import pi, sqrt


def exact():
    count = 0
    for k in (-1771, -205, 97, 4232):
        for q in (12, 77):
            for j in range(-14, 15):
                r = F(1, 20)
                u0 = r * j/14
                a = 2*k*(1+u0)**2
                if abs(j) == 14:
                    assert abs(a-2*k) >= 3*abs(k)*r
                for i in range(-18, 19):
                    u = F(i, 60)
                    z = u/(1+u)
                    angle = -k*u/q+a*z/(2*q)
                    assert angle == k*u0**2/q-k*(u-u0)**2/(q*(1+u))
                    count += 1
    return count


def fresnel():
    # A direct midpoint integral in w. The first derivative tail is O(1/L).
    L, n = 34, 240000
    dx = 2*L/n
    integral = sum(dx*cexp(-2j*pi*(dx*(i+0.5)-L)**2) for i in range(n))
    error = abs(integral-cexp(-1j*pi/4)/sqrt(2))
    assert error < 0.006
    return error


if __name__ == '__main__':
    print("stationary identity checks", exact())
    print("Fresnel truncation and quadrature error", fresnel())
