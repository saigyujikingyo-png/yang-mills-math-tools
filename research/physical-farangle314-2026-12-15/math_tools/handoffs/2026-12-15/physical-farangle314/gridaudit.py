"""Independent finite checks for Audit.md and Window.md. Standard library only."""

from cmath import exp as cexp
from fractions import Fraction as F
from math import ceil, cos, exp, fsum, gcd, lcm, pi, sin, sqrt
from random import Random


def coordinate_checks():
    count = 0
    for j in range(3, 31):
        for r in range(-(j // 2), j // 2 + 1):
            for i in range(7):
                T, delta = F(7 * j + 1, 13), F(i, 6)
                q, w = j + delta, r + delta
                U, V = T / (q - w), 2 * T * q / (q + w)
                phi = -1 / (2 * q)
                s, h = (U - phi * V) / 2, (U + phi * V) / 2
                assert s == T * q / (q*q - w*w)
                assert h == T * w / (q*q - w*w)
                assert (j-r) * s - V/2 == 0
                assert (j-r) * h + V/2 == T
                assert s*T == U*V/2
                z = F(1, 127)
                Q, W = q+z, w+z
                shifted = 1 / ((q+w) * (Q+W))
                assert W / (Q*Q-W*W) - h/T == z*shifted
                assert Q / (Q*Q-W*W) - s/T == -z*shifted
                count += 1
    return count


def simpson(function, x0, x1, n):
    assert n % 2 == 0
    h = (x1-x0)/n
    return (h/3) * (function(x0) + function(x1) + sum(
        (2 if i % 2 == 0 else 4) * function(x0+h*i) for i in range(1, n)
    ))


def cutoff(v, rho):
    if abs(v) <= rho:
        return 1
    if abs(v) >= 2*rho:
        return 0
    z = (abs(v)-rho)/rho
    return 1/(1+exp(max(-700, min(700, 1/(1-z)-1/z))))


def saddle_checks():
    count, max_rel, max_asympt, largest_vertical = 0, 0, 0, 0
    A = 12
    for T, rho in ((32, .085), (128, .18), (512, .18), (2048, .18)):
        for alpha, d in ((.75, 1), (1, -1.5), (1.25, .5)):
            a = alpha**2
            for nu in (-.25, .25):
                for xi in (-.04, -.019, 0, .019, .04):
                    def f(z):
                        return (-A*z*z + (d+2j*pi*nu*z)*z*z/(a-z*z)
                                - 2j*pi*xi*z)

                    def gp(y):
                        return (2*A*y - 2*d*a*y/(a+y*y)**2 + 2*pi*xi
                                + 2*pi*nu*y*y*(3*a+y*y)/(a+y*y)**2)

                    def gpp(y):
                        return (2*A - 2*d*a*(a-3*y*y)/(a+y*y)**3
                                + 4*pi*nu*a*y*(3*a-y*y)/(a+y*y)**3)

                    y = 0.
                    for _ in range(8):
                        y -= gp(y)/gpp(y)
                    f0 = f(1j*y)
                    assert abs(gp(y)) < 1e-14 and y*xi <= 0
                    assert abs(f0.imag) < 1e-14 and f0.real <= 1e-14
                    assert gpp(y) > 0 and abs(y) < rho/2
                    def normalized(v):
                        return cexp(T*(f(v)-f0))

                    center = simpson(normalized, -rho, rho, 1024)
                    edge = simpson(lambda t: 1j * (
                        normalized(-rho+1j*t)-normalized(rho+1j*t)
                    ), 0, y, 128)
                    shifted = simpson(lambda x: normalized(x+1j*y),
                                      -rho, rho, 1024)
                    transition = 2 * simpson(
                        lambda x: cutoff(x, rho)*normalized(x).real,
                        rho, 2*rho, 512)
                    expected = sqrt(2*pi/(T*gpp(y)))
                    diff = abs(center-shifted-edge) / expected
                    assert diff < 2e-9
                    assert abs(center.imag) < 2e-13 and center.real+transition > 0
                    largest_vertical = max(largest_vertical, abs(edge)/expected)
                    max_rel = max(max_rel, diff)
                    if T >= 128:
                        error = abs((center.real+transition)/expected-1)
                        assert error < .001
                        max_asympt = max(max_asympt, error)
                    count += 1
    assert largest_vertical > 1e-4
    return count, max_rel, max_asympt, largest_vertical


def sinc(x):
    return sin(x)/x if x else 1.


def grid_checks():
    # Actual G6 lattice sum, with a nonconstant thermal weight throughout.
    T, j, A, b = 8192, 8192, 6., 1/32
    R = ceil(sqrt(52*T/(A-1)))
    count, balance_count = 0, 0
    worst_above, worst_stopped, margin = 0, 0, float("inf")
    for mu in (-T, T/2):
        def weight(delta):
            return exp(-mu*delta/(j+delta))

        def sample(delta, k):
            q = j+delta
            value = 0j
            for r in range(-R, R+1):
                w = r+delta
                # This range is contained in the plateau of the cutoff.
                assert abs(w) < .1*T
                g = 3*b*sinc(3*pi*b*w)*sinc(pi*b*w)
                phase = k*w/(q*q-w*w)
                value += g*cexp(-A*w*w/T + mu*T/q*w*w/(q*q-w*w)
                                + 2j*pi*phase)
            return value

        for m in range(17):
            for delta in (0., .1875, .5625, 1.):
                k = m*j*j//64
                z = sample(delta, k)
                worst_above = max(worst_above, abs(z)-1)
                if k/(j+delta)**2 >= 3*b:
                    worst_stopped = max(worst_stopped, abs(z))
                count += 1
        for freq in (1/8, 1/4, .5, 1., 2., 3.25, 16.):
            k = round(freq*j*j)
            value = simpson(lambda v: weight(v)*(1-sample(v, k).real),
                            0., 1., 256)
            assert value > .6
            margin = min(value, margin)
            balance_count += 1
    assert worst_above < 1e-12 and worst_stopped < 1e-5
    return count, balance_count, worst_above, worst_stopped, margin


def rational_checks():
    # R1 for newly included reduced nodes, in exact rational arithmetic.
    count, selections, phase_checks = 0, 0, 0
    A, h = F(5, 4), F(1, 20)
    Ap = 1/(1/A-h)
    for T in range(10, 121, 5):
        for p in range(int(A*T)+1, int(Ap*T)+1):
            for a in range(1, p):
                if gcd(a, p) != 1:
                    continue
                for q in range(1, 11):
                    distance = min((a*q) % p, (-a*q) % p)
                    assert T*distance >= (1/A-h)*p
                    count += 1

    # Explicit Fourier inversion of triangular arcs on three residue classes.
    # This checks only the reconstruction identity R6.
    for T in (31, 43):
        for k in range(-3*T, 3*T+1, 3):
            for t in range(3):
                v = (k+t)/T
                w = 1/5
                exact = w*(1+.5*cos(2*pi*(k+t)/3))*sinc(pi*w*v)**2
                inverse = sum(
                    scale*cexp(-2j*pi*t*j/3)*simpson(
                        lambda u: (1-abs(u)/w)*cexp(-2j*pi*v*u),
                        -w, w, 512
                    ) for j, scale in enumerate((1., .25, .25))
                )
                assert abs(exact-inverse) < 1e-10
                phase_checks += 1

    # Combinatorial extraction from arbitrary subsets of an arithmetic progression.
    random = Random(401)
    for M in (1, 6, 12, 60):
        for Q in range(1, 31):
            step = lcm(M, Q)
            for size in (57, 118, 217):
                points = [13+i*step for i in range(size)]
                bad = sorted(random.sample(points, ceil(size/4)))
                n = len(bad)//2
                chosen = bad[0:n*(len(bad)//n):len(bad)//n]
                assert len(chosen) == n
                gaps = [y-x for x, y in zip(chosen, chosen[1:])]
                assert min(gaps) * 16*n >= size*step
                assert all(x % M == 13 % M and x % Q == 13 % Q for x in chosen)
                selections += 1
    return count, phase_checks, selections


if __name__ == "__main__":
    print("exact basis and shifted differences", coordinate_checks())
    print("saddles, contour error, asymptotic error, vertical contribution",
          saddle_checks())
    print("G6 samples, averages, overshoot, stopband, min B", grid_checks())
    print("new fraction bounds, Fourier inversions, residue selections",
          rational_checks())
