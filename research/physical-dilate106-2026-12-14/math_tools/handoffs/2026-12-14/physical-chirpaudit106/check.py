"""Independent, read-only checks for the chirp audit. Standard library only."""
import cmath
from fractions import Fraction as F
from math import cosh, exp, fsum, log, pi, sin, sinh


def phase_bounds():
    """Check signs, including negative momenta and both moving band edges."""
    count = 0
    for k in range(2, 26):
        eps = F(1, 2**k)
        r = eps / 16
        for u in (-r, 0, r):
            for v in (0, r):
                den = (1 + u)**2 + v**2
                assert abs(den - 1) <= eps / 4
                for y in (-500, -1, 0, 1 - eps, 1 + eps, 500):
                    slope = 1 - y / den
                    assert slope * (1 - y) > 0
                    assert abs(slope) >= eps * (1 + abs(y)) / 4
                    count += 1
    return count


def scales():
    count = 0
    # E=Q^4, H=Q^3 with fixed constants suppressed.
    for j in range(2, 16):
        Q = j**2
        E, H, root = Q**4, Q**3, j**3
        for q in range(Q, 2*Q + 1):
            tau = F(Q, q)
            d = tau * (root + F(H, Q))
            assert q*d*H == H**2 + Q*H*root <= 2*H**2
            assert (q*H**2)**2 >= E**3
            assert (Q*H**2)**4 == E**7
            assert (H**2)**2 == E**3
            for width, power in ((Q, 5), (1, 4)):
                assert (Q*H*width)**4 == E**power
            count += 1
    return count


def discrete_cover():
    # Exact finite measures, including concentrated spikes. Any violation at
    # some radius a>=1/Q occurs at 1/Q or at an atom's distance.
    cases = 0
    for Q, p in ((96, 1), (175, 2), (337, 5), (401, 3)):
        nodes = [F(Q, q) for q in range(Q, 2*Q + 1)
                 if (q - 1) % p == 0 and F(2, 3) <= F(Q, q) <= F(3, 4)]
        assert all(x - y >= F(1, 4*Q) for x, y in zip(nodes, nodes[1:]))
        atoms = [(nodes[len(nodes)//2], F(1, 2))]
        atoms += [(F(3, 8) + F(k, 64), F(1, 96)) for k in range(48)]
        assert sum(w for _, w in atoms) == 1
        for K in (20, 40, 80, 160):
            bad = []
            for x in nodes:
                acc = 0
                for a, w in sorted((max(F(1, Q), abs(x-y)), w) for y, w in atoms):
                    acc += w
                    if acc > K*a:
                        bad.append((a, x))
                        break
            selected = []
            for a, x in sorted(bad, reverse=True):
                if all(abs(x-y) > a+b for b, y in selected):
                    selected.append((a, x))
            assert all(any(abs(x-y) <= 3*b for b, y in selected) for _, x in bad)
            assert len(bad) <= sum(25*Q*a for a, _ in selected) <= F(25*Q, K)
            cases += len(nodes)
    return cases


def integral(f, a, b, n):
    """Composite Simpson on the oriented segment from a to b."""
    step = (b-a)/n
    values = [f(a), f(b)]
    values.extend((2 if i % 2 == 0 else 4)*f(a+i*step) for i in range(1, n))
    return step/3 * complex(fsum(z.real for z in values), fsum(z.imag for z in values))


def one_minus_exp_neg(x):
    """Avoid subtracting nearly equal complex numbers on a tiny circle."""
    return 2*cmath.exp(-x/2)*cmath.sinh(x/2)


def sech_test():
    worst_centre = worst_residue = 0.0
    for a in (-3.25, 0, 0.82, 3.75):
        for b in (-0.25, 0, 0.19, 0.25):
            def kernel(t):
                return cmath.exp((1j*a-b)*t)/(2*cmath.cosh(pi*t/2))
            value = integral(kernel, -36, 36, 8192)
            exact = 1/cmath.cosh(a+1j*b)
            worst_centre = max(worst_centre, abs(value-exact))
            assert value.real >= 0.96/cosh(a)
            smooth = integral(lambda t: kernel(t)*exp(-0.01*t*t), -36, 36, 8192)
            assert smooth.real >= 0.5/cosh(a)
        for b in (-1.93, -0.53, 0.55, 2.3):
            sign = 1 if a >= 0 else -1
            kappa, r = 0.07, 2.1
            def f(t):
                return cmath.exp((1j*a-b)*t-kappa*t*t)/(2*cmath.cosh(pi*t/2))
            corners = [-r, r, r+2j*sign, -r+2j*sign, -r]
            loop = sum(integral(f, x, y, 2048) for x, y in zip(corners, corners[1:]))
            target = 2*cmath.exp(kappa-abs(a)-1j*sign*b)
            worst_residue = max(worst_residue, abs(loop-target))
    assert worst_centre < 2e-12 and worst_residue < 2e-10
    return worst_centre, worst_residue


def poles():
    """Identity (B) over rationals, then actual pi/log(2) and both signs."""
    exact_count = samples = 0
    worst_cancel = worst_cauchy = 0.0
    for Q in (8, 11, 20, 32, 53):
        R, c = Q*Q*log(2), 2*pi/Q
        u, beta = pi/R, c*pi/R
        D_list = [(1+u*u)*R*j/Q for j in range(Q, 2*Q+1)]
        assert abs((16*Q**3 + beta*Q**6)/Q**3 - (16+2*pi*pi/log(2))) < 1e-12
        assert (32*log(2) - 16)*Q**3 > Q**3
        for q in range(Q, 2*Q+1):
            tau, D = F(Q, q), D_list[q-Q]
            prob = 1/(1 + exp(pi*pi/R))
            assert 1/3 <= prob <= 1/2
            assert D >= Q**2*log(2)
            for sign in (-1, 1):
                # Divide the pole equation by c and D*z by R.  The rational
                # variable x represents u. No rounding in these operations.
                for x in (F(1, 7), F(7, 191), F(11, Q**2)):
                    sr = -tau*x*x/(1+x*x)
                    si = sign*tau*x/(1+x*x)
                    assert x*(tau+sr) == sign*si and x*si == -sign*sr
                    assert (1+x*x)*(tau+sr)/tau == 1
                    assert (1+x*x)*si/tau == sign*x
                    exact_count += 1
                lam = beta+sign*1j*c
                centre = -beta*float(tau)/lam
                val = D*(float(tau)+centre)
                worst_cancel = max(worst_cancel, abs(1+cmath.exp(R-val)))
                other = (2j*pi*sign-beta*float(tau))/lam
                assert abs(other) >= Q/2 and (tau+other).real > 1
                # The q factor times the Poisson kernel is removable at centre.
                # Cauchy's integral formula gives D/lam there.
                vals = []
                for i in range(64):
                    delta = cmath.exp(2j*pi*i/64)/(4*D)
                    s = centre+delta
                    den1 = one_minus_exp_neg(lam*delta)
                    den2 = one_minus_exp_neg(beta*float(tau)+lam.conjugate()*s)
                    vals.append(one_minus_exp_neg(D*delta)*(1/den1+1/den2-1))
                worst_cauchy = max(worst_cauchy, abs(sum(vals)*lam/(64*D)-1))
            for i in range(64):
                s = cmath.exp(2j*pi*i/64)/8
                z = tau+s
                den = [1-cmath.exp(-beta*z+sign*1j*c*s) for sign in (-1, 1)]
                assert min(map(abs, den)) >= c/32
                # Logarithms avoid overflow of N and the full product.
                logg = -16*Q**3*z.real+log(abs(1/den[0]+1/den[1]-1))
                for d in D_list:
                    a = R-d*z
                    logg += max(0, a.real)+log(abs(1+cmath.exp(-a if a.real > 0 else a)))
                assert logg < -3*Q**3 + log(64*Q)
                samples += 1
    assert worst_cancel < 2e-12 and worst_cauchy < 2e-12
    return exact_count, samples, worst_cancel, worst_cauchy


def finite_spectrum():
    # Independent signed-frequency and two-point calculations for Q=8.
    Q = 8
    R, c = Q*Q*log(2), 2*pi/Q
    beta = c*pi/R
    D = [(R+pi*pi/R)*j/Q for j in range(Q, 2*Q+1)]
    cases = 0
    for j, d in enumerate(D):
        t = Q/(Q+j)
        for angle in (0, pi/9, pi/2, pi):
            # Finite symmetric partial sum and an absolute geometric tail.
            b = beta*t
            cutoff = 1600
            heat = fsum(exp(-b*abs(k))*cmath.exp(1j*k*angle).real
                        for k in range(-cutoff, cutoff+1))
            tail = 2*exp(-(cutoff+1)*b)/(1-exp(-b))
            exact = sinh(b)/(2*sinh(b/2)**2+2*sin(angle/2)**2)
            assert heat > 0 and abs(heat-exact) < tail+3e-12
            cases += 1
        # Enumerate the subset law, subtracting a common log weight.
        logs = [sum(R-t*v for l, v in enumerate(D) if mask >> l & 1)
                for mask in range(1 << len(D))]
        top = max(logs)
        weights = [exp(v-top) for v in logs]
        prob = fsum(w for mask, w in enumerate(weights) if mask >> j & 1)/fsum(weights)
        assert abs(prob - 1/(1+exp(pi*pi/R))) < 2e-14
        assert min(prob, 1-prob)*d >= Q**2*log(2)/3
    return cases


if __name__ == "__main__":
    print(f"phase={phase_bounds()} scales={scales()} cover_centres={discrete_cover()}")
    centre, residue = sech_test()
    print(f"sech_abs_error={centre:.3g} contour_abs_error={residue:.3g}")
    exact, samples, cancel, cauchy = poles()
    print(f"rational_poles={exact} circle_samples={samples} real_spectra={finite_spectrum()}")
    print(f"cancel_abs_error={cancel:.3g} cauchy_rel_error={cauchy:.3g}")
    print("PASS")
