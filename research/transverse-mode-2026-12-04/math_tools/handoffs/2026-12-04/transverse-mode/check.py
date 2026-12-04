"""Check the moving-mode ratios, Wilson constants, link phases and archived frames."""

import hashlib
import itertools
import math
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.integrate import quad
import sympy as sp


HERE = Path(__file__).resolve().parent
FRAME_HASHES = {
    "frames.npz": "be3838cae28654e9ca0a39cc84a24f640cbbe3433d4053ab16636b6ff155592f",
    "paired.npz": "1d97997e0e6f53eda6597330009011fb43a5ecf784f2248561299e7e5092885b",
}


def filter_weight(energy, order, step):
    if energy == 0 and order == 1:
        return step
    return (-math.expm1(-step * energy))**order / energy


def integral(function):
    value, error = quad(function, 0, np.inf, epsabs=2e-12, epsrel=1e-10, limit=160)
    assert value > 0 and error < 2e-8 * value
    return value


def gapped_integral(t, u, order, step, edge):
    # Continuous density (m-edge)^(3/2) exp(-(m-edge)). Remove the common
    # exp(-t*edge)/(2*t^(5/2)), preserving the absolute Fourier normalization.
    def scaled(y):
        mass = edge + y / t
        energy = math.hypot(mass, math.sqrt(u / t))
        exponent = (2 * edge * y + y*y/t + u) / (energy + edge)
        return y**1.5 * math.exp(-exponent - y/t) * filter_weight(energy, order, step)

    return integral(scaled)


def gapless_log_integral(t, u, order, step):
    # Continuous density m^6 exp(-m). Variable m=y*sqrt(p/t) resolves the
    # shrinking momentum shell. At rest the correct variable is m=y/t.
    momentum = math.sqrt(u / t)
    scale = math.sqrt(momentum / t) if momentum else 1/t
    reference_weight = filter_weight(momentum, order, step) if momentum else step

    def scaled(y):
        mass = y * scale
        energy = math.hypot(mass, momentum)
        exponent = t * mass * (mass / (energy + momentum))
        return y**6 * math.exp(-mass - exponent) * filter_weight(energy, order, step) / reference_weight

    return -t*momentum + 7*math.log(scale) + math.log(reference_weight * integral(scaled)/2)


def check_modes():
    step, u1, u2 = .7, .5, 2.
    orders = (0, 1, 2, 4)
    # Check the signed time stencil at one fixed spatial momentum, without
    # reassigning sqrt(u/t) separately at the internal time shifts.
    t0, edge0 = 5.5, .8
    p2 = u2/t0
    for order in orders:
        stencil = 0.
        for j in range(order + 1):
            t = t0 + j*step
            unscaled = math.exp(-t*edge0)/(2*t**2.5)
            stencil += (-1)**j*math.comb(order, j)*unscaled*gapped_integral(t, p2*t, 0, step, edge0)
        filtered = math.exp(-t0*edge0)/(2*t0**2.5)*gapped_integral(t0, u2, order, step, edge0)
        assert abs(stencil-filtered) < 5e-10*filtered
    for edge in (.8, 1.6):
        target = math.exp(-(u2-u1)/(2*edge))
        for order in orders:
            ratios = [
                gapped_integral(t, u2, order, step, edge) / gapped_integral(t, u1, order, step, edge)
                for t in (64, 4096, 2**19)
            ]
            assert abs(ratios[-1] - target) < 1e-5
            assert abs(ratios[-1] - target) < abs(ratios[0] - target)/100
        assert abs((u2-u1)/(4*math.log(1/target)) - edge/2) < 1e-14
    for order in orders:
        ratios = [
            gapless_log_integral(t, u2, order, step) - gapless_log_integral(t, u1, order, step)
            for t in (64, 1024, 16384)
        ]
        assert ratios[2] < ratios[1] < ratios[0] and ratios[2] < -80
    zero_first = gapless_log_integral(16384, u2, 1, step) - gapless_log_integral(16384, 0, 1, step)
    assert zero_first < -100

    # Pointwise multiplier identity and uniform bound include non-integer
    # physical steps, very small masses and all four difference orders.
    for t, m, order in itertools.product((.3, 8., 160.), (1e-6, .2, 1.7, 9.), orders):
        e1, e2 = (math.hypot(m, math.sqrt(u/t)) for u in (u1, u2))
        raw = math.exp(-t*(e2-e1))
        stable = math.exp(-(u2-u1)/(e1+e2))
        assert abs(raw - stable) < 4e-13
        ratio = filter_weight(e2, order, step)/filter_weight(e1, order, step)
        assert ratio <= (u2/u1)**(max(0, order-1)/2) + 1e-14

    for t, step in ((.04, .04), (2., .4), (12., 12.)):
        values = []
        for m in (0, .01, .3, .8, 2., 18.):
            e2 = math.hypot(m, math.sqrt(u2/t))
            values.append(math.exp(-u2/(e2+m))*filter_weight(e2, 1, step)/filter_weight(m, 1, step))
        assert all(x < y for x, y in zip(values, values[1:]))
        if t == step:
            assert values[0] >= math.exp(-2*math.sqrt(u2*t))
    print("Moving shell integrals: 8 continuous gapped limits, 4 gapless limits, and the zero-momentum first difference.")


def log_sparse_shell(log_inverse_mass, index, t, momentum):
    mass = math.exp(-log_inverse_mass)
    energy = math.hypot(mass, momentum)
    if energy == 0:
        # Double precision rounds exp(-L) to zero. log(g_2(m))=-L+O(m)
        # and t*m is below the displayed precision for both tested times.
        return -(index + 1) * log_inverse_mass
    log_filter = 2*math.log(-math.expm1(-energy)) - math.log(energy)
    return -index*log_inverse_mass - t*energy + log_filter


def check_sparse_zero():
    # The denominator at and below shell j is <=2 exp(-(j+1)L_j):
    # consecutive log exponents increase by >=16. The preceding shells
    # have total weighted mass <1 and their exponent is L_j^(3/2)/16.
    assert math.exp(-16)/(1 - math.exp(-16)) < 1
    assert math.exp(16) >= 16*(2 + 1)   # sqrt(L_2) >=16(j+1) at j=2
    # exp(2L)>=1+2L+2L^2>=4L for L>=16. Thus sqrt(L) at least
    # doubles at each step, preserving sqrt(L_j)>=16(j+1).
    assert 1 + 2*16 + 2*16**2 > 4*16
    # For each fixed inverse order q, j>=q+1 gives
    # lambda_j m_j^{-q} <= exp(-L_j) <= exp(-16j).
    assert math.exp(-16)/(1-math.exp(-16)) < 1/100
    levels = [16., math.exp(32.)]
    for level in levels:
        t, p = level**2/16, 4/level
        estimates = {}
        for momentum in (0., p, 2*p):
            terms = [log_sparse_shell(L, i, t, momentum) for i, L in enumerate(levels, 1)]
            estimates[momentum] = float(np.logaddexp.reduce(terms))
        # An all-shell lower bound: e^{-t m_j} e^{3L_j/4}/(3L_j).
        # Its logarithm grows without bound since t_j*m_j<=1 for L_j>=16.
        lower = .75*level - math.log(3*level) - t*math.exp(-level)
        log_ratio = estimates[p] - estimates[0.]
        assert log_ratio > lower and lower > 8
        if level == levels[1]:
            assert lower > 1e13
            assert estimates[2*p] - estimates[p] < -1e13
        print(f"Sparse ell=2, L={level:.6g}: two-shell log ratio={log_ratio:.6g}, all-shell log lower bound={lower:.6g}.")


def check_wilson_constants():
    b = sp.symbols("b", positive=True)
    mu = 1 - 3/(2*b)
    lam = (b - sp.Rational(3, 2))/(b + 2)
    s = 1/(4 + 6*b)
    face_lower = 2*(2*s + 3*s/(3 + 12*b))/(3 + 12*b)
    lower_certificate = (486*b**2*face_lower - 19)*(4+6*b)*(3+12*b)**2
    assert sp.cancel(lower_certificate - 18*(b-2)*(384*b**2+190*b+19)) == 0
    mixed = sum(math.comb(4, k)*4**(k-1)*b**(2-k) for k in (2, 3, 4))
    generic_cap = 16*b*(1-2*lam*mu+lam**2) + 32*lam**2 + mixed
    assert sp.cancel((104-generic_cap)*(b+2)*b**2 - (132*(b-2)**2 + 336*(b-2) + 16)) == 0
    xy = 8*b*(1-2*lam*mu+lam**2) + 16*lam**2
    assert sp.cancel(xy - (40 - 98/(b+2))) == 0
    shear_cap = xy + 16*b*(1-mu**2) + 2*mixed
    assert sp.cancel(shear_cap - (136-98/(b+2)+92/b+128/b**2)) == 0
    assert sp.cancel((379-2*shear_cap)*(b+2)*b**2 - (b-2)*(107*b**2+440*b+256)) == 0
    assert F(19, 486)/3 == F(19, 1458)
    assert F(19, 1458)/104 == F(19, 151632)
    assert F(19, 486)/208 == F(19, 101088)
    assert F(19, 486)/F(379, 2) == F(19, 92097)
    print("Wilson constants: exact positive polynomials on beta>=2, including both radial same-edge terms.")


def check_jensen():
    u, a = sp.symbols("u a", positive=True)
    phi = u**(-a)/(1+u)
    assert sp.simplify(-phi.diff(u)/phi - (a/u + 1/(1+u))) == 0
    curvature = a*(a+1)/u**2 + 2*a/(u*(1+u)) + 2/(1+u)**2
    assert sp.simplify(phi.diff(u, 2)/phi - curvature) == 0
    # a=k-1 can be zero; the same differentiated expressions are regular.
    spectra = [
        [(F(1, 7), F(1, 3)), (F(2, 3), F(9, 7)), (F(1), F(4))],
        [(F(1, 21), F(2, 3)), (F(3, 8), F(1, 7)), (F(15, 16), F(5, 4))],
    ]
    budgets = []
    for atoms in spectra:
        nu = [(x, w*(1-x*x)) for x, w in atoms]
        budgets.append((sum(w for x, w in nu), sum(w/x for x, w in nu)))
    c, cap = min(h for h, _ in budgets), max(upper for _, upper in budgets)
    r = c/cap
    for k in range(1, 21):
        differences = []
        for atoms in spectra:
            direct = sum(w*x**k*(1-x) for x, w in atoms)
            from_nu = sum(w*(1-x*x)*x**k/(1+x) for x, w in atoms)
            assert c*r**k/(1+r) <= direct == from_nu <= cap/2
            differences.append(direct)
        for l, other in itertools.permutations(differences):
            assert l/other >= 2*r**(k+1)/(1+r)
        atom = F(2, 7)
        assert (1-atom**2)*atom**k/(1+atom) == atom**k*(1-atom)
    print("Jensen: derivative and curvature identities, exact two-measure first-difference and ratio checks for 20 orders.")


def check_edge_phases(side, rng):
    sites = list(itertools.product(range(side), repeat=3))
    roots = np.exp(2j*np.pi*np.arange(side)/side)
    basis = np.array([[[1, 0], [0, 1]], [[0, 1j], [1j, 0]],
                      [[0, 1], [-1, 0]], [[1j, 0], [0, -1j]]], dtype=complex)
    links = {}
    for site in sites:
        for direction in range(3):
            q = rng.normal(size=4)
            links[site, direction] = np.einsum("j,jab->ab", q/np.linalg.norm(q), basis)
    edges = {}

    def shifted(site, direction):
        return tuple((coordinate + (direction == j)) % side for j, coordinate in enumerate(site))

    for base in sites:
        for direction, sign in ((0, 1), (1, -1)):
            head = shifted(base, direction)
            above = shifted(base, 2)
            active_base = (base[0]+base[1]) % 2 == 0
            assert active_base != ((head[0]+head[1]) % 2 == 0)
            active = base if active_base else head
            assert active[2] == base[2]
            segment = [links[base, direction], links[head, 2], links[above, direction].conj().T,
                       links[base, 2].conj().T]
            # Extract the actual real quaternion coefficient by linearity
            # in the active link; the backward z edge uses conjugation.
            staple = []
            for unit in basis:
                product = segment.copy()
                product[3 if active_base else 1] = unit.conj().T if active_base else unit
                staple.append(np.trace(product[0] @ product[1] @ product[2] @ product[3]).real/2)
            edges.setdefault(active, []).append((base[2], sign, np.array(staple)))

    assert len(edges) == side**3//2
    for active, staples in edges.items():
        assert [height for height, _, _ in staples] == [active[2]]*4
        assert sorted(sign for _, sign, _ in staples) == [-1, -1, 1, 1]
        real = sum(sign*staple for _, sign, staple in staples)
        matrix = rng.normal(size=(4, 4))
        covariance = matrix.T @ matrix
        for mode in range(side):
            weighted = sum(roots[(mode*height) % side]*sign*staple for height, sign, staple in staples)
            np.testing.assert_allclose(weighted, roots[(mode*active[2]) % side]*real, atol=2e-14, rtol=0)
            np.testing.assert_allclose(np.vdot(weighted, covariance @ weighted), real @ covariance @ real,
                                       atol=1e-12, rtol=1e-14)
    print(f"Periodic {side}^3: all {len(edges)} active z edges, all {side} Fourier modes, actual SU(2) face staples.")


def check_frames():
    for name, expected in FRAME_HASHES.items():
        with (HERE/name).open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        assert digest == expected, (name, digest)
        print(f"{name} SHA-256 {digest}")
    sys.stdout.flush()
    subprocess.run([sys.executable, "-B", "analyze.py"], cwd=HERE, check=True)


if __name__ == "__main__":
    check_modes()
    check_sparse_zero()
    check_wilson_constants()
    check_jensen()
    rng = np.random.default_rng(384729)
    for side in (4, 6):
        check_edge_phases(side, rng)
    check_frames()
    print("All transverse-mode checks passed.")
