"""Independent checks of the local filtered-bridge witness."""

from collections import defaultdict
from itertools import product
from math import cos, exp, isclose, pi, sin, sinh, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

from scalar.infrared_identity import log_partition, mean_projection


def link_readout(link, spatial_staples, temporal_staples, beta_s, beta_t, chord, direction,
                 probe=0):
    """Return ψₑ and w(R₊−R₋) for a swap at one spatial link, without editing it.

    All six staples are unit four-vectors oriented so P_q = dot(link, staple).
    temporal_staples has the future staple first and the past staple second.
    Sampling direction uniformly on S² gives the reversible fixed-chord proposal.
    """
    u = np.asarray(link, dtype=float)
    spatial = np.asarray(spatial_staples, dtype=float)
    temporal = np.asarray(temporal_staples, dtype=float)
    axis = np.asarray(direction, dtype=float)
    if u.shape != (4,) or spatial.shape != (4, 4) or temporal.shape != (2, 4):
        raise ValueError("A four-component link, four spatial staples and two temporal staples are required.")
    if not 0 < chord <= 2 or min(beta_s, beta_t) < 0 or not 0 <= probe < 4:
        raise ValueError("Invalid chord, coupling or spatial staple index.")
    if axis.shape != (3,) or not np.isclose(axis @ axis, 1):
        raise ValueError("The proposal direction must be a unit three-vector.")
    cosine = 1 - chord**2 / 2
    vector = chord * sqrt(1 - chord**2/4) * axis
    new = np.r_[cosine*u[0] - vector @ u[1:],
                cosine*u[1:] + u[0]*vector + np.cross(vector, u[1:])]
    delta = new-u
    spatial_changes = spatial @ delta
    temporal_changes = temporal @ delta
    common = min(0., beta_s * spatial_changes.sum()) - beta_t * chord
    w_r = spatial_changes[probe] / chord * np.exp(common + beta_t * temporal_changes)
    return float(w_r.mean()), float(w_r[0]-w_r[1])


def check_link_readout():
    rng = np.random.default_rng(511)
    u = rng.normal(size=4)
    u /= np.linalg.norm(u)
    staples = rng.normal(size=(6,4))
    staples /= np.linalg.norm(staples, axis=1)[:,None]
    direction = rng.normal(size=3)
    direction /= np.linalg.norm(direction)
    chord, bs, bt = 1.2, 0.9, 2.1
    score, contrast = link_readout(u, staples[:4], staples[4:], bs, bt, chord, direction)
    opposite_score, opposite_contrast = link_readout(
        u, staples[:4], staples[4:][::-1], bs, bt, chord, direction)
    assert score == opposite_score and contrast == -opposite_contrast
    assert abs(score) <= 1 and abs(contrast) <= 2
    scalar = 1 - chord**2/2
    v = chord*sqrt(1-chord**2/4) * direction
    changed = np.r_[scalar*u[0] - v@u[1:], scalar*u[1:] + u[0]*v + np.cross(v,u[1:])]
    reverse, _ = link_readout(changed, staples[:4], staples[4:], bs, bt, chord, -direction)
    action_change = (staples @ (changed-u)) @ np.array([bs,bs,bs,bs,bt,bt])
    assert abs(score + exp(action_change)*reverse) < 2e-14
    return abs(score + exp(action_change)*reverse)


def finite_state_example(periodic):
    kernel = np.array([[1.6, 0.7, 0.23], [0.7, 1.05, 0.41], [0.23, 0.41, 1.32]])
    field = np.array([-1.0, 0.2, 0.8])
    k, h, half = 2, 1, 4
    eig, vec = np.linalg.eigh(kernel)
    ground = abs(vec[:, -1])
    transition = kernel * ground[None, :] / (eig[-1] * ground[:, None])
    pi0 = ground**2
    power = np.linalg.matrix_power
    if periodic:
        filtered = (power(kernel, k) @ np.diag(field) @ power(kernel, half-k)
                    - power(kernel, k+h) @ np.diag(field) @ power(kernel, half-k-h)) / power(kernel, half)
        norm = np.trace(power(kernel, 2 * half))
        length = 2 * half
    else:
        filtered = power(transition, k) @ (np.eye(3) - power(transition, h)) @ field
        length = 2 * (k+h) + 1
    groups = defaultdict(lambda: np.zeros(3))
    mean_score = overlap = observable = score_square = norm_two = 0.0
    for path in product(range(3), repeat=length):
        if periodic:
            def at(t):
                return path[t % length]
            probability = np.prod([kernel[at(t), at(t+1)] for t in range(length)]) / norm
            f = filtered[at(0), at(half)]
            endpoints = (at(-1), at(1), at(half))
        else:
            def at(t):
                return path[t+k+h]
            probability = pi0[path[0]] * np.prod([transition[x,y] for x,y in zip(path, path[1:])])
            f = filtered[at(0)]
            endpoints = (at(-1), at(1))
        groups[endpoints] += probability * np.array([1, f, f**2])
        a_plus = field[at(k)] - field[at(k+h)]
        a_minus = field[at(-k)] - field[at(-k-h)]
        norm_two += probability * a_plus * a_minus
        x = at(0)
        for proposed in range(3):
            if proposed == x:
                continue
            weight = probability / 2
            w = field[proposed] - field[x]
            r_plus = kernel[proposed, at(1)] / kernel[x, at(1)]
            r_minus = kernel[proposed, at(-1)] / kernel[x, at(-1)]
            score = w * (r_plus + r_minus) / 2
            mean_score += weight * score
            overlap += weight * f * score
            observable += weight * w * (a_plus-a_minus) * (r_plus-r_minus)
            score_square += weight * score**2
    bridge = sum(second - first**2 / mass for mass, first, second in groups.values())
    norm_direct = sum(second for _, _, second in groups.values())
    bound = observable**2 / (16 * score_square)
    assert abs(mean_score) < 3e-13
    assert abs(observable + 4 * overlap) < 3e-13
    assert abs(norm_direct - norm_two) < 3e-13
    assert 0 < bound <= bridge
    return bound / norm_two, bridge / norm_two, abs(observable + 4 * overlap)


def electric(beta):
    def second(d):
        return exp(log_partition(beta * sqrt(1 + 2*d**2)) - log_partition(beta))

    def certificate(d):
        return d**2 / (8 * (1 + second(d)))

    optimal = minimize_scalar(lambda d: -certificate(d), bounds=(0.0001, 2), method="bounded")
    d = max([optimal.x, 2.0], key=certificate)
    cosine = 1-d**2/2
    sine = sqrt(max(0, 1-cosine**2))

    def integrand(theta):
        transverse = 2*beta*sine*sin(theta)
        factor = sinh(transverse) / transverse if transverse > 1e-9 else 1.
        log_weight = beta*(2*cosine-1)*cos(theta) - log_partition(beta)
        return 2/pi * sin(theta)**2 * exp(log_weight) * factor

    check = quad(integrand, 0, pi, epsrel=1e-12)[0]
    assert isclose(check, second(d), rel_tol=3e-11)
    pole = (1 - mean_projection(beta)**8) / (1 + mean_projection(beta)**8)
    assert 0 < certificate(d) < pole <= 1
    return d, certificate(d), pole


if __name__ == "__main__":
    print(f"Wilson swap detailed-balance residual={check_link_readout():.3g}")
    for periodic in (False, True):
        cert, variance, error = finite_state_example(periodic)
        print(f"periodic={periodic} normalized bound={cert:.8g} bridge={variance:.8g} overlap residual={error:.2g}")
    print(" beta    chord  colored certificate  exact tanh(aE)")
    for coupling in (1, 2.6, 8, 30, 100):
        print(f"{coupling:5g}" + "".join(f"{value:17.9g}" for value in electric(coupling)))
