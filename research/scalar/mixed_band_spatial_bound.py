"""Local SU(2) covariance inequalities for integrating the neighboring spatial layer."""

import numpy as np
from scipy.special import ive, roots_chebyu


def moments(strength):
    if strength < 1e-3:
        square = strength * strength
        return 0.25 - square / 96, 0.25 - square / 32
    mean = ive(2, strength) / ive(1, strength)
    return mean / strength, 1 - mean * mean - 3 * mean / strength


def independent_variance(strength, parallel):
    nodes, weights = roots_chebyu(160)
    weights *= np.exp(strength * (nodes - 1))
    weights /= weights.sum()
    centered = nodes - weights @ nodes
    return weights @ (parallel**2 * centered**2 + (1 - parallel**2) * (1 - nodes**2) / 3)


def unit_rows(values):
    return values / np.linalg.norm(values, axis=1)[:, None]


def main():
    rng = np.random.default_rng(175013)
    for beta in (0.3, 2.510363, 16., 128.):
        transverse_min, radial_min = moments(6 * beta)
        for case in range(180):
            field = unit_rows(rng.normal(size=(6, 4)))
            if case % 2:
                field = unit_rows(np.array([1., 0., 0., 0.]) + 0.1 * field)
            tangent = rng.normal(size=4)
            tangent -= (tangent @ field[0]) * field[0]
            tangent /= np.linalg.norm(tangent)
            total = field.sum(axis=0)
            length = np.linalg.norm(total)
            alignment = field[0] @ (total / 6)
            cosine = tangent @ (total / length)
            transverse, radial = moments(beta * length)
            variance = transverse * (1 - cosine**2) + radial * cosine**2
            assert variance + 3e-14 >= radial_min + (transverse_min - radial_min) * alignment**2
            if case < 3:
                assert abs(variance - independent_variance(beta * length, cosine)) < 2e-12
            link = unit_rows(rng.normal(size=(1, 4)))[0]
            defects = 1 - field @ link
            assert 1 - alignment**2 <= 4 * (defects[0] + defects.mean()) + 1e-14
        print(f"beta={beta:g}: uniform coefficient {beta**2 * radial_min / 3:.9f}, "
              f"ordered coefficient / beta {beta * transverse_min / 3:.9f}")
    for beta in (1e3, 1e4):
        transverse, radial = moments(6 * beta)
        assert abs(beta**2 * radial / 3 - 1 / 72) < 5e-6
        assert abs(beta * transverse / 3 - 1 / 18) < 2e-5
    print("720 six-staple geometries, S^3 conditional integrals and both scaling constants passed.")


if __name__ == "__main__":
    main()
