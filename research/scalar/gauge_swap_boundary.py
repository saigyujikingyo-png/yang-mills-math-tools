"""Physical SU(2) one-plaquette checks of the spatial replica interface."""

from itertools import product

import numpy as np
from scipy.integrate import quad
from scipy.special import expit, ive


def singlet_check():
    for dimension in range(1, 8):
        singlet = np.eye(dimension) / np.sqrt(dimension)
        two_singlets = singlet[:, :, None, None] * singlet[None, None, :, :]
        overlap = np.vdot(two_singlets, two_singlets.swapaxes(0, 2))
        np.testing.assert_allclose(overlap, 1 / dimension, rtol=1e-13)


def one_plaquette(beta, period, labels):
    # Overall scalar factors in the transfer cancel from every normalized trace.
    orders = np.arange(labels)
    dim = orders + 1
    electric = (ive(dim, beta) / ive(1, beta))**4
    half = ive(np.abs(orders[:, None] - orders), beta / 2)
    half -= ive(orders[:, None] + orders + 2, beta / 2)
    transfer = (half * electric) @ half
    step = np.linalg.matrix_power(transfer, period // 2)
    density = step @ step
    step /= np.sqrt(np.trace(density))
    density /= np.trace(density)
    purity = np.square(density).sum()

    masks = np.array(list(product((0, 1), repeat=4)))
    count = masks.sum(axis=1)
    boundary = (masks != np.roll(masks, 1, axis=1)).sum(axis=1)
    values = np.empty((len(masks), len(masks)))
    for i, mask in enumerate(masks):
        for j, other in enumerate(masks):
            if boundary[i] and boundary[j]:
                near = np.power(dim, -float(boundary[i]))
                far = np.power(dim, -float(boundary[j]))
                values[i, j] = near @ (step**4) @ far
            elif boundary[i] or boundary[j]:
                weight = np.power(dim, -float(boundary[i] + boundary[j]))
                values[i, j] = weight @ (density.diagonal()**2)
            else:
                values[i, j] = 1. if np.array_equal(mask, other) else purity
    assert (values > 0).all() and values.max() <= 1 + 1e-12
    np.testing.assert_allclose(values, values[::-1, ::-1], atol=1e-14)
    return masks, count, values


def seam_check(beta, period, cutoff, compare_cutoff):
    masks, count, values = one_plaquette(beta, period, cutoff)
    _, _, refined = one_plaquette(beta, period, compare_cutoff)
    np.testing.assert_allclose(values, refined, atol=3e-10, rtol=1e-9)
    blocks = masks.shape[1]
    radius = np.log(4 * blocks + 3)

    def weights(x):
        p = expit(x)
        return p**count * (1-p)**(blocks-count)

    def mean_count(x, y):
        joint = weights(x)[:, None] * values * weights(y)
        return (count @ joint).sum() / joint.sum()

    # Integrate one of the two field derivatives exactly by differencing its endpoints.
    response = quad(lambda x: mean_count(x, radius) - mean_count(x, -radius),
                    -radius, radius, epsabs=3e-13)[0]
    v = (weights(-radius) @ values @ weights(radius)) / (weights(-radius) @ values @ weights(-radius))
    np.testing.assert_allclose(response, -2 * np.log(v), atol=5e-13)
    purity = values[0, -1]
    assert (1-purity)/np.e - 1e-13 <= -np.expm1(-response/2) <= np.e*(1-purity) + 1e-13
    proper = values[1:-1, :].max()
    print(f"beta={beta:5g}  n={period}  u={purity:.10f}  "
          f"max partial={proper:.8f}  finite-field response={response:.9g}")


def haar_check():
    for beta in (8., 32., 128., 512.):
        # The area estimate uses c=1/6 in the four-dimensional probability.
        t = beta / 6
        exact = 2 * ive(1, t) / t
        integral = quad(lambda angle: (2 / np.pi) * np.sin(angle)**2
                        * np.exp(-t*(1-np.cos(angle))), 0, np.pi, epsabs=1e-14)[0]
        np.testing.assert_allclose(integral, exact, rtol=2e-13)
        # For a degree-j Peter-Weyl space, this trace is (j+1)^2 times the scalar.
        for j in (0, 1, 4):
            band_trace = sum(exact for _ in range((j+1)**2))
            np.testing.assert_allclose(band_trace, (j+1)**2 * integral, rtol=2e-13)


if __name__ == "__main__":
    singlet_check()
    haar_check()
    for beta, size in ((2.3, 22), (8., 30), (32., 48), (128., 80), (512., 150)):
        seam_check(beta, 2, size, size + 20)
