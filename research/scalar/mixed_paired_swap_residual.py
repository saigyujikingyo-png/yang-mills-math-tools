"""Four-endpoint Haar compression identities on finite probability spaces."""

import numpy as np


def determinant_kernel(kernel):
    return (np.einsum("ik,jl->ijkl", kernel, kernel)
            - np.einsum("il,jk->ijkl", kernel, kernel)) / 2


def four_mean(table, row_mass, col_mass):
    return np.einsum("i,j,k,l,ijkl->", row_mass, row_mass, col_mass, col_mass, table)


def four_condition(table, row_posterior, col_posterior):
    return np.einsum("ai,bj,ck,dl,ijkl->abcd", row_posterior, row_posterior,
                     col_posterior, col_posterior, table, optimize=True)


def endpoint_read(prior, channel):
    marginal = prior @ channel
    return marginal, (prior[:, None] * channel / marginal).T


def spectral(kernel, row_mass, col_mass):
    operator = np.sqrt(row_mass)[:, None] * kernel * np.sqrt(col_mass)[None, :]
    squares = np.linalg.svd(operator, compute_uv=False)**2
    s = np.sum(squares)
    fourth = np.sum(squares**2)
    determinant = determinant_kernel(kernel)
    assert np.isclose(2 * four_mean(abs(determinant)**2, row_mass, col_mass), s**2 - fourth)
    return s, fourth


def step(kernel, row_mass, col_mass, row_channel, col_channel):
    new_rows, row_posterior = endpoint_read(row_mass, row_channel)
    new_cols, col_posterior = endpoint_read(col_mass, col_channel)
    coarse = row_posterior @ kernel @ col_posterior.T
    det = determinant_kernel(kernel)
    coarse_det = determinant_kernel(coarse)
    first = four_condition(det, row_posterior, col_posterior)
    second = four_condition(abs(det)**2, row_posterior, col_posterior)
    assert np.allclose(first, coarse_det)
    residual = four_mean(second - abs(first)**2, new_rows, new_cols)
    fine_s, fine_fourth = spectral(kernel, row_mass, col_mass)
    coarse_s, coarse_fourth = spectral(coarse, new_rows, new_cols)
    lost = fine_s**2 - coarse_s**2
    assert np.isclose(2 * residual, lost - (fine_fourth - coarse_fourth))
    assert -1e-12 <= 2 * residual <= lost + 1e-12
    epsilon = 2 * residual / lost if lost > 1e-12 else 0.
    return (coarse, new_rows, new_cols), (coarse_s / fine_s)**2, epsilon, residual


def channels(seed, start, end):
    rng = np.random.default_rng(seed)
    weights = rng.gamma(1.3, .5, (start, end))
    for i in range(start):
        weights[i, i % end] += 3
    return weights / weights.sum(axis=1, keepdims=True)


def hierarchy(kernel, row_mass, col_mass):
    row_channels = [channels(78, 5, 3), channels(881, 3, 2), np.ones((2, 1))]
    col_channels = [channels(995, 4, 3), channels(87, 3, 2), np.ones((2, 1))]
    state = (kernel, row_mass, col_mass)
    s0, fourth = spectral(*state)
    cumulative, mixture = 1., 0.
    details = []
    for row_channel, col_channel in zip(row_channels, col_channels):
        state, g2, epsilon, residual = step(*state, row_channel, col_channel)
        weight = cumulative * (1 - g2)
        details.append((weight, epsilon, residual))
        mixture += weight * epsilon
        cumulative *= g2
        s, fourth_coarse = spectral(*state)
        assert np.isclose(mixture + cumulative * (1 - fourth_coarse / s**2), 1 - fourth / s0**2)
    direct_row = row_channels[0] @ row_channels[1] @ row_channels[2]
    direct_col = col_channels[0] @ col_channels[1] @ col_channels[2]
    _, _, _, direct_residual = step(kernel, row_mass, col_mass, direct_row, direct_col)
    assert np.isclose(direct_residual, sum(item[2] for item in details))
    assert np.isclose(mixture, 1 - fourth / s0**2)
    return mixture, cumulative, details


def gradient_test(kernel, derivative, row_mass, col_mass):
    # Differentiate the first row of each two-by-two determinant.
    differentiated = (np.einsum("ik,jl->ijkl", derivative, kernel)
                      - np.einsum("il,jk->ijkl", derivative, kernel)) / 2
    explicit = 2 * four_mean(abs(differentiated)**2, row_mass, col_mass)
    f = kernel.conj() * np.sqrt(col_mass)
    v = derivative.conj() * np.sqrt(col_mass)
    covariance = (f.T * row_mass) @ f.conj()
    complement = covariance.trace() * np.eye(len(col_mass)) - covariance
    gram = sum(prob * np.vdot(vector, complement @ vector) for prob, vector in zip(row_mass, v))
    assert np.isclose(explicit, gram)
    return abs(gram - explicit)


def main():
    rows = np.array([2, 3, 1, 2, 4]) / 12
    cols = np.array([1, 4, 2, 3]) / 10
    rng = np.random.default_rng(10487)
    kernel = rng.gamma(1.5, 1.2, (len(rows), len(cols))) + .1
    impurity, coarsest_weight, levels = hierarchy(kernel, rows, cols)
    print(f"real kernel, fine impurity={impurity:.10f}, point weight={coarsest_weight:.10f}")
    for j, (weight, epsilon, _) in enumerate(levels, 1):
        print(f"level {j}: weight={weight:.10f} epsilon={epsilon:.10f}")
    complex_kernel = kernel + 1j * rng.normal(size=kernel.shape)
    hierarchy(complex_kernel, rows, cols)
    derivative = rng.normal(size=kernel.shape) + 1j * rng.normal(size=kernel.shape)
    row_error = gradient_test(complex_kernel, derivative, rows, cols)
    col_error = gradient_test(complex_kernel.T, derivative.T, cols, rows)
    left = np.array([.3, 2.1, .7, .1, 3.5])
    right = np.array([.2, .7, 1., 3.4])
    rank_one = np.outer(left, right)
    pure, transmitted, _ = hierarchy(rank_one, rows, cols)
    assert abs(pure) < 1e-13 and transmitted < .5
    assert gradient_test(rank_one, np.outer(left[::-1], right), rows, cols) < 1e-12
    flat = np.full(3, 1 / 3)
    zero_coarse = np.eye(3) - 1 / 3
    state, g2, _, residual = step(zero_coarse, flat, flat, np.ones((3, 1)), np.ones((3, 1)))
    assert np.linalg.norm(state[0]) < 1e-14 and g2 < 1e-14 and residual > 0
    # Same hidden flip for all four observations violates conditional independence.
    shared = np.array([[3., 1.], [1., 2.]])
    flip = shared[::-1, ::-1]
    conditional_det = (np.linalg.det(shared) + np.linalg.det(flip)) / 4
    det_of_conditional = np.linalg.det((shared + flip) / 2) / 2
    assert np.isclose(conditional_det, 2.5) and np.isclose(det_of_conditional, 2.625)
    print(f"rank-one, coarse weight={transmitted:.10f}, defect={pure:.3g}")
    print(f"complex gradient Gram, maximum error={max(row_error, col_error):.3g}")
    print(f"shared hidden flip: conditional D={conditional_det:.3f}, D(coarse)={det_of_conditional:.3f}")


if __name__ == "__main__":
    main()
