"""Maxwell variance retained by a four-dimensional Wilson box boundary."""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr
from scipy.special import ive


def box_curl(width):
    """Extend internal edge forms by zero; include every mixed plaquette."""
    dimension = 4
    side = 2 * width + 1
    face_shape = (side + 1,) * dimension
    face_stride = (side + 1) ** dimension
    face_types = list(combinations(range(dimension), 2))
    rows, cols, values = [], [], []
    count = 0
    for axis in range(dimension):
        shape = [side] * dimension
        shape[axis] -= 1
        origins = np.indices(shape).reshape(dimension, -1) + 1
        forward = np.ravel_multi_index(origins, face_shape)
        ids = np.arange(count, count + len(forward))
        count += len(ids)
        for transverse in range(dimension):
            if transverse == axis:
                continue
            orientation = tuple(sorted((axis, transverse)))
            offset = face_types.index(orientation) * face_stride
            step = (side + 1) ** (dimension - transverse - 1)
            sign = 1 if axis < transverse else -1
            rows.extend((offset + forward, offset + forward - step))
            cols.extend((ids, ids))
            values.extend((np.full(len(ids), sign), np.full(len(ids), -sign)))

    curl = coo_matrix(
        (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(face_types) * face_stride, count),
        dtype=float,
    ).tocsr()
    center = np.ravel_multi_index((width + 1,) * dimension, face_shape)
    assert curl.getrow(center).nnz == 4
    assert curl.nnz == 6 * count
    return curl, center


def two_plaquette_projection(width):
    curl, center = box_curl(width)
    # The final coordinate has stride one, so the second probe is one step later.
    indices = [center, center + 1]
    block = np.zeros((2, 2))
    for col, index in enumerate(indices):
        probe = np.zeros(curl.shape[0])
        probe[index] = 1.
        solution = lsqr(curl, probe, atol=3e-14, btol=3e-14)
        assert solution[1] == 2
        projection = curl @ solution[0]
        assert np.max(np.abs(curl.T @ (probe - projection))) < 2e-12
        assert abs(projection @ projection - projection[index]) < 5e-12
        block[:, col] = projection[indices]
    np.testing.assert_allclose(block, block.T, atol=2e-12)
    return block


def full_covariance(lag):
    """Fourier multiplier (lambda_1+lambda_2)/lambda, via the heat kernel."""
    def integrand(t):
        b0, b1 = ive([0, 1], 2*t)
        return 4 * (b0 - b1) * b0**2 * ive(lag, 2*t)

    value, error = quad(integrand, 0., np.inf, epsabs=3e-14, epsrel=3e-14)
    assert error < 1e-13
    return value


def check_outer_source(covariance):
    """Exact-to-degree-five Gaussian quadrature at three nonzero color means."""
    lower = np.linalg.cholesky(covariance)
    points, weights = np.polynomial.hermite_e.hermegauss(3)
    weights /= np.sqrt(2*np.pi)
    nodes = np.stack(np.meshgrid(points, points, indexing="ij"), axis=-1).reshape(-1, 2)
    probabilities = np.outer(weights, weights).ravel()
    means = np.array([[.2, -.4], [-.6, .1], [.5, .5]])
    for diagonal in ([1., 0.], [-1., 1.]):
        form = np.diag(diagonal)
        centered = 1.5 * np.trace(covariance @ form @ covariance @ form)
        linear = sum(mean @ form @ covariance @ form @ mean for mean in means)
        observed = 0.
        for mean in means:
            shifted = nodes @ lower.T + mean
            values = np.sum(shifted**2 * diagonal, axis=1) / 2
            observed += probabilities @ (values - probabilities @ values)**2
        np.testing.assert_allclose(observed, centered + linear, atol=2e-14)
        assert observed > centered
    print("Two nested boxes: both shifted Gaussian variances agree with quadrature.")


def projected_face_maps(width):
    curl, center = box_curl(width)
    side = 2 * width + 2
    maps = []
    for coefficients in ([1., 0.], [-1., 1.]):
        probe = np.zeros(curl.shape[0])
        probe[center:center+2] = coefficients
        solution = lsqr(curl, probe, atol=3e-14, btol=3e-14)
        assert solution[1] == 2
        field = curl @ solution[0]
        maps.append(field[:side**4].reshape((side,) * 4))
    return np.array(maps)


def plot_shell_response():
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.colors import SymLogNorm
    from matplotlib.patches import Rectangle
    from scalar.open_gram_figure import style

    style()
    small, large = 2, 8
    field = projected_face_maps(large)
    common = slice(large - small, large + small + 2)
    field[(slice(None),) + (common,) * 4] -= projected_face_maps(small)
    origin = large + 1
    window = slice(origin - 5, origin + 6)
    fig, panels = plt.subplots(2, 2, figsize=(7.4, 5.9), layout="constrained")
    limit = np.max(np.abs(field))
    norm = SymLogNorm(linthresh=limit/40, vmin=-limit, vmax=limit)
    labels = ["中心面", "相邻时间的面差"]
    for idx, component in enumerate(field):
        sections = (component[window, window, origin, origin],
                    component[origin, origin, window, window])
        for plane, section in enumerate(sections):
            ax = panels[idx, plane]
            im = ax.imshow(section.T, origin="lower", extent=(-5.5, 5.5, -5.5, 5.5),
                           norm=norm, cmap="RdBu_r", interpolation="nearest")
            ax.add_patch(Rectangle((-2.5, -2.5), 5, 5, fill=False, lw=1.1,
                                   linestyle="--", edgecolor="#252525"))
            ax.set(title=labels[idx] + ("，1–2 平面" if plane == 0 else "，3–4 平面"),
                   xlabel=r"$x_1$" if plane == 0 else r"$x_3$",
                   ylabel=r"$x_2$" if plane == 0 else r"$x_4$（时间）",
                   xticks=[-4, -2, 0, 2, 4], yticks=[-4, -2, 0, 2, 4])
    bar = fig.colorbar(im, ax=list(panels.ravel()), shrink=.84)
    bar.set_label(r"壳预测曲率的协方差 $(Qf)_{12}$")
    fig.savefig(Path(__file__).with_name("shell-response.png"), dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", action="store_true", help="also draw two 4-D coordinate cuts")
    options = parser.parse_args()
    assert abs(full_covariance(0) - .5) < 1e-13
    cross = full_covariance(1)
    pair = np.array([[.5, cross], [cross, .5]])
    average, difference = np.array([.5, .5]), np.array([-1., 1.])
    previous = 0.
    smallest_block = None
    print("w    internal variance   exterior variance r     w^4 r     "
          "Var(shell scalar)    w^10 Var(difference)")
    for w in (1, 2, 3, 4, 5, 6):
        inside_block = two_plaquette_projection(w)
        if w == 1:
            smallest_block = inside_block
        if w == 2:
            check_outer_source(inside_block - smallest_block)
        inside = inside_block[0, 0]
        assert previous < inside < .5
        previous = inside
        outer = pair - inside_block
        assert np.linalg.eigvalsh(outer).min() > 0.
        residual = outer[0, 0]
        difference_variance = 3 * (
            (average @ outer @ average) * (difference @ outer @ difference)
            + (average @ outer @ difference)**2
        )
        print(f"{w}    {inside:.10f}        {residual:.10g}      "
              f"{w**4 * residual:.7f}   {1.5 * residual**2:.8g}     "
              f"{w**10 * difference_variance:.8g}")
    if options.figure:
        plot_shell_response()
