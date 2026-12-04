"""Compare signed layer indices to reflected SU(2) link matrices on the two tori."""
import numpy as np


def check():
    rng = np.random.default_rng(4923991)
    cells = 0
    worst = 0.0
    for side in (4, 6):
        field = rng.normal(size=(side, side, side, 3, 4))
        field /= np.linalg.norm(field, axis=-1, keepdims=True)
        a, b, c, d = np.moveaxis(field, -1, 0)
        mat = np.stack([a+1j*b, c+1j*d, -c+1j*d, a-1j*b], axis=-1)
        mat = mat.reshape(side, side, side, 3, 2, 2)

        def dagger(x):
            return x.swapaxes(-1, -2).conj()

        def word(f, first, second, height):
            x = f[..., first, :, :]
            y = f[..., second, :, :]
            side_leg = y if height == 1 else y @ np.roll(y, -1, axis=second)
            loop = (x @ np.roll(side_leg, -1, axis=first)
                    @ dagger(np.roll(x, -height, axis=second)) @ dagger(side_leg))
            return np.trace(loop, axis1=-2, axis2=-1).real / 2

        for normal in range(3):
            ix = (-np.arange(side)) % side
            reflected = np.take(mat, ix, axis=normal)
            reflected[..., normal, :, :] = dagger(
                np.take(mat[..., normal, :, :], (ix-1) % side, axis=normal))
            for first in range(3):
                for second in range(3):
                    if first == second:
                        continue
                    for height in (1, 2):
                        true = word(reflected, first, second, height)
                        width = int(normal == first) + height * int(normal == second)
                        got = np.take(word(mat, first, second, height), (ix-width) % side, axis=normal)
                        diff = float(np.max(abs(true-got)))
                        worst = max(worst, diff)
                        assert diff < 2e-14
                        cells += true.size
    return dict(reflected_paths=cells, max_matrix_error=worst)
