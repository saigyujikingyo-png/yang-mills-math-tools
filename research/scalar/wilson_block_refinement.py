"""Check the curvature remainder, unitary root cost and SU(2) counterexamples."""

from math import cos, exp, pi, sin

import numpy as np
from scipy.integrate import quad


def deficit(matrix):
    return np.linalg.norm(np.eye(len(matrix)) - matrix, "fro")**2 / (2*len(matrix))


def root_cost(matrix, steps):
    angles = np.angle(np.linalg.eigvals(matrix))
    return steps**2 * np.mean(2*np.sin(angles/(2*steps))**2)


def check_paths():
    rng = np.random.default_rng(20261129)
    for size in (2, 3, 6):
        for steps in (2, 4, 9):
            matrices = [np.eye(size, dtype=complex)]
            for _ in range(steps):
                z = rng.standard_normal((size,size)) + 1j*rng.standard_normal((size,size))
                q, _ = np.linalg.qr(z)
                matrices.append(matrices[-1] @ q)
            end = matrices[-1]
            increments = np.diff(matrices, axis=0) / np.sqrt(size)
            p = np.sum(abs(increments)**2, axis=(1,2)) / 2
            remainder = steps*p.sum() - deficit(end)
            variance = steps*np.sum(abs(increments-increments.mean(axis=0))**2)/2
            root = root_cost(end, steps)
            assert abs(remainder-variance) < 2e-12
            assert remainder >= steps*np.dot(p,p)/8 - 1e-12
            assert steps*p.sum() + 1e-12 >= root >= deficit(end) - 1e-12
            angles = np.angle(np.linalg.eigvals(end))
            spectral_square = np.mean((1-np.cos(angles))**2)
            assert root-deficit(end) >= (1-steps**-2)*spectral_square/6 - 1e-12
            fine_root_cost = sum(root_cost(a.conj().T @ b, 5)
                                 for a,b in zip(matrices,matrices[1:]))
            assert steps*fine_root_cost >= root_cost(end, 5*steps) - 1e-12


def check_flux():
    for size in (16, 32, 64):
        delta = 2*pi/size**2
        unit = np.exp(1j*delta)
        def xlink(x,y):
            return np.exp(-1j*delta*(y % size))
        def ylink(x,y):
            return np.exp(1j*delta*size*(x % size)) if y % size == size-1 else 1
        for x,y in np.ndindex(size,size):
            plaquette = xlink(x,y)*ylink(x+1,y)/(xlink(x,y+1)*ylink(x,y))
            assert abs(plaquette-unit) < 2e-14
        steps = 4
        coarse_ratio = (sin(steps*delta/2)/(steps*sin(delta/2)))**2
        coefficient = (1-coarse_ratio)/delta**2
        print(f"flux L={size}: relative loss / delta^2={coefficient:.8f}, limit=1.25")
        assert abs(coefficient-1.25) < .001


def check_time_kernel():
    steps = 4
    def kernel(theta):
        return exp(-steps**2*(1-cos(theta/steps)))
    end_second = 2*steps*sin(pi/steps)*kernel(pi)
    for frequency in (500,501):
        coefficient, _ = quad(lambda theta: sin(theta)*kernel(theta), 0, pi,
                              weight="sin", wvar=frequency, epsabs=1e-15, epsrel=1e-12)
        actual = frequency**3*coefficient
        expected = (-1)**frequency*end_second
        assert abs(actual-expected) < 2e-4
        print(f"spin label l={frequency-1}: scaled sine coefficient={actual:.8f}, "
              f"asymptotic={expected:.8f}")


if __name__ == "__main__":
    check_paths()
    check_flux()
    check_time_kernel()
