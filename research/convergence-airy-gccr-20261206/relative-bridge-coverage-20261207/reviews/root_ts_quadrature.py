"""Independent positive S3 integral for the coherent actual eleven-face pair.

Floating diagnostic only; the all-tail rational certificate is transverse/checks.py.
Run with mpmath, at 90 decimal digits.
"""
import json
import mpmath as mp

mp.mp.dps = 90


def z4(r):
    return 1 if not r else 2 * mp.besseli(1, r) / r


def pair_mass(beta, sign):
    # v has field 5 beta e0 + sign beta u. Positive Haar integral over u.
    def density(theta):
        x = mp.cos(theta)
        neighbor_radius = beta * mp.sqrt(26 + sign * 10 * x)
        return (2 / mp.pi) * mp.sin(theta)**2 * mp.exp(5 * beta * x) * z4(neighbor_radius)
    return mp.quad(density, [0, mp.pi / 4, mp.pi / 2, 3 * mp.pi / 4, mp.pi])


if __name__ == "__main__":
    results = {}
    for value in [1, 4]:
        beta = mp.mpf(value)
        z0, z1 = pair_mass(beta, 1), pair_mass(beta, -1)
        results[str(beta)] = {
            "bias": mp.nstr((z0 - z1) / (z0 + z1), 76),
            "z1_over_z0": mp.nstr(z1 / z0, 76),
            "method": "90-digit positive S3 one-dimensional conditional integral; floating diagnostic only",
        }
    print(json.dumps(results, indent=2))
