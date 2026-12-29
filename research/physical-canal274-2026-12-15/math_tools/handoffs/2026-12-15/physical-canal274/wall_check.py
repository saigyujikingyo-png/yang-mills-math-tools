"""Finite bridges, signed flag difference, and the return weight."""
from itertools import product
from fractions import Fraction as F
import numpy as np


def mat_pow(x, t):
    return np.linalg.matrix_power(x, t)


def part(m, order):
    a = np.eye(m[0].shape[0], dtype=object)
    for i in order:
        a = a @ m[i]
    return a


def audit():
    ns, nc, nr, overlap = 0, 0, 0, 0
    # Build positive integer heat steps and a killed substep.
    for n in (2, 3, 4):
        for seed in range(1, 6):
            r = np.fromfunction(lambda i, j: (i**2 + 3*j + seed) % 7 + 1, (n,n)).astype(int).astype(object)
            b = r @ r.T + np.eye(n, dtype=object) * (2*seed+1)
            t = b + np.ones_like(b) * (seed+1)
            kill = np.diag([int(i != n-1) for i in range(n)]).astype(object)
            s = kill @ b @ kill
            for lens in product((1, 2), repeat=3):
                z = int(np.trace(mat_pow(t, sum(lens)+2)))
                back = t @ t
                TT = [mat_pow(b,l) for l in lens]
                SS = [mat_pow(s,l) for l in lens]
                # Sum the 8 flag assignments by counts as well as as matrices.
                total = np.zeros_like(t)
                for pattern in product((0, 1), repeat=3):
                    steps = [v if p else u-v for p,v,u in zip(pattern,SS,TT)]
                    combined = part(steps, range(3))
                    assert (combined >= 0).all()
                    total += combined
                    nc += 1
                    # refine every interval of length 2, with exactly the same marked mass
                    digits = [range(sum(lens[:j]), sum(lens[:j+1])) for j in range(3)]
                    refined = np.zeros_like(t)
                    for row in product((0, 1), repeat=sum(lens)):
                        if tuple(int(all(row[i] for i in line)) for line in digits) == pattern:
                            refined += part([b-s, s], row)
                    assert np.array_equal(refined, combined)
                    # endpoint bridge reweighting with a rational, strictly positive, non-unit end tilt
                    a = [i+seed for i in range(n)]
                    direct = F(int(np.trace(combined @ back)), z)
                    actual = F(0)
                    raw = F(0)
                    for x, y in product(range(n), repeat=2):
                        mass = a[x]*int(combined[x,y])*a[y]
                        raw += F(mass, z)
                        actual += F(mass, z)*F(int(back[y,x]), a[x]*a[y])
                    assert direct == actual
                    nr += (actual != raw)
                    ns += 1
                assert np.array_equal(total, mat_pow(b,sum(lens)))
                # wrong orientation/placement of the through piece can be detected
                overlap += int(np.trace(SS[0]@TT[1]@SS[2]@back) != np.trace(SS[0]@SS[2]@TT[1]@back))
    print('wall flags/refinements', nc, 'return checks', ns, 'wrong weights', nr,
          'wrong order', overlap)
    assert (nc, ns) == (960, 960) and nr > 700 and overlap > 90


if __name__ == '__main__':
    audit()
