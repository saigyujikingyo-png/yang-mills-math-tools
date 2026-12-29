"""Offline finite checks for XMA. These do not generate Wilson samples."""
from itertools import product

import numpy as np


def rotated(bits, n):
    return ((bits << 1) | (bits >> (n - 1))) & ((1 << n) - 1)


def finite_square():
    """Integer traces before taking the two mesh limits in XMA4 and XMA6."""
    count = mismatches = enumerated = 0
    for n in (3, 4):
        # Each edge contributes two on equality and one otherwise.
        # A transfer step owns the edges of its first wall and the cross edges.
        # Any product of <= n such matrices has entries and trace <= 2^(3*n*n).
        assert 3 * n * n < 63
        dim = 1 << n
        states = range(dim)
        transfer = np.array([
            [1 << (2*n - (s ^ rotated(s, n)).bit_count() - (s ^ t).bit_count())
             for t in states] for s in states], dtype=np.int64)
        step = [transfer * ((np.arange(dim) & mask) == 0)[:, None] for mask in states]

        def trace(masks):
            table = np.eye(dim, dtype=np.int64)
            for mask in masks:
                table = table @ step[mask]
            return int(table.trace())

        if n == 3:
            # Independent edge enumeration on all 512 spin configurations.
            rows = np.array(list(product(states, repeat=n)), dtype=np.int64)
            edge_counts = np.zeros(len(rows), dtype=np.int64)
            for x, t in product(range(n), repeat=2):
                spin = (rows[:, x] >> t) & 1
                edge_counts += spin == ((rows[:, (x+1) % n] >> t) & 1)
                edge_counts += spin == ((rows[:, x] >> ((t+1) % n)) & 1)
            weights = 1 << edge_counts

        def masks(first, second, a, b):
            return [((first if (a >> x) & 1 else 0)
                     | (second if (b >> x) & 1 else 0)) for x in range(n)]

        for mesh, h in product(range(1, dim), range(1, n+1)):
            window = (1 << h) - 1
            # a = 0 is the unmodified trace. Otherwise the second band is disjoint.
            for a in range(n-h+1):
                band = ((1 << a) - 1) << h
                for offset in range(1 + int(a > 0)):
                    other = rotated(mesh, n) if offset else mesh
                    if offset and (other & mesh):
                        continue
                    across = masks(window, band, mesh, other)
                    along = masks(mesh, other, window, band)
                    value = trace(across)
                    assert value == trace(along)
                    if offset:
                        # Keeping the displaced second mesh on only one axis is wrong.
                        mismatches += value != trace(masks(mesh, mesh, window, band))
                    if n == 3:
                        valid = np.all((rows & across) == 0, axis=1)
                        assert value == int(weights[valid].sum())
                        enumerated += 1
                    count += 1
    assert (count, enumerated, mismatches) == (237, 51, 45)
    print("XMA4,6 exact two-axis traces", count, "direct sums", enumerated,
          "one-axis offset errors detected", mismatches)


def heat(matrix, t):
    energies, vectors = np.linalg.eigh(matrix)
    return (vectors * np.exp(-t * energies)) @ vectors.T


def restricted(matrix, bits, t):
    keep = [j for j in range(len(matrix)) if (bits >> j) & 1]
    result = np.zeros_like(matrix)
    if keep:
        block = np.ix_(keep, keep)
        result[block] = heat(matrix[block], t)
    return result


def nested_mesh():
    """Dyadic compression of two masks, including the trace with no return gap."""
    count = 0
    worst = 0.
    for n in (4, 5, 8):
        eye = np.eye(n)
        shift = np.roll(eye, 1, axis=0)
        generator = (2*eye - shift - shift.T) / 3
        for a, b in ((3, 12), (7, 6), (2**n - 3, 2**n - 5),
                     (2**n - 1, 2**n - 1)):
            p, q = (restricted(generator, mask, 0.) for mask in (a, b))
            for t in (.25, 1.75, 4.):
                target = restricted(generator, a & b, t)
                back = heat(generator, 4-t)
                previous = None
                for k in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512):
                    mesh = np.linalg.matrix_power(p @ q @ heat(generator, t/k) @ q @ p, k)
                    assert np.min(mesh - target) > -2e-11
                    if previous is not None:
                        assert np.min(previous - mesh) > -2e-11
                    previous = mesh
                    count += 1
                worst = max(worst, abs(np.trace((mesh-target) @ back)))
    assert count == 360 and worst < .001
    print("XMA4,6 dyadic compressions", count, "max final trace error", f"{worst:.3g}")


def support_tests():
    """Separate the two zero tests of XMA9. No cross-axis law is postulated here."""
    # Three heat ideals. Within each, an observed 4-cycle and a hidden two-state chain.
    # R merges the first two ideals with unequal weights, keeps only the hidden
    # constant vector, and kills the third ideal. Thus R < A and I-R is not positive.
    n = 4
    eye = np.eye(n)
    shift = np.roll(eye, 1, axis=0)
    cycle = (2*eye - shift - shift.T) / 4
    hidden = np.array([[1., -1.], [-1., 1.]]) / 3
    group = np.array([1., 2., 0.])
    group_projection = np.outer(group, group) / 5
    front = np.kron(group_projection, np.kron(eye, np.ones((2, 2))/2))
    active = np.kron(np.diag([1., 1., 0.]), np.eye(2*n))
    full = np.eye(len(front))
    assert np.linalg.norm(front @ front - front) < 1e-14
    assert np.min(full - front) < 0 and np.linalg.norm(active - front) > 1.
    generator = np.kron(np.eye(3), np.kron(cycle, np.eye(2)) + np.kron(eye, hidden))
    assert np.linalg.norm(front @ generator - generator @ front) < 1e-14
    bits = range(1 << n)
    all_bits = (1 << n) - 1
    # The inactive mask is intentionally independent of the active inclusion.
    families = [(i, i, j) for i in bits for j in (0, 3, all_bits)]

    def kernel(masks, t):
        out = np.zeros_like(full)
        for j, mask in enumerate(masks):
            loc = slice(2*n*j, 2*n*(j+1))
            out[loc, loc] = np.kron(restricted(cycle, mask, t), heat(hidden, t))
        return out

    def classify(value, nonzero):
        if nonzero:
            assert value > 1e-7
        else:
            assert abs(value) < 1e-11

    count = ignored = splits = 0
    projections = {m: kernel(m, 0.) for m in families}
    for t, s in ((.25, .5), (1.5, 2.), (4., 3.25)):
        current = {m: kernel(m, t) for m in families}
        half = {m: kernel(m, t/2) for m in families}
        for m in families:
            assert np.linalg.norm(front @ current[m] - current[m] @ front) < 1e-13
        back = heat(generator, 4-t)
        for f, g, length in ((front, active, 2), (full, full, 3)):
            for left, right in product(families, repeat=2):
                common = tuple(a & b for a, b in zip(left, right))
                # The two traces have different tests, even at equal time arguments.
                diff = current[left] - current[common]
                lost = full - projections[left]
                assert np.min(diff) > -1e-12
                v1 = np.trace(f @ diff @ back)
                v2 = np.trace(f @ lost @ current[right] @ back)
                classify(v1, left[:length] != common[:length])
                classify(v2, right[:length] != common[:length])
                classify(np.linalg.norm(g @ diff), v1 > 1e-7)
                classify(np.linalg.norm(g @ lost @ projections[right]), v2 > 1e-7)
                if t == 4.:
                    square = np.linalg.norm(lost @ half[right] @ f)**2
                    assert abs(v2 - square) < 1e-11
                if length == 2 and left[:2] == common[:2] and left != common:
                    ignored += 1
                count += 1
            forward, backward = heat(generator, s), heat(generator, 4-s)
            for mask, p in projections.items():
                q = np.trace(f @ (full-p) @ forward @ p @ backward)
                classify(q, any(m not in (0, all_bits) for m in mask[:length]))
                splits += 1
    assert (count, ignored, splits) == (13824, 729, 288)
    print("XMA9-10 paired support tests", count, "inactive-only left defects", ignored,
          "XMA17 split tests", splits)


if __name__ == "__main__":
    finite_square()
    nested_mesh()
    support_tests()
