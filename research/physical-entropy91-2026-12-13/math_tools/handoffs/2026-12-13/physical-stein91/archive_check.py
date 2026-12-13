"""Integer diagnostic for the conditional parity bound on fixed archived pairs.

The input files are local, optional and never modified.  They are not treated
as independent draws from the Wilson measure.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import numpy as np

HASH = "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
Q = 2 ** 12
S = 10 ** 4


def extract(root):
    buf = []
    check = sha256()
    for c in range(8):
        for i in (16, 48):
            b = (root / f"chain{c}_draw{i}.f32").read_bytes()
            assert len(b) == 6 * 12**3 * 64
            check.update(b)
            raw = np.frombuffer(b, dtype="<f4").reshape(6, 12, 12, 12, 4, 4)
            assert np.all(np.isfinite(raw)) and np.max(np.abs(raw)) < 2
            # Powers of two and truncation of binary32 are exact here.
            v = (raw.astype(np.float64) * Q).astype(np.int64)
            assert np.max(np.abs(v)) <= Q
            assert np.max(np.abs(np.sum(v * v, axis=-1) - Q**2)) < 5 * Q
            buf.append(v)
    assert check.hexdigest() == HASH, "unrecognized inputs"
    return buf


def mul(a, b):
    w = np.zeros_like(a)
    for i in range(4):
        for j in range(4):
            term = a[..., i] * b[..., j]
            if (i == j and i) or (i, j) in ((1, 3), (3, 2), (2, 1)):
                term = -term
            w[..., i ^ j] += term
    return w


def conj(a):
    w = a.copy()
    w[..., 1:] *= -1
    return w


def bonds(x, y):
    clock = x[..., 0, :] + y[..., 0, :]
    all_bonds = []
    for mu in (1, 2, 3):
        start = x[..., mu, :] - y[..., mu, :]
        end = np.roll(start, -1, axis=0)
        next_clock = np.roll(clock, -1, axis=4 - mu)
        # x_i * clock(x+i) * x_i(t+1)^(-1) * clock(x)^(-1)
        num = mul(mul(start, next_clock), mul(conj(end), conj(clock)))[..., 0]
        # Multiplying four factors costs at most 4^3*(2Q)^4 < 2^63.
        assert (2 * Q)**4 == 2**52
        s = num // 2**36                  # denominator 2^16, rounded down
        assert (1 + F(9, Q))**4 - 1 < F(1, 100)
        # xlo/b <= 2*c for positive ordered pair coefficient c.
        # Use 4.5 < 2*beta and exp(t) >= 1+t+t^2/2.
        xlo = 9 * np.maximum(100 * s - 2**16, 0)
        b = 100 * 2**16
        # Truncate t below to 3. These products now fit in signed int64.
        xlo = np.minimum(xlo, 3 * b)
        a = 2 * b * xlo + xlo * xlo
        p = S * a // (2 * b * b + a)
        assert 15 * S * b * b < 2**63
        assert np.min(p) >= 0 and np.max(p) <= S
        all_bonds.append(p)
    return np.stack(all_bonds, axis=-1)


def test(root=None):
    root = Path(root) if root else Path(__file__).resolve().parents[4] / "scalar" / "mixed_paired_cover_probe_data"
    if not root.is_dir():
        print("Archive not distributed. Optional check skipped.")
        return None
    raw = extract(root)
    results = []
    for c in range(8):
        p = bonds(raw[2 * c], raw[2 * c + 1])
        assert p.shape == (6, 12, 12, 12, 3)
        # For a fixed t, vertical two-bit rows along distinct lines use
        # independent face labels.  Any full line rules out solvability.
        line = p * np.roll(p, -1, axis=0) * np.roll(p, -2, axis=0)
        assert 3 * 12**3 * S**3 < 2**63
        sums = line.reshape(6, -1).sum(axis=1)
        results.append([int(x) for x in sums])
    low = min(map(min, results))
    hi = max(map(max, results))
    assert low == 239396858984735 and hi == 272782601383946
    assert low > 239 * S**3
    print("Archive", HASH, "48 exact D bounds scaled by", S**3, low, hi)
    return results


if __name__ == "__main__":
    test()

