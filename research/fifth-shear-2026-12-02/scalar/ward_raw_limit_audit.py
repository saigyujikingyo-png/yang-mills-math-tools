"""Replay the pinned compact-window row and check limits and raw precision bounds."""

from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import subprocess
import sys


PACKAGE = Path(__file__).resolve().parents[1] / "math_tools/handoffs/2026-12-02/wilson-window-scale"
A, C = F(1, 128), F(1, 7)
GAMMA = (1 - A) / (1 - C)
D = GAMMA**-5
START = 7


def replay():
    hashes = {
        "windows.py": "70e2a9b6dc3f212b7f63a090b350ad3628bfcbda7386307066bab4a5addf1c33",
        "controls.py": "cd4ae43627e2e8d80a725370f366db68a061ef089a0a58ff6fa035a5859bf9fb",
    }
    for name, digest in hashes.items():
        assert sha256((PACKAGE / name).read_bytes()).hexdigest() == digest
    raw = subprocess.check_output([
        sys.executable, "-B", str(PACKAGE / "windows.py"), "aggregate",
        "--start", "7", "--levels", "3", "--degree", "4", "--raw",
    ])
    digest = sha256(raw).hexdigest()
    assert digest == "c4f3bfa3af5df774ed47c480fdc4406a34b9984bc82ba589e15914234a5302ae"
    label, pairs = raw.decode().splitlines()
    assert label == "ladder [7, 8, 9]"
    row = {int(t): F(c) for t, c in (entry.split("=") for entry in pairs.split())}
    assert (len(row), min(row), max(row)) == (28, 8, 39)
    assert sum(row.values()) == sum(k * c for k, c in row.items()) == 0
    controls = subprocess.check_output([sys.executable, "-B", str(PACKAGE / "controls.py")], text=True)
    blocks = [["+", 7, 81], ["-", 93, 291], ["+", 336, 5360], ["-", 6204, 17270], ["+", 19990, 31003]]
    assert str(blocks) in controls
    with gzip.open(PACKAGE / "first-row.json.gz", "rt") as source:
        assert len(json.load(source)["terms"]) == 9823
    screen = json.loads((PACKAGE / "screen-results.json").read_text())
    vacuum_counts = screen["vacuum_working_negative"]
    assert vacuum_counts == {"1": 35, "2": 0, "3": 0}
    return dict(raw_sha256=digest, raw_terms=len(row),
                raw_l1=float(sum(map(abs, row.values()))), screen_vacuum=vacuum_counts)


def positive_window_bounds():
    # If y=1-1/(14 gamma^(K-1)), then y^k >= 1/2 at all first K ladder sites.
    bernstein_floor = (F(1, 2) - C) / (1 - C) - D / 2
    raw_growth = F(13, 14) * GAMMA**2 * bernstein_floor / 14**2
    assert bernstein_floor > F("0.17608") and raw_growth > F(1, 900)
    # exp(5)>128 and exp(32/9)<64, by a Taylor lower bound and geometric tail.
    assert sum(F(5)**k / factorial(k) for k in range(13)) > 128
    x, degree = F(32, 9), 16
    exp_hi = sum(x**k / factorial(k) for k in range(degree + 1))
    first = x**(degree + 1) / factorial(degree + 1)
    exp_hi += first / (1 - x / (degree + 2))
    assert exp_hi < 64 and 1 + 3 + F(9, 2) > 7
    assert 3 * GAMMA < F(7, 2)
    largest_weight = F(1, 2**36)
    assert largest_weight / (1 - largest_weight) < D / 127
    return bernstein_floor, raw_growth


def counterexample():
    bernstein_floor, raw_growth = positive_window_bounds()
    x = F(521, 1000)
    assert A < x**7 < C and x**8 < A
    # Sum d^(-i) x^k_i. At and beyond k=35 each increment is at least four.
    k, partial = START, F(0)
    for i in range(14):
        partial += x**k / D**i
        k = int(GAMMA * k)
    assert k == 35 and int((GAMMA - 1) * k) >= 4 and x**4 < D
    bulk = partial + x**k / (D**14 * (1 - x**4 / D))
    assert bulk < F("0.113976")
    effective_start = START - 1 / (GAMMA - 1)
    # log(gamma) >= (gamma-1)/gamma. This also bounds the smaller sum without d^(-1).
    sparse_constant = GAMMA**11 * factorial(4) / ((GAMMA - 1) * effective_start**5)
    assert sparse_constant < 6500
    sparse_scale = F(1, 2**40)
    sparse_mass = sparse_scale / 63
    fixed_initial = (1 - sparse_mass) * (x**7 - A) / (1 - A)
    diagonal_lower = 2 * bernstein_floor - bulk - sparse_scale * sparse_constant
    assert 2 * D < 1 and fixed_initial > F("0.0026279")
    assert 2 * bernstein_floor - F("0.113976") - 6500 * sparse_scale > F("0.23818")
    inverse_moment = (1 - x)**-5 + sparse_scale + 2 * D * 14**5
    assert inverse_moment < 518000
    return dict(fixed_limit_upper=-float(fixed_initial), diagonal_floor=float(diagonal_lower),
                M5_uniform_ceiling=float(inverse_moment), raw_l1_growth_constant=float(raw_growth),
                bulk_all_degrees_negative_magnitude_upper=float(bulk))


if __name__ == "__main__":
    print(json.dumps(dict(replay=replay(), limits=counterexample()), indent=2))
